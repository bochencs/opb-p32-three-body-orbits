import ctypes as ct
import os
import runpy
import sys
from functools import lru_cache
from multiprocessing import Pool

import numpy as np

from assemble import assemble, decode, trajectory
from derivatives import derivative

checker = runpy.run_path(os.environ['CHECKER'])
predict = ct.CDLL('./scratch/predict.so').predict
predict.argtypes = [ct.c_void_p, ct.c_int, ct.c_double, ct.c_int, ct.c_int,
                    ct.c_double, ct.c_void_p, ct.c_void_p]
predict.restype = ct.c_double


@lru_cache(None)
def correction(start, duration):
    return derivative(start, duration)


def butterfly_inverse(centers, times, bits):
    scale = 1 << bits
    size = 3 + 8 * (len(times) - 1)
    endpoint = trajectory('a9')[2][-1]
    end = [(int(decode(value) * scale), 0) for value in endpoint[1:]]
    field = checker['vector_field'](end, bits)
    results = []
    for idx, (center, duration) in enumerate(zip(centers, times)):
        block = correction(tuple(center), duration)
        if not idx:
            block = block[:, 4:6] + block[:, 6:8]
        columns = [[(int(value * scale), 0) for value in column] for column in block.T]
        results.append(dict(Y=end, J=columns, F=field))
    system = dict(P=bits, m=len(times), k=3, nodes=[[0] * 8] * (len(times) - 1))
    _, columns, _, _ = checker['assemble'](system, results)
    midpoint = checker['float_matrix'](columns, size, bits)
    inverse = checker['finv'](midpoint)
    integer = checker['quantize'](inverse, bits)
    defect = np.zeros((size, size))
    for col, entries in enumerate(columns):
        for row, coefficients in enumerate(integer):
            product = sum(coefficients[idx] * value for idx, (value, _) in entries)
            target = scale * scale if row == col else 0
            defect[row, col] = abs(product - target) / (scale * scale)
    return abs(np.array(inverse)), defect


def segment(initial, duration, first, order, bits, frac, radii):
    state = np.zeros((8, 9, 2))
    state[:, 0, 0] = initial
    if first:
        state[4:, 0, 1] = np.tile(radii, 2)
        state[4:, 1:3, 0] = np.tile(np.eye(2), (2, 1))
    else:
        state[:, 0, 1] = radii
        state[:, 1:, 0] = np.eye(8)
    records = np.zeros((2000, 3), dtype='int32')
    steps = np.zeros(2000)
    cost = predict(state.ctypes.data, 2 if first else 8, duration, order, bits,
                   frac, records.ctypes.data, steps.ctypes.data)
    return state, cost, records[:np.count_nonzero(steps)].tolist()


def terminal(state, middle, bits, width, time_radius, box):
    scale = 1 << bits
    end = [(int(center * scale), int(radius * scale)) for center, radius in state[:, 0]]
    field = checker['vector_field'](end, bits)
    if box:
        end = [(center, radius + int((abs(slope) + error) * time_radius))
               for (center, radius), (slope, error) in zip(end, field)]
        field = checker['vector_field'](end, bits)
    residual, deriv, _ = checker['g_and_Dg'](end, middle, bits)
    deriv = np.array(deriv, float) / scale
    velocity = np.array(field, float) / scale
    augmented = np.column_stack((state[:, 1:width + 1, 0], velocity[:, 0]))
    if box:
        widths = np.column_stack((state[:, 1:width + 1, 1], velocity[:, 1]))
        block = abs(deriv[:, :, 0]) @ widths + deriv[:, :, 1] @ (abs(augmented) + widths)
    else:
        block = deriv[:, :, 0] @ augmented
    return block, np.array(residual, float)[:, 1] / scale


def identity(records, middle, durations, velocity):
    inner, reason = checker['syzygies'](records)
    if inner is None:
        return reason
    word = checker['reduce_cyclic'](checker['full_word'](inner, middle))
    root, power = checker['primitive_root'](checker['canonical'](word))
    period = sum(durations) * (2 if middle == 3 else 6)
    scaled = period * (2.5 - 3 * sum(velocity**2))**1.5 / power
    return f'{root} {scaled:.9f}'


def estimate(name, count, order, frac, bits):
    orb = assemble(name, count, order, frac, bits)
    initial = [-1, 0, 1, 0] + orb['v'] * 2
    centers = [initial] + orb['nodes']
    times = orb['durations'] + [orb['delta']]
    starts = np.array(centers, float)
    durations = np.array(times, float)
    size = 3 + 8 * (count - 1)
    matrix = np.zeros((size, size))
    radii = np.zeros(size)
    error = np.zeros(size)
    defect = np.zeros_like(matrix)
    costs, records, steps, growth = [], [], [], []
    for mode in (0, 1):
        for idx, (start, duration) in enumerate(zip(starts, durations)):
            base = 3 + 8 * (idx - 1) if idx else 0
            width = 8 if idx else 2
            cols = slice(base, base + width)
            state, cost, rec = segment(start, duration, not idx, order, bits, frac, radii[cols])
            if cost < 0 or not np.isfinite(state).all():
                return f'failed pass {mode}, segment {idx}'
            if not mode:
                costs.append(cost)
                steps.append(len(rec))
                records.extend(rec)
            else:
                growth.append(max(state[:, 0, 1]) / max(radii[cols]))
            if idx < count - 1:
                rows = slice(idx * 8, idx * 8 + 8)
                jac = state[:, 1:width + 1, mode]
                matrix[rows, cols] = jac if mode else -jac
                if not mode:
                    matrix[rows, 3 + idx * 8:11 + idx * 8] = np.eye(8)
                    error[rows] = state[:, 0, 1]
            else:
                block, residual = terminal(state, orb['k'], bits, width, radii[2], mode)
                if not mode:
                    error[-3:] = residual
                matrix[-3:, cols] = block[:, :-1]
                matrix[-3:, 2] = block[:, -1]
        if not mode:
            if name == 'a9':
                inverse, defect = butterfly_inverse(centers, times, bits)
            else:
                inverse = abs(np.linalg.inv(matrix))
            bound = inverse @ error
            if max(bound) > 1e-4:
                return f'wide {max(bound):.1e} {max(costs):.0f}'
            radii = float(orb['inflate']) * bound
            matrix.fill(0)
    widths = matrix @ radii
    ratio = max((bound + inverse @ widths + defect @ radii) / radii)
    if os.getenv('DETAIL'):
        print('weighted inverse defect', max((defect @ radii) / radii))
        print('segment point_steps point_work box_growth derivative_ratio_bound')
        for idx in range(count):
            rows = slice(8 * idx, 8 * idx + 8)
            contribution = max((inverse[:, rows] @ widths[rows]) / radii)
            print(idx, steps[idx], f'{costs[idx]:.0f} {growth[idx]:.3g} {contribution:.3g}')
    key = identity(records, orb['k'], durations, starts[0, 4:6])
    return f'{max(costs):.0f} {sum(costs):.0f} {max(bound):.1e} {ratio:.5g} {key}'


def trial(arg):
    name, count, order, frac, bits = arg.split(':')
    print(arg, estimate(name, int(count), int(order), float(frac), int(bits)), flush=True)


if __name__ == '__main__':
    if len(sys.argv) < 2:
        sys.exit('usage: tune.py id:segments:order:step_factor:bits ...')
    with Pool(min(len(sys.argv) - 1, 8)) as pool:
        pool.map(trial, sys.argv[1:], chunksize=1)
