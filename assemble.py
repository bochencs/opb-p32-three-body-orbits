import json
from pathlib import Path

import numpy as np

from shoot import decode, fixed, mp, unit


def trajectory(name):
    path = Path('scratch') / name
    mid, params = json.loads(path.with_suffix('.json').read_text())
    data = path.with_suffix('.bin').read_bytes()
    rows = (fixed * 9 * (len(data) // 360)).from_buffer_copy(data)
    return mid, params, rows


def exposure(rows):
    data = np.array([[int.from_bytes(num, 'little', signed=True) / unit
                      for num in row[:5]] for row in rows])
    first, second = data[:, 1:3], data[:, 3:5]
    pairs = [first - second, 2 * first + second, first + 2 * second]
    near = np.linalg.norm(pairs, axis=2).min(axis=0)
    growth = np.cumsum(np.diff(data[:, 0], prepend=0) / near**1.5)
    return growth, near


BUTTERFLY_IV_ROWS = (
    181, 350, 486, 606, 790, 973, 1147, 1269, 1394, 1578, 1761, 1936,
    2058, 2194, 2378, 2562, 2739, 2858, 3006, 3191, 3377, 3556, 3678,
    3837, 4020, 4206, 4386, 4493, 4607, 4735, 4917, 5103, 5285, 5390,
    5504, 5631, 5812, 5998, 6180, 6272, 6356, 6475, 6653, 6839, 7021,
    7140, 7285, 7461, 7646, 7829, 7939, 8081, 8256, 8441, 8624, 8730,
    8869, 9043, 9228, 9412, 9514, 9661, 9833,
)


def assemble(name, segments, order, frac, bits):
    mid, params, rows = trajectory(name)
    if name == 'a9' and segments == 64:
        if len(rows) != 10019:
            raise ValueError('Unexpected butterfly IV trajectory length')
        indices = BUTTERFLY_IV_ROWS
    else:
        growth, _ = exposure(rows)
        targets = [growth[-1] * idx / segments for idx in range(1, segments)]
        if name == 'c3' and segments == 2:
            targets[0] += .9
        indices = [int(np.argmin(abs(growth - target))) for target in targets]
    if len(indices) != segments - 1:
        raise ValueError(f'Wrong node count for {name}')
    nodes, durations = [], []
    prev = 0
    for index in indices:
        row = rows[index]
        stamp = decode(row[0])
        if stamp <= prev:
            raise ValueError(f'Non-increasing boundary for {name}')
        durations.append(str(stamp - prev))
        prev = stamp
        nodes.append([str(decode(num)) for num in row[1:]])
    return dict(name=name, k=mid, v=params[:2], durations=durations,
                delta=str(mp.mpf(params[2]) - prev), nodes=nodes,
                taylor_order=order, precision_bits=bits, step_factor=str(frac),
                inflate='3.5' if name == 'a9' else '2', radius_floor='0')


def package():
    orbits = []
    for line in Path('settings.txt').read_text().splitlines():
        arg, label = line.split(' ', 1)
        name, segments, order, frac, bits = arg.split(':')
        orbit = assemble(name, int(segments), int(order), float(frac), int(bits))
        orbit['name'] = label
        orbits.append(orbit)
    if sum(1 + len(orbit['nodes']) for orbit in orbits) > 192:
        raise ValueError('Too many shooting segments')
    return json.dumps(dict(orbits=orbits), indent=2) + '\n'


if __name__ == '__main__':
    Path('submission').mkdir(exist_ok=True)
    Path('submission/orbits.json').write_text(package())
