import ctypes as ct
import json
import sys
import time
from pathlib import Path
from mpmath import mp

mp.dps = 90
unit = 1 << 256
fixed = ct.c_uint64 * 5
_flow = None


def _get_flow():
    global _flow
    if _flow is None:
        lib = ct.CDLL('./scratch/flow.so').flow
        lib.argtypes = [ct.POINTER(fixed), fixed, ct.c_int, ct.POINTER(fixed), ct.c_int]
        _flow = lib
    return _flow


def flow(*args):
    return _get_flow()(*args)


def encode(num):
    return fixed.from_buffer_copy(int(num * unit).to_bytes(40, 'little', signed=True))


def decode(num):
    return mp.mpf(int.from_bytes(num, 'little', signed=True)) / unit


def integrate(params, terms, history=None):
    first, second, tau = params
    state = (fixed * 8)(*map(encode, [-1, 0, 1, 0, first, second, first, second]))
    count = _get_flow()(state, encode(tau), terms, history, 30000)
    if count < 0:
        raise ArithmeticError('step limit')
    return list(map(decode, state)), count


def residual(state, mid):
    loc = [mp.mpc(*state[idx:idx+2]) for idx in (0, 2, 4, 6)]
    pos, vel = loc[:2], loc[2:]
    pos.append(-sum(pos))
    vel.append(-sum(vel))
    left, right = sorted({0, 1, 2} - {mid - 1})
    return mp.matrix([pos[mid-1].real, pos[mid-1].imag,
                      ((vel[left] - vel[right]) * pos[left].conjugate()).real])


def solve(name, seed, mid):
    start = time.time()
    params = mp.matrix(seed)
    for iteration in range(14):
        terms = [30, 45, 65, 74][min(iteration, 3)]
        state, count = integrate(params, terms)
        err = residual(state, mid)
        print(name, iteration, count, '%.2e' % mp.norm(err), '%.2fs' % (time.time()-start), flush=True)
        if mp.norm(err) < mp.mpf('1e-57'):
            break
        if iteration == 0 or iteration == 2 or iteration % 4 == 3:
            jac = mp.matrix(3)
            eps = mp.mpf(10) ** (-(terms//2))
            for col in range(3):
                perturbed = params.copy()
                perturbed[col] += eps
                jac[:, col] = (residual(integrate(perturbed, terms)[0], mid) - err) / eps
        params -= mp.lu_solve(jac, err)
    else:
        raise ArithmeticError('Newton iteration failed')
    history = (fixed * (30000*9))()
    state, count = integrate(params, 74, history)
    path = Path('scratch') / name
    path.with_suffix('.json').write_text(json.dumps([mid, list(map(str, params))]))
    path.with_suffix('.bin').write_bytes(bytes(history)[:count*360])


if __name__ == '__main__':
    solve(sys.argv[1], sys.argv[2:5], int(sys.argv[5]))
