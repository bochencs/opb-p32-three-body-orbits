import numpy as np

from shoot import decode, encode, fixed, flow, mp


def derivative(start, duration):
    columns = []
    eps = mp.mpf('1e-20')
    for idx in range(8):
        values = []
        for sign in (1, -1):
            state = (fixed * 8)(*map(encode, map(mp.mpf, start)))
            state[idx] = encode(mp.mpf(start[idx]) + sign * eps)
            for portion in ('0.413', '0.587'):
                steps = flow(state, encode(mp.mpf(duration) * mp.mpf(portion)), 47, None, 30000)
                if steps <= 0:
                    raise ArithmeticError('Variational approximation failed')
            values.append(mp.matrix(list(map(decode, state))))
        columns.append(list((values[0] - values[1]) / (2 * eps)))
    return np.array(columns, dtype=object).T
