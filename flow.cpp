#include <algorithm>
#include <cmath>
#include <cstdint>
#include <cstdio>
#include <cstdlib>
using namespace std;
using Wide = __uint128_t;
struct Fixed {
    uint64_t part[5];
    Fixed(int whole = 0) : part{0, 0, 0, 0, uint64_t(whole)} {}
    explicit Fixed(double num) : part{} {
        for (int idx = 4; idx >= 0; idx--) {
            double whole = floor(num);
            part[idx] = idx == 4 ? uint64_t(int64_t(whole)) : uint64_t(whole);
            num = (num - whole) * 0x1p64;
        }
    }
    double real() const;
};
Fixed operator+(Fixed left, Fixed right) {
    Wide carry = 0;
    for (int idx = 0; idx < 5; idx++) {
        carry += Wide(left.part[idx]) + right.part[idx];
        left.part[idx] = carry;
        carry >>= 64;
    }
    return left;
}
Fixed operator-(Fixed left, Fixed right) {
    Wide carry = 1;
    for (int idx = 0; idx < 5; idx++) {
        carry += Wide(left.part[idx]) + ~right.part[idx];
        left.part[idx] = carry;
        carry >>= 64;
    }
    return left;
}
double Fixed::real() const {
    if (part[4] >> 63) {
        Fixed magnitude = Fixed(0) - *this;
        return magnitude.part[4] >> 63 ? -0x1p63 : -magnitude.real();
    }
    double result = 0;
    for (auto limb : part)
        result = result * 0x1p-64 + limb;
    return result;
}
Fixed operator*(Fixed left, Fixed right) {
    uint64_t prod[9] = {};
    for (int row = 0; row < 5; row++) {
        Wide carry = 0;
        for (int col = 0; col < 5; col++) {
            carry += Wide(left.part[row]) * right.part[col] + prod[row + col];
            prod[row + col] = carry;
            carry >>= 64;
        }
        if (row < 4)
            prod[row + 5] = carry;
    }
    Fixed result;
    for (int idx = 0; idx < 5; idx++)
        result.part[idx] = prod[idx + 4];
    if (left.part[4] >> 63) {
        Fixed adjust;
        for (int idx = 1; idx < 5; idx++)
            adjust.part[idx] = right.part[idx - 1];
        result = result - adjust;
    }
    if (right.part[4] >> 63) {
        Fixed adjust;
        for (int idx = 1; idx < 5; idx++)
            adjust.part[idx] = left.part[idx - 1];
        result = result - adjust;
    }
    return result;
}
Fixed operator*(Fixed arg, int scale) {
    Wide carry = 0;
    for (auto &limb : arg.part) {
        carry += Wide(limb) * scale;
        limb = carry;
        carry >>= 64;
    }
    return arg;
}
Fixed divide(Fixed arg, unsigned denom) {
    if (arg.part[4] >> 63)
        return Fixed(0) - divide(Fixed(0) - arg, denom);
    uint64_t rem = 0;
    for (int idx = 4; idx >= 0; idx--) {
        uint64_t high = (rem << 32) + (arg.part[idx] >> 32),
                 low = ((high % denom) << 32) + uint32_t(arg.part[idx]);
        arg.part[idx] = ((high / denom) << 32) + low / denom;
        rem = low % denom;
    }
    return arg;
}
Fixed inverse(Fixed arg) {
    Fixed result(1 / arg.real());
    for (int iter = 0; iter < 3; iter++)
        result = result * (2 - arg * result);
    return result;
}
Fixed gravity(Fixed sq) {
    Fixed result(1 / sqrt(sq.real()));
    for (int iter = 0; iter < 3; iter++)
        result = divide(result * (3 - sq * result * result), 2);
    return result * result * result;
}
constexpr int order = 74;
struct Pair {
    Fixed sep[2][order], sq[order], force[order], inv;
};
void advance(Fixed *state, Fixed step, int terms) {
    Fixed pos[4][order + 2];
    Pair pairs[3];
    Fixed stepSq = step * step;
    for (int axis = 0; axis < 4; axis++) {
        pos[axis][0] = state[axis];
        pos[axis][1] = state[axis + 4] * step;
    }
    for (int deg = 0; deg < terms; deg++) {
        Fixed acc[4];
        for (int pair = 0; pair < 3; pair++) {
            int left = pair == 2 ? 1 : 0;
            auto &[sep, sq, force, inv] = pairs[pair];
            for (int axis = 0; axis < 2; axis++)
                sep[axis][deg] =
                    (pair ? 0 - pos[axis][deg] - pos[axis + 2][deg] : pos[axis + 2][deg]) -
                    pos[axis + 2 * left][deg];
            Fixed sum;
            for (auto &component : sep) {
                for (int idx = 0; 2 * idx < deg; idx++)
                    sum = sum + component[idx] * component[deg - idx] * 2;
                if (!(deg % 2))
                    sum = sum + component[deg / 2] * component[deg / 2];
            }
            sq[deg] = sum;
            if (!deg) {
                inv = inverse(sum);
                force[0] = gravity(sum);
            } else {
                sum = 0;
                for (int idx = 1; idx <= deg; idx++)
                    sum = sum + sq[idx] * force[deg - idx] * (idx + 2 * deg);
                force[deg] = divide(0 - sum * inv, 2 * deg);
            }
            for (int axis = 0; axis < 2; axis++) {
                sum = 0;
                for (int idx = 0; idx <= deg; idx++)
                    sum = sum + sep[axis][idx] * force[deg - idx];
                acc[2 * left + axis] = acc[2 * left + axis] + sum;
                if (!pair)
                    acc[2 + axis] = acc[2 + axis] - sum;
            }
        }
        for (int axis = 0; axis < 4; axis++)
            pos[axis][deg + 2] = divide(acc[axis] * stepSq, (deg + 1) * (deg + 2));
    }
    Fixed inv = inverse(step);
    for (int axis = 0; axis < 4; axis++) {
        Fixed loc, vel;
        for (int deg = 0; deg <= terms; deg++) {
            loc = loc + pos[axis][deg];
            vel = vel + pos[axis][deg + 1] * (deg + 1);
        }
        state[axis] = loc;
        state[axis + 4] = vel * inv;
    }
}
extern "C" int flow(Fixed *state, Fixed duration, int terms, Fixed *history, int capacity) {
    if (terms < 1 || terms > order || duration.real() <= 0)
        return -1;
    Fixed elapsed;
    for (int count = 0; count < capacity; count++) {
        double minSq = 100;
        for (int pair = 0; pair < 3; pair++) {
            double sq = 0;
            for (int axis = 0; axis < 2; axis++) {
                double first = state[axis].real(), second = state[axis + 2].real();
                double sep =
                    pair == 0 ? first - second : first + second + (pair == 1 ? first : second);
                sq += sep * sep;
            }
            minSq = min(minSq, sq);
        }
        double length = .035 * pow(minSq, .75);
        if (!(length > 1e-11))
            return -1;
        bool last = length >= (duration - elapsed).real();
        Fixed step = last ? duration - elapsed : Fixed(length);
        advance(state, step, terms);
        elapsed = elapsed + step;
        if (history) {
            history[9 * count] = elapsed;
            copy(state, state + 8, history + 9 * count + 1);
        }
        if (last)
            return count + 1;
    }
    return -1;
}
