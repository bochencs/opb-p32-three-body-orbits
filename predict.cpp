#include <algorithm>
#include <array>
#include <cmath>
#include <cstdint>
using namespace std;
struct Ball {
    double mid = 0, rad = 0;
};
Ball operator+(Ball left, Ball right) { return {left.mid + right.mid, left.rad + right.rad}; }
Ball operator-(Ball left, Ball right) { return {left.mid - right.mid, left.rad + right.rad}; }
Ball operator*(Ball left, Ball right) {
    return {left.mid * right.mid,
            abs(left.mid) * right.rad + left.rad * (abs(right.mid) + right.rad)};
}
Ball operator*(Ball arg, double factor) { return {arg.mid * factor, arg.rad * abs(factor)}; }
Ball conv(Ball left, Ball right) {
    auto result = left * right;
    result.rad += left.rad * right.rad;
    return result;
}
thread_local int dirs;
thread_local double noise;
struct Jet {
    Ball elem[9];
};
using State = array<Jet, 8>;
using Poly = array<State, 42>;
Jet operator+(const Jet &left, const Jet &right) {
    Jet result;
    for (int col = 0; col <= dirs; col++)
        result.elem[col] = left.elem[col] + right.elem[col];
    return result;
}
Jet operator-(const Jet &left, const Jet &right) {
    Jet result;
    for (int col = 0; col <= dirs; col++)
        result.elem[col] = left.elem[col] - right.elem[col];
    return result;
}
Jet product(const Jet &left, const Jet &right) {
    Jet result;
    result.elem[0] = conv(left.elem[0], right.elem[0]);
    for (int col = 1; col <= dirs; col++)
        result.elem[col] =
            conv(left.elem[col], right.elem[0]) + conv(left.elem[0], right.elem[col]);
    return result;
}
Jet scale(Jet arg, double factor) {
    for (int col = 0; col <= dirs; col++)
        arg.elem[col] = arg.elem[col] * factor;
    return arg;
}
struct Pair {
    Jet sep[2][42], sq[42], force[42];
    Ball inv;
};
bool expand(Poly &poly, int order) {
    Pair pairs[3];
    for (int deg = 0; deg < order; deg++) {
        auto &state = poly[deg];
        auto &next = poly[deg + 1];
        next = {};
        for (int axis = 0; axis < 4; axis++)
            next[axis] = state[axis + 4];
        for (int pair = 0; pair < 3; pair++) {
            int left = pair == 2 ? 1 : 0;
            auto &[sep, sq, force, inv] = pairs[pair];
            for (int axis = 0; axis < 2; axis++)
                sep[axis][deg] = (pair ? Jet{} - state[axis] - state[axis + 2] : state[axis + 2]) -
                                 state[axis + 2 * left];
            Jet sum;
            for (auto &component : sep)
                for (int idx = 0; idx <= deg; idx++)
                    sum = sum + product(component[idx], component[deg - idx]);
            sq[deg] = sum;
            if (!deg) {
                double low = 0, high = 0;
                for (auto &component : sep) {
                    auto arg = component[0].elem[0];
                    double lower = max(0., abs(arg.mid) - arg.rad), upper = abs(arg.mid) + arg.rad;
                    low += lower * lower;
                    high += upper * upper;
                }
                if (!(low > 0))
                    return false;
                inv = {.5 * (1 / low + 1 / high), .5 * (1 / low - 1 / high)};
                double upper = 1 / (low * sqrt(low)), lower = 1 / (high * sqrt(high));
                force[0].elem[0] = {.5 * (upper + lower), .5 * (upper - lower)};
                if (high - low < 1e-8 * low) {
                    double uncertainty = sum.elem[0].rad + 4 * noise;
                    inv.rad = uncertainty / (low * low);
                    force[0].elem[0].rad = 1.5 * upper * uncertainty / low;
                }
                for (int col = 1; col <= dirs; col++)
                    force[0].elem[col] = force[0].elem[0] * sum.elem[col] * inv * (-1.5);
            } else {
                sum = {};
                for (int idx = 1; idx <= deg; idx++)
                    sum = sum + scale(product(sq[idx], force[deg - idx]), idx + 2 * deg);
                for (int col = 0; col <= dirs; col++) {
                    Ball term = sum.elem[col];
                    if (col)
                        term = term + conv(sq[0].elem[col], force[deg].elem[0]) * (2 * deg);
                    force[deg].elem[col] = term * inv * (-.5 / deg);
                }
            }
            for (int axis = 0; axis < 2; axis++) {
                sum = {};
                for (int idx = 0; idx <= deg; idx++)
                    sum = sum + product(sep[axis][idx], force[deg - idx]);
                next[4 + 2 * left + axis] = next[4 + 2 * left + axis] + sum;
                if (!pair)
                    next[6 + axis] = next[6 + axis] - sum;
            }
        }
        for (auto &entry : next) {
            entry = scale(entry, 1. / (deg + 1));
            for (int col = 0; col <= dirs; col++)
                entry.elem[col].rad += noise * 20;
        }
    }
    return true;
}
State evaluate(const Poly &poly, int order, Ball time, const State &rem) {
    State result = rem;
    for (int deg = order; deg >= 0; deg--)
        for (int axis = 0; axis < 8; axis++)
            for (int col = 0; col <= dirs; col++) {
                Ball &arg = result[axis].elem[col];
                arg = arg * time + poly[deg][axis].elem[col];
                arg.rad += noise * 2;
            }
    return result;
}
int sign(Ball arg) { return arg.mid > arg.rad ? 1 : arg.mid < -arg.rad ? -1 : 0; }
void geometry(const State &box, const State &field, int *rec) {
    Ball loc[3][2], vel[3][2];
    for (int axis = 0; axis < 2; axis++) {
        for (int body = 0; body < 2; body++) {
            loc[body][axis] = box[2 * body + axis].elem[0];
            vel[body][axis] = field[2 * body + axis].elem[0];
        }
        loc[2][axis] = Ball{} - loc[0][axis] - loc[1][axis];
        vel[2][axis] = Ball{} - vel[0][axis] - vel[1][axis];
    }
    auto cross = [](Ball(&first)[3][2], Ball(&second)[3][2]) {
        return (first[1][0] - first[0][0]) * (second[2][1] - second[0][1]) -
               (first[1][1] - first[0][1]) * (second[2][0] - second[0][0]);
    };
    rec[0] = sign(cross(loc, loc));
    rec[1] = sign(cross(loc, vel) + cross(vel, loc));
    rec[2] = 0;
    for (int body = 0; body < 3; body++) {
        Ball dot;
        for (int axis = 0; axis < 2; axis++)
            dot = dot + (loc[(body + 1) % 3][axis] - loc[body][axis]) *
                            (loc[(body + 2) % 3][axis] - loc[body][axis]);
        if (sign(dot) < 0)
            rec[2] = body + 1;
    }
}
extern "C" double predict(State *state, int nd, double duration, int order, int bits, double frac,
                          int *records, double *steps) {
    if (order < 4 || order > 40 || nd < 1 || nd > 8)
        return -1;
    dirs = nd;
    noise = ldexp(1., -bits);
    Poly poly, rem;
    poly[0] = *state;
    double work = 0, elapsed = 0, eps = sqrt(noise);
    int count = 0;
    while (elapsed < duration && count < 2000) {
        if (!expand(poly, order))
            return -1;
        double length = duration - elapsed;
        for (int deg = order - 1; deg <= order; deg++) {
            double norm = 0;
            for (auto &entry : poly[deg])
                norm = max(norm, abs(entry.elem[0].mid));
            double raw = frac * pow(norm, -1. / deg);
            int exponent;
            double mant = frexp(raw, &exponent);
            length = min(length, ldexp(floor(mant * 1048576), exponent - 20));
        }
        bool valid = false;
        for (int half = 0; half < 20 && !valid; half++) {
            Ball interval = {length / 2, length / 2};
            auto box = evaluate(poly, order, interval, {});
            for (int iter = 0; iter < 8; iter++) {
                for (auto &entry : box)
                    for (int col = 0; col <= dirs; col++)
                        entry.elem[col].rad = 1.25 * entry.elem[col].rad + eps;
                rem[0] = box;
                work += .05 + 12. / ((order + 2) * (order + 2));
                if (!expand(rem, 1))
                    break;
                valid = true;
                for (int axis = 0; axis < 8; axis++)
                    for (int col = 0; col <= dirs; col++) {
                        auto &bound = box[axis].elem[col];
                        auto test = poly[0][axis].elem[col] + rem[1][axis].elem[col] * interval;
                        if (abs(test.mid - bound.mid) + test.rad >= bound.rad)
                            valid = false;
                        bound = test;
                    }
                if (valid)
                    break;
            }
            if (!valid)
                length *= .5;
        }
        if (!valid || !expand(rem, order + 1))
            return -1;
        geometry(rem[0], rem[1], records + 3 * count);
        poly[0] = evaluate(poly, order, {length, 0}, rem[order + 1]);
        elapsed += length;
        steps[count++] = elapsed;
        work += 2.3;
    }
    if (elapsed < duration)
        return -1;
    *state = poly[0];
    return work * (order + 2) * (order + 2) * (1 + 1.1 * dirs) * (.6 + .4 * bits / 256.) / 90;
}
