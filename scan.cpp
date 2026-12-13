#include <algorithm>
#include <array>
#include <atomic>
#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <string>
#include <thread>
#include <vector>
using namespace std;
struct Jet {
    double val, dx, dy;
    Jet(double value = 0, double first = 0, double second = 0)
        : val(value), dx(first), dy(second) {}
};
Jet operator+(Jet left, Jet right) {
    return {left.val + right.val, left.dx + right.dx, left.dy + right.dy};
}
Jet operator-(Jet left, Jet right) {
    return {left.val - right.val, left.dx - right.dx, left.dy - right.dy};
}
Jet operator*(Jet left, Jet right) {
    return {left.val * right.val, left.dx * right.val + left.val * right.dx,
            left.dy * right.val + left.val * right.dy};
}
Jet inverse(Jet arg) {
    double inv = 1 / arg.val;
    return {inv, -arg.dx * inv * inv, -arg.dy * inv * inv};
}
double inverse(double arg) { return 1 / arg; }
Jet root(Jet arg) {
    double res = sqrt(arg.val);
    return {res, arg.dx / (2 * res), arg.dy / (2 * res)};
}
double root(double arg) { return sqrt(arg); }
double value(double arg) { return arg; }
double value(Jet arg) { return arg.val; }
template <class Real> using State = array<Real, 8>;
template <class Real> Real coord(const State<Real> &state, int body, int axis) {
    return body == 2 ? 0 - state[axis] - state[axis + 2] : state[2 * body + axis];
}
template <int order, class Real> double advance(State<Real> &state, double limit, double factor) {
    Real pos[4][order + 2], diff[3][2][order], dist[3][order], gravity[3][order], inv[3];
    for (int axis = 0; axis < 4; axis++) {
        pos[axis][0] = state[axis];
        pos[axis][1] = state[axis + 4];
    }
    for (int deg = 0; deg < order; deg++) {
        Real acc[4] = {};
        for (int pair = 0; pair < 3; pair++) {
            int left = pair == 2 ? 1 : 0, right = pair == 0 ? 1 : 2;
            auto &sep = diff[pair];
            auto &sq = dist[pair];
            auto &force = gravity[pair];
            for (int axis = 0; axis < 2; axis++)
                sep[axis][deg] =
                    (right == 2 ? 0 - pos[axis][deg] - pos[axis + 2][deg] : pos[axis + 2][deg]) -
                    pos[axis + 2 * left][deg];
            Real sum = 0;
            for (int idx = 0; idx <= deg; idx++)
                sum = sum + sep[0][idx] * sep[0][deg - idx] + sep[1][idx] * sep[1][deg - idx];
            sq[deg] = sum;
            if (!deg) {
                inv[pair] = inverse(sum);
                force[0] = inv[pair] * root(inv[pair]);
            } else {
                sum = 0;
                for (int idx = 1; idx <= deg; idx++)
                    sum = sum + (idx + 2 * deg) * sq[idx] * force[deg - idx];
                force[deg] = sum * inv[pair] * (-0.5 / deg);
            }
            for (int axis = 0; axis < 2; axis++) {
                sum = 0;
                for (int idx = 0; idx <= deg; idx++)
                    sum = sum + sep[axis][idx] * force[deg - idx];
                acc[2 * left + axis] = acc[2 * left + axis] + sum;
                if (right == 1)
                    acc[2 + axis] = acc[2 + axis] - sum;
            }
        }
        for (int axis = 0; axis < 4; axis++)
            pos[axis][deg + 2] = acc[axis] * (1. / ((deg + 1) * (deg + 2)));
    }
    double step = limit;
    for (int deg = order - 1; deg <= order; deg++) {
        double norm = 0;
        for (auto &series : pos)
            norm = max(norm, abs(value(series[deg + 1])) * (deg + 1));
        step = min(step, factor * pow(norm, -1. / deg));
    }
    for (int axis = 0; axis < 4; axis++) {
        Real loc = 0, vel = 0;
        for (int deg = order; deg >= 0; deg--) {
            loc = loc * step + pos[axis][deg];
            vel = vel * step + (deg + 1) * pos[axis][deg + 1];
        }
        state[axis] = loc;
        state[axis + 4] = vel;
    }
    return step;
}
template <class Real> array<Real, 3> residual(const State<Real> &state, int mid) {
    int left = mid == 0 ? 1 : 0, right = mid == 2 ? 1 : 2;
    Real dot = 0;
    for (int axis = 0; axis < 2; axis++)
        dot = dot + coord(state, left, axis) *
                        (coord(state, left, 4 + axis) - coord(state, right, 4 + axis));
    return {coord(state, mid, 0), coord(state, mid, 1), dot};
}
void refine(double first, double second, double tau, int mid) {
    for (int iter = 0; iter < 13; iter++) {
        if (!(tau > .2 && tau < 42 && first * first + second * second < .834))
            return;
        Jet vx(first, 1, 0), vy(second, 0, 1);
        State<Jet> state = {-1, 0, 1, 0, vx, vy, vx, vy};
        double elapsed = 0;
        int count = 0;
        while (elapsed < tau) {
            double step = advance<20>(state, tau - elapsed, .138);
            if (step < 1e-11 || ++count > 2500)
                return;
            elapsed += step;
        }
        auto res = residual(state, mid);
        double err = max({abs(res[0].val), abs(res[1].val), abs(res[2].val)});
        if (err < 2e-10 || (iter == 12 && err < 1e-6)) {
            printf("%.17g %.17g %.17g %d %.6g %d\n", first, second, tau, mid + 1, err, count);
            fflush(stdout);
            return;
        }
        if (err > 1.5 || !isfinite(err))
            return;
        State<Jet> tangent = state;
        for (int idx = 0; idx < 8; idx++)
            tangent[idx].dx = idx < 4 ? state[idx + 4].val : 0;
        for (int left = 0; left < 2; left++)
            for (int right = left + 1; right < 3; right++) {
                double sep[2], sq = 0;
                for (int axis = 0; axis < 2; axis++) {
                    sep[axis] = value(coord(state, right, axis) - coord(state, left, axis));
                    sq += sep[axis] * sep[axis];
                }
                for (int axis = 0; axis < 2; axis++) {
                    double acc = sep[axis] / (sq * sqrt(sq));
                    tangent[4 + 2 * left + axis].dx += acc;
                    if (right == 1)
                        tangent[6 + axis].dx -= acc;
                }
            }
        auto timecol = residual(tangent, mid);
        double mat[3][4];
        for (int row = 0; row < 3; row++) {
            mat[row][0] = res[row].dx;
            mat[row][1] = res[row].dy;
            mat[row][2] = timecol[row].dx;
            mat[row][3] = -res[row].val;
        }
        for (int col = 0; col < 3; col++) {
            for (int row = col + 1; row < 3; row++)
                if (abs(mat[row][col]) > abs(mat[col][col]))
                    swap(mat[col], mat[row]);
            double diag = mat[col][col];
            for (double &entry : mat[col])
                entry /= diag;
            for (int row = 0; row < 3; row++)
                if (row != col) {
                    double scale = mat[row][col];
                    for (int idx = 0; idx < 4; idx++)
                        mat[row][idx] -= scale * mat[col][idx];
                }
        }
        if (abs(mat[0][3]) + abs(mat[1][3]) > .2 || abs(mat[2][3]) > 1.5)
            return;
        first += mat[0][3];
        second += mat[1][3];
        tau += mat[2][3];
    }
}
double area(const State<double> &state) { return state[0] * state[3] - state[1] * state[2]; }
void search(double first, double second, double limit, bool satellites) {
    State<double> state = {-1, 0, 1, 0, first, second, first, second};
    double elapsed = 0;
    for (int count = 0; elapsed < limit && count < (satellites ? 190 : 3000); count++) {
        auto prev = state;
        double step = advance<14>(state, limit - elapsed, .14);
        if (step < 1e-9)
            return;
        if (area(prev) * area(state) < 0) {
            double frac = area(prev) / (area(prev) - area(state));
            auto hit = prev;
            advance<14>(hit, step * frac, .14);
            for (int mid = 0; mid < 3; mid++) {
                auto res = residual(hit, mid);
                if (hypot(res[0], res[1]) < .14 && abs(res[2]) < .28 && (!satellites || mid != 2))
                    refine(first, second, elapsed + step * frac, mid);
            }
        }
        elapsed += step;
    }
}
int main(int argc, char **argv) {
    if (argc == 1) {
        double first, second, tau;
        int body;
        while (scanf("%lf%lf%lf%d", &first, &second, &tau, &body) == 4)
            refine(first, second, tau, body - 1);
        return 0;
    }
    bool satellites = argc == 5 && string(argv[4]) == "satellites";
    if (argc != 4 && !satellites)
        return 1;
    int grid = atoi(argv[1]);
    double limit = atof(argv[2]);
    atomic<int> next{0};
    vector<thread> workers;
    if (grid < 1 || grid > 40000 || limit <= 0 || atoi(argv[3]) < 1 || atoi(argv[3]) > 8)
        return 1;
    for (int worker = 0; worker < atoi(argv[3]); worker++)
        workers.emplace_back([&] {
            for (;;) {
                int idx = next++;
                if (idx >= grid * grid)
                    return;
                double first = .05 + .7 * (idx % grid + .5) / grid,
                       second = satellites ? .38 + .36 * (idx / grid + .5) / grid
                                           : .05 + .7 * (idx / grid + .5) / grid;
                if (first * first + second * second < .73)
                    search(first, second, limit, satellites);
            }
        });
    for (auto &worker : workers)
        worker.join();
}
