// Field-line geometry in one unit-square slice. Positions use the physical
// horizontal and vertical axes, with the vertical screen flip left to Pillow.
#include <algorithm>
#include <array>
#include <cmath>
#include <cstdint>
#include <vector>

namespace {
struct Point {
    double x, y;
    Point shift(Point b, double h) const {
        return {std::fma(h, b.x, x), std::fma(h, b.y, y)};
    }
};

struct Plane {
    int n;
    float const *bx, *by;
    double floor2;

    bool tangent(Point p, Point &out) const {
        double const x = std::clamp(n * p.x - .5, 0., n - 1.);
        double const y = std::clamp(n * p.y - .5, 0., n - 1.);
        int const i = std::min(int(x), n - 2), j = std::min(int(y), n - 2);
        auto const sample = [&](float const *data) {
            auto const row = [&](int k) {
                return std::lerp(double(data[k]), double(data[k + 1]), x - i);
            };
            return std::lerp(row(j * n + i), row((j + 1) * n + i), y - j);
        };
        double const u = sample(bx), v = sample(by);
        double const m2 = std::fma(u, u, v * v);
        if (!(m2 > floor2))
            return false;
        double const inv = 1. / std::sqrt(m2);
        out = {u * inv, v * inv};
        return true;
    }

    bool advance(Point &p, double h) const {
        Point a, b, c, d;
        if (!tangent(p, a) || !tangent(p.shift(a, h / 2), b) ||
            !tangent(p.shift(b, h / 2), c) || !tangent(p.shift(c, h), d))
            return false;
        // Never step through a field reversal in a single interpolation cell.
        if (a.x * d.x + a.y * d.y < .5)
            return false;
        auto const mean = [](double a, double b, double c, double d) {
            return (a + 2 * (b + c) + d) / 6;
        };
        p = p.shift({mean(a.x, b.x, c.x, d.x), mean(a.y, b.y, c.y, d.y)}, h);
        return p.x >= 0 && p.x <= 1 && p.y >= 0 && p.y <= 1;
    }
};

// The separation mask only chooses where to show a line. The magnetic
// components and integration step use the recording's own mesh scale.
constexpr int side = 96;
int pixel(Point p) {
    return std::min(int(p.y * side), side - 1) * side + std::min(int(p.x * side), side - 1);
}
}    // namespace

// Output rows are (line number, x, y) ordered along +B. Negative on overflow.
extern "C" int trace_magnetic(int n, float const *bx, float const *by, double floor,
    float *rows, int capacity) {
    if (n < 2 || !bx || !by || floor < 0 || !rows || capacity <= 0)
        return -1;
    Plane const plane{n, bx, by, floor * floor};
    double const step = std::min(1. / 160, .4 / n);
    std::array<std::uint8_t, side * side> occupied{};
    std::array<int, side * side> visited{};
    int trial = 0, count = 0, line = 0;
    std::vector<Point> path;
    auto const seed = [&](Point p) {
        if (occupied[pixel(p)] || count < 0)
            return;
        ++trial;
        path.clear();
        path.push_back(p);
        int const start = pixel(p);
        visited[start] = trial;
        for (int sign : {-1, 1}) {
            Point q = p;
            int last = start;
            while (plane.advance(q, sign * step)) {
                int const k = pixel(q);
                if (occupied[k] || (k != last && visited[k] == trial))
                    break;
                visited[k] = trial;
                last = k;
                path.push_back(q);
            }
            if (sign < 0)
                std::reverse(path.begin(), path.end());
        }
        if (path.size() * step < .105)
            return;
        if (int(path.size()) > capacity - count) {
            count = -1;
            return;
        }
        int last = -1;
        for (Point q : path) {
            rows[3 * count] = float(line);
            rows[3 * count + 1] = float(q.x);
            rows[3 * count + 2] = float(q.y);
            ++count;
            int const k = pixel(q);
            if (k == last)
                continue;
            last = k;
            int const x = k % side, y = k / side;
            for (int j = std::max(y - 3, 0); j <= std::min(y + 3, side - 1); ++j)
                for (int i = std::max(x - 3, 0); i <= std::min(x + 3, side - 1); ++i)
                    if ((i - x) * (i - x) + (j - y) * (j - y) <= 10)
                        occupied[j * side + i] = 1;
        }
        ++line;
    };
    for (int i = 0; i < 14; ++i) {
        seed({.5, (i + .5) / 14});
        seed({(i + .5) / 14, .5});
    }
    for (int j = 0; j < 14; ++j)
        for (int i = 0; i < 14; ++i)
            seed({(i + .5) / 14, (j + .5) / 14});
    return count;
}
