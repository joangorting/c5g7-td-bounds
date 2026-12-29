#include <algorithm>
#include <cmath>
#include <dispatch/dispatch.h>
#include <vector>
using namespace std;
constexpr int W = 102, D = 68, B = W * W, R = B + D * D, N = R * 7;
constexpr double H = .63, r = .54, A = M_PI * r * r / 4, C = H * H - A;
vector<double> tmp[10];
struct Dir {
  double x, y, w;
};
vector<Dir> dirs;
extern "C" void setupfv(int n, double *directions) {
  dirs.resize(n);
  for (int j = 0; j < n; j++) {
    dirs[j] = {directions[3 * j], directions[3 * j + 1], directions[3 * j + 2]};
    tmp[j].resize(N);
  }
}
extern "C" void sweepfv(const double *st, const double *q,
                        const double *history, double *state, double *res) {
  dispatch_apply(dirs.size(), DISPATCH_APPLY_AUTO, ^(size_t l) {
    auto &sum = tmp[l];
    fill(sum.begin(), sum.end(), 0.);
    auto dir = dirs[l];
    double u = dir.x, v = dir.y, norm = hypot(u, v);
    for (int d = 0; d < 4; d++) {
      int sx = d & 1 ? 1 : -1, sy = d & 2 ? 1 : -1;
      double *a = state + (4 * l + d) * N;
      auto source = history ? history + (4 * l + d) * N : nullptr;
      for (int j = 0; j < W; j++) {
        int y = sy == 1 ? j : W - 1 - j;
        for (int i = 0; i < W; i++) {
          int x = sx == 1 ? i : W - 1 - i;
          int k = (y * W + x) * 7;
          bool core = x < D && y < D;
          bool ix = core && ((x % 2 == 1) == (sx > 0)),
               iy = core && ((y % 2 == 1) == (sy > 0));
          // incoming internal half-pitch faces include r of disk if ix/iy
          double wx = u * (H - (ix ? r : 0)), wy = v * (H - (iy ? r : 0));
          double ox = u * (H - (core && !ix ? r : 0)),
                 oy = v * (H - (core && !iy ? r : 0));
          const double *left = i > 0    ? a + k - sx * 7
                               : sx > 0 ? a + k - N
                                        : nullptr;
          const double *up = j > 0    ? a + k - sy * W * 7
                             : sy > 0 ? a + k - 2 * N
                                      : nullptr;
          if (!core) {
            for (int g = 0; g < 7; g++) {
              double rhs = H * H * (q[k + g] + (source ? source[k + g] : 0)) +
                           (left ? wx * left[g] : 0) + (up ? wy * up[g] : 0);
              a[k + g] = rhs / (H * H * st[k + g] + ox + oy);
            }
          } else {
            int p = (B + y * D + x) * 7;
            // arc out of disk = integral of positive projection over its
            // quadrant
            double out =
                r * (ix ? (iy ? u + v : norm - v) : (iy ? norm - u : 0));
            double in =
                r * (ix ? (iy ? 0 : norm - u) : (iy ? norm - v : u + v));
            double wout = ox + oy + in,
                   dout = (ix ? 0 : u * r) + (iy ? 0 : v * r) + out;
            for (int g = 0; g < 7; g++) {
              double b = C * (q[k + g] + (source ? source[k + g] : 0)) +
                         (left ? wx * left[g] : 0) + (up ? wy * up[g] : 0);
              double e = A * (q[p + g] + (source ? source[p + g] : 0)) +
                         (ix ? u * r * a[p + g - sx * 7] : 0) +
                         (iy ? v * r * a[p + g - sy * D * 7] : 0);
              double wd = C * st[k + g] + wout, dd = A * st[p + g] + dout;
              double inv = 1 / (wd * dd - in * out);
              a[k + g] = (b * dd + e * out) * inv;
              a[p + g] = (e * wd + b * in) * inv;
            }
          }
        }
      }
      for (int k = 0; k < N; k++)
        sum[k] += dir.w * a[k];
    }
  });
  fill(res, res + N, 0.);
  for (size_t j = 0; j < dirs.size(); j++)
    for (int k = 0; k < N; k++)
      res[k] += tmp[j][k];
}
