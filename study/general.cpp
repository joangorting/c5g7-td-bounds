#include <algorithm>
#include <cmath>
#include <dispatch/dispatch.h>
#include <vector>
using namespace std;
constexpr int W = 51 * DIV, D = 34 * DIV, B = W * W, R = B + D * D, N = R * 7;
constexpr double H = 1.26 / DIV, r = .54;
struct Cut {
  double A, C, ix, iy, ox, oy, out, in;
};
Cut cuts[10][DIV][DIV];
double measure(double lo, double hi, double u, double v) {
  double f = atan2(v, u), sum = 0;
  for (int k = -1; k <= 1; k++) {
    double a = max(lo, f - M_PI / 2 + 2 * k * M_PI),
           b = min(hi, f + M_PI / 2 + 2 * k * M_PI);
    if (a < b)
      sum += r * (u * (sin(b) - sin(a)) + v * (cos(a) - cos(b)));
  }
  return max(sum, 0.);
}
Cut makecut(int x, int y, double u, double v) {
  if (DIV == 1) {
    double a = M_PI * r * r, h = 2 * r * hypot(u, v);
    return {a, H * H - a, 0, 0, 0, 0, h, h};
  }
  double a = H / 2, t = asin(a / r), b = sqrt(r * r - a * a);
  double side = a * b + r * r * t - 2 * a * a,
         corner = (M_PI * r * r - 4 * side - H * H) / 4;
  bool ctr = x == 1 && y == 1;
  double A = ctr ? H * H : (x == 1 || y == 1 ? side : corner);
  auto face = [&](int i, int j) {
    return (i == 0 || i == 3) ? 0. : (j == 1 ? H : b - a);
  };
  double angle = atan2(double(y - 1), double(x - 1));
  double gap = (x == 1 || y == 1) ? t : M_PI / 4 - t;
  return {A,
          H * H - A,
          u * face(x, y),
          v * face(y, x),
          u * face(x + 1, y),
          v * face(y + 1, x),
          ctr ? 0 : measure(angle - gap, angle + gap, u, v),
          ctr ? 0 : measure(angle - gap, angle + gap, -u, -v)};
}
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
    for (int y = 0; y < DIV; y++)
      for (int x = 0; x < DIV; x++)
        cuts[j][y][x] = makecut(x, y, dirs[j].x, dirs[j].y);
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
          auto cc = cuts[l][sy == 1 ? y % DIV : DIV - 1 - y % DIV]
                        [sx == 1 ? x % DIV : DIV - 1 - x % DIV];
          double wx = H * u - (core ? cc.ix : 0.),
                 wy = H * v - (core ? cc.iy : 0.);
          double ox = H * u - (core ? cc.ox : 0.),
                 oy = H * v - (core ? cc.oy : 0.);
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
            double A = cc.A, C = cc.C, out = cc.out, in = cc.in;
            double wout = ox + oy + in, dout = cc.ox + cc.oy + out;
            for (int g = 0; g < 7; g++) {
              double b = C * (q[k + g] + (source ? source[k + g] : 0)) +
                         (left ? wx * left[g] : 0) + (up ? wy * up[g] : 0);
              double e = A * (q[p + g] + (source ? source[p + g] : 0)) +
                         (cc.ix ? cc.ix * a[p + g - sx * 7] : 0) +
                         (cc.iy ? cc.iy * a[p + g - sy * D * 7] : 0);
              double wd = C * st[k + g] + wout, dd = A * st[p + g] + dout;
              if (C == 0) {
                a[k + g] = 0;
                a[p + g] = e / dd;
                continue;
              }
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
