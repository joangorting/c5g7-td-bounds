#include "geo.hpp"
#include <dispatch/dispatch.h>
C5G7Model M;
struct Step {
  double e[7], c;
  int r;
};
std::vector<std::vector<Step>> rays;
constexpr int nt = 8;
std::vector<double> out[nt];
extern "C" int setup(int mode, int *mat, int *bank, double *vol) {
  init_mats();
  M.build_geometry(mode >= 3);
  M.build_tracks(mode == 1 ? 4 : 8,
                 mode == 1   ? .25
                 : mode == 2 ? .1
                             : .075,
                 mode == 1 ? 2 : 3);
  for (int r = 0; r < M.R; r++) {
    mat[r] = M.fsr_mat[r];
    vol[r] = M.fsr_vol_exact[r];
  }
  for (int y = 0; y < 34; y++)
    for (int x = 0; x < 34; x++) {
      int r = mode >= 3 ? M.cell_base[y][x] : M.cell_in[y][x];
      bank[r] = 1 + x / 17 + 2 * (y / 17);
      bank[r + 1] = -1;
      if (mode >= 3)
        for (int j = 2; j <= 4; j++)
          bank[r + j] = -1;
    }
  rays.resize(M.tracks.size() * M.n_pol);
  for (auto &o : out)
    o.resize(M.R * 7);
  return M.R;
}
extern "C" void prep(double *st) {
  dispatch_apply(rays.size(), DISPATCH_APPLY_AUTO, ^(size_t i) {
    int p = i % M.n_pol;
    auto &t = M.tracks[i / M.n_pol];
    auto &a = rays[i];
    a.resize(t.segs.size());
    int j = 0;
    for (auto s : t.segs) {
      auto &z = a[j++];
      z.r = s.fsr * 7;
      z.c = t.weight * M.pol_w[p] * M.pol_sin[p] / M.fsr_vol_exact[s.fsr];
      for (int g = 0; g < 7; g++)
        z.e[g] = 1 - exp(-st[z.r + g] * s.len / M.pol_sin[p]);
    }
  });
}
// input Q/Sigma; output sum of current changes per volume
extern "C" void apply(double *q, double *res) {
  dispatch_apply(nt, DISPATCH_APPLY_AUTO, ^(size_t l) {
    auto &o = out[l];
    std::fill(o.begin(), o.end(), 0.);
    for (size_t i = l; i < rays.size(); i += nt) {
      auto &a = rays[i];
      for (int d : {1, -1}) {
        double f[7] = {};
        for (int j = d == 1 ? 0 : int(a.size()) - 1; j >= 0 && j < a.size();
             j += d) {
          auto &z = a[j];
          int r = z.r;
#pragma clang loop unroll(full)
          for (int g = 0; g < 7; g++) {
            double h = (q[r + g] - f[g]) * z.e[g];
            o[r + g] += z.c * h;
            f[g] += h;
          }
        }
      }
    }
  });
  std::fill(res, res + 7 * M.R, 0.);
  for (auto &o : out)
    for (int j = 0; j < M.R * 7; j++)
      res[j] += o[j];
}
