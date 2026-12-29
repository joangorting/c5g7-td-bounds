#include "geo.hpp"
#include <complex>
#include <dispatch/dispatch.h>
using namespace std;
using Z = complex<double>;
C5G7Model M;
struct Step {
  Z om[7];
  double fac;
  int k;
};
vector<vector<Step>> rays;
constexpr int nt = 8;
vector<Z> local[nt];
extern "C" void flight() {
  init_mats();
  M.build_geometry(0);
  M.build_tracks(4, .25, 2);
  rays.resize(2 * M.tracks.size());
  for (auto &o : local)
    o.resize(7 * M.R);
}
void reduce_sum(Z *out) {
  fill(out, out + 7 * M.R, Z{});
  for (auto &o : local)
    for (int j = 0; j < 7 * M.R; j++)
      out[j] += o[j];
}
// Inhomogeneous sweep for s times the transform of the flux perturbation.
// Source (S1-S0)phi0 + (Sigma0-Sigma1) psi0(l). Reconstruct psi0(l) exactly
// along each segment.
extern "C" void prepare(Z *sa, double *s0, double *s1, double *q0, double *dq,
                        Z *out) {
  dispatch_apply(nt, DISPATCH_APPLY_AUTO, ^(size_t l) {
    auto &o = local[l];
    fill(o.begin(), o.end(), Z{});
    for (size_t i = l; i < rays.size(); i += nt) {
      auto &tr = M.tracks[i / 2];
      int p = i % 2;
      auto &a = rays[i];
      a.resize(tr.segs.size());
      for (int d : {1, -1}) {
        double f0[7] = {};
        Z f[7] = {};
        for (int j = d == 1 ? 0 : int(a.size()) - 1;
             j >= 0 && j < int(a.size()); j += d) {
          auto seg = tr.segs[j];
          int k = 7 * seg.fsr;
          auto &z = a[j];
          z.k = k;
          double L = seg.len / M.pol_sin[p];
          z.fac =
              tr.weight * M.pol_w[p] * M.pol_sin[p] / M.fsr_vol_exact[seg.fsr];
          for (int g = 0; g < 7; g++) {
            int r = k + g;
            double b = s0[r], e0 = exp(-L * b);
            Z t = sa[r], e = exp(-L * t);
            z.om[g] = 1. - e;
            double diff = b - s1[r], q = q0[r] / b;
            Z h = (dq[r] + diff * q) / t;
            Z al = z.om[g] / (t * L), avg = h + al * (f[g] - h);
            f[g] = h + e * (f[g] - h);
            if (diff != 0) {
              Z factor = diff * (f0[g] - q) / (t - b);
              avg += factor * ((1 - e0) / (b * L) - al);
              f[g] += factor * (e0 - e);
            }
            o[r] += z.fac * L * avg;
            f0[g] = q + e0 * (f0[g] - q);
          }
        }
      }
    }
  });
  reduce_sum(out);
}
extern "C" void sweep(Z *q, Z *out) {
  dispatch_apply(nt, DISPATCH_APPLY_AUTO, ^(size_t l) {
    auto &o = local[l];
    fill(o.begin(), o.end(), Z{});
    for (size_t i = l; i < rays.size(); i += nt) {
      auto &a = rays[i];
      for (int d : {1, -1}) {
        Z f[7] = {};
        for (int j = d == 1 ? 0 : int(a.size()) - 1;
             j >= 0 && j < int(a.size()); j += d) {
          auto &z = a[j];
          for (int g = 0; g < 7; g++) {
            int r = z.k + g;
            Z h = (q[r] - f[g]) * z.om[g];
            o[r] += z.fac * h;
            f[g] += h;
          }
        }
      }
    }
  });
  reduce_sum(out);
}
