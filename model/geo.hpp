// Geometry excerpt adapted from c5g7_pinpower_flagship/src/build_c5g7_rc1.cpp
// (RC4_LICENSE).
#include <algorithm>
#include <array>
#include <chrono>
#include <cmath>
#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <sstream>
#include <string>
#include <thread>
#include <vector>

static constexpr int G = 7;
static constexpr double PITCH = 1.26;
static constexpr double R_PIN = 0.54;
static constexpr double CORE_L = 51.0 * PITCH;
static constexpr double PI = 3.141592653589793238462643383279502884;
static constexpr int NTHREADS = 4;

static const double TY2_SIN[2] = {0.363900, 0.899900};
static const double TY2_W[2] = {0.212854, 0.787146};
static const double TY3_SIN[3] = {0.166648, 0.537707, 0.932954};
static const double TY3_W[3] = {0.046233, 0.283619, 0.670148};

struct Mat {
  bool is_fuel;
};
static Mat MATS[7];
void init_mats() {
  for (int i = 0; i < 7; i++)
    MATS[i].is_fuel = (i < 4);
}
static const char *UO2_MAP[17] = {
    "UUUUUUUUUUUUUUUUU", "UUUUUUUUUUUUUUUUU", "UUUUUGUUGUUGUUUUU",
    "UUUGUUUUUUUUUGUUU", "UUUUUUUUUUUUUUUUU", "UUGUUGUUGUUGUUGUU",
    "UUUUUUUUUUUUUUUUU", "UUUUUUUUUUUUUUUUU", "UUGUUGUUFUUGUUGUU",
    "UUUUUUUUUUUUUUUUU", "UUUUUUUUUUUUUUUUU", "UUGUUGUUGUUGUUGUU",
    "UUUUUUUUUUUUUUUUU", "UUUGUUUUUUUUUGUUU", "UUUUUGUUGUUGUUUUU",
    "UUUUUUUUUUUUUUUUU", "UUUUUUUUUUUUUUUUU"};
static const char *MOX_MAP[17] = {
    "MMMMMMMMMMMMMMMMM", "MOOOOOOOOOOOOOOOM", "MOOOOGOOGOOGOOOOM",
    "MOOGOXXXXXXXOGOOM", "MOOOXXXXXXXXXOOOM", "MOGXXGXXGXXGXXGOM",
    "MOOXXXXXXXXXXXOOM", "MOOXXXXXXXXXXXOOM", "MOGXXGXXFXXGXXGOM",
    "MOOXXXXXXXXXXXOOM", "MOOXXXXXXXXXXXOOM", "MOGXXGXXGXXGXXGOM",
    "MOOOXXXXXXXXXOOOM", "MOOGOXXXXXXXOGOOM", "MOOOOGOOGOOGOOOOM",
    "MOOOOOOOOOOOOOOOM", "MMMMMMMMMMMMMMMMM"};
int sym_to_mat(char c) {
  switch (c) {
  case 'U':
    return 0;
  case 'M':
    return 1;
  case 'O':
    return 2;
  case 'X':
    return 3;
  case 'F':
    return 4;
  case 'G':
    return 5;
  default:
    return 6;
  }
}

struct Segment {
  int fsr;
  double len;
};
struct Track {
  double weight;
  std::vector<Segment> segs;
};

// Unified MOC class supporting BOTH compact 2-FSR/pin+3x3 reflector
// (mesh_mode=0, R=2670) and fine 5-FSR/pin+2x2 inner reflector (mesh_mode=1,
// R=8089)!
struct C5G7Model {
  int mesh_mode = 0; // 0 = compact (R=2670), 1 = fine (R=8089)
  int n_pol = 2;
  const double *pol_sin = TY2_SIN;
  const double *pol_w = TY2_W;
  int cell_type[51][51], cell_base[51][51], cell_in[51][51], cell_out[51][51];
  int R = 0, n_fuel_pins = 0;
  std::vector<int> fsr_mat, pin_px, pin_py, pin_assy, pin_fsr;
  std::vector<int>
      fsr_diag_perm; // exact diagonal mirror (x <-> y) permutation on FSRs!
  std::vector<double> fsr_vol_exact;
  std::vector<Track> tracks;

  void build_geometry(int mm) {
    mesh_mode = mm;
    R = 0;
    n_fuel_pins = 0;
    fsr_mat.clear();
    pin_px.clear();
    pin_py.clear();
    pin_assy.clear();
    pin_fsr.clear();
    fsr_vol_exact.clear();
    double a_pin = PI * R_PIN * R_PIN, a_mod = PITCH * PITCH - a_pin,
           a_cell = PITCH * PITCH;
    if (mesh_mode == 0) {
      int coarse_id[17][17];
      for (int i = 0; i < 17; ++i)
        for (int j = 0; j < 17; ++j)
          coarse_id[i][j] = -1;
      for (int py = 0; py < 51; ++py)
        for (int px = 0; px < 51; ++px) {
          int ax = px / 17, ay = py / 17, lx = px % 17, ly = py % 17, mat = 6,
              assy = -1;
          if (ay == 0 && ax == 0) {
            mat = sym_to_mat(UO2_MAP[ly][lx]);
            assy = 0;
          } else if (ay == 0 && ax == 1) {
            mat = sym_to_mat(MOX_MAP[ly][lx]);
            assy = 1;
          } else if (ay == 1 && ax == 0) {
            mat = sym_to_mat(MOX_MAP[ly][lx]);
            assy = 2;
          } else if (ay == 1 && ax == 1) {
            mat = sym_to_mat(UO2_MAP[ly][lx]);
            assy = 3;
          }
          if (assy >= 0) {
            int f0 = R++, f1 = R++;
            cell_in[py][px] = f0;
            cell_out[py][px] = f1;
            fsr_mat.push_back(mat);
            fsr_vol_exact.push_back(a_pin);
            if (MATS[mat].is_fuel) {
              n_fuel_pins++;
              pin_px.push_back(px);
              pin_py.push_back(py);
              pin_assy.push_back(assy);
              pin_fsr.push_back(f0);
            }
            fsr_mat.push_back(6);
            fsr_vol_exact.push_back(a_mod);
          } else if (px < 37 && py < 37) {
            int fw = R++;
            cell_in[py][px] = fw;
            cell_out[py][px] = -1;
            fsr_mat.push_back(6);
            fsr_vol_exact.push_back(a_cell);
          } else {
            int bx = px / 3, by = py / 3;
            if (coarse_id[by][bx] < 0) {
              coarse_id[by][bx] = R++;
              fsr_mat.push_back(6);
              fsr_vol_exact.push_back(0.0);
            }
            int fw = coarse_id[by][bx];
            cell_in[py][px] = fw;
            cell_out[py][px] = -1;
            fsr_vol_exact[fw] += a_cell;
          }
        }
      // Build exact diagonal permutation fsr_diag_perm (x <-> y)!
      fsr_diag_perm.assign(R, -1);
      for (int py = 0; py < 51; ++py)
        for (int px = 0; px < 51; ++px) {
          fsr_diag_perm[cell_in[py][px]] = cell_in[px][py];
          if (cell_out[py][px] >= 0)
            fsr_diag_perm[cell_out[py][px]] = cell_out[px][py];
        }
      for (int r = 0; r < R; ++r)
        if (fsr_diag_perm[r] < 0 || fsr_diag_perm[fsr_diag_perm[r]] != r) {
          std::fprintf(stderr, "Diag perm err\n");
          std::exit(1);
        }
    } else {
      for (int py = 0; py < 51; ++py)
        for (int px = 0; px < 51; ++px) {
          int ax = px / 17, ay = py / 17, lx = px % 17, ly = py % 17, mat = 6,
              assy = -1;
          if (ay == 0 && ax == 0) {
            mat = sym_to_mat(UO2_MAP[ly][lx]);
            assy = 0;
          } else if (ay == 0 && ax == 1) {
            mat = sym_to_mat(MOX_MAP[ly][lx]);
            assy = 1;
          } else if (ay == 1 && ax == 0) {
            mat = sym_to_mat(MOX_MAP[ly][lx]);
            assy = 2;
          } else if (ay == 1 && ax == 1) {
            mat = sym_to_mat(UO2_MAP[ly][lx]);
            assy = 3;
          }
          if (assy >= 0) {
            cell_type[py][px] = 0;
            cell_base[py][px] = R;
            int f0 = R++;
            fsr_mat.push_back(mat);
            fsr_vol_exact.push_back(a_pin);
            if (MATS[mat].is_fuel) {
              n_fuel_pins++;
              pin_px.push_back(px);
              pin_py.push_back(py);
              pin_assy.push_back(assy);
              pin_fsr.push_back(f0);
            }
            for (int q = 0; q < 4; ++q) {
              R++;
              fsr_mat.push_back(6);
              fsr_vol_exact.push_back(0.25 * a_mod);
            }
          } else if (px < 38 && py < 38) {
            cell_type[py][px] = 1;
            cell_base[py][px] = R;
            for (int q = 0; q < 4; ++q) {
              R++;
              fsr_mat.push_back(6);
              fsr_vol_exact.push_back(0.25 * a_cell);
            }
          } else {
            cell_type[py][px] = 2;
            cell_base[py][px] = R++;
            fsr_mat.push_back(6);
            fsr_vol_exact.push_back(a_cell);
          }
        }
    }
  }

  int locate_fine(int ix, int iy, double ax, double ay) const {
    int ct = cell_type[iy][ix], base = cell_base[iy][ix];
    if (ct == 2)
      return base;
    double dx = ax - (ix + 0.5) * PITCH, dy = ay - (iy + 0.5) * PITCH;
    int q = (dx >= 0 ? 1 : 0) + (dy >= 0 ? 2 : 0);
    if (ct == 1)
      return base + q;
    return (dx * dx + dy * dy < R_PIN * R_PIN) ? base : (base + 1 + q);
  }

  void build_tracks(int n_azim_q, double spacing, int npol) {
    n_pol = npol;
    pol_sin = (npol == 2) ? TY2_SIN : TY3_SIN;
    pol_w = (npol == 2) ? TY2_W : TY3_W;
    tracks.clear();
    std::vector<double> vnum(R, 0.0);
    double L = CORE_L;
    std::vector<double> ts;
    ts.reserve(1024);
    for (int m = 0; m < n_azim_q; ++m) {
      double phi = (m + 0.5) * (0.5 * PI) / n_azim_q, ux = std::cos(phi),
             uy = std::sin(phi), nx = -uy, ny = ux;
      int kmax = (int)std::ceil(L * (ux + uy) / spacing);
      double w_tr = spacing / (4.0 * n_azim_q);
      for (int k = 0; k < kmax; ++k) {
        double s = (k + 0.5) * spacing,
               t0 = std::max((-L - s * nx) / ux, (-L - s * ny) / uy),
               t1 = std::min((L - s * nx) / ux, (L - s * ny) / uy);
        if (t1 - t0 < 1e-9)
          continue;
        ts.clear();
        ts.push_back(t0);
        ts.push_back(t1);
        for (int ix = -51; ix <= 51; ++ix) {
          double t = (ix * PITCH - s * nx) / ux;
          if (t > t0 + 1e-11 && t < t1 - 1e-11)
            ts.push_back(t);
          if (mesh_mode == 1 && ix >= -38 && ix < 38) {
            double th = ((ix + 0.5) * PITCH - s * nx) / ux;
            if (th > t0 + 1e-11 && th < t1 - 1e-11)
              ts.push_back(th);
          }
        }
        for (int iy = -51; iy <= 51; ++iy) {
          double t = (iy * PITCH - s * ny) / uy;
          if (t > t0 + 1e-11 && t < t1 - 1e-11)
            ts.push_back(t);
          if (mesh_mode == 1 && iy >= -38 && iy < 38) {
            double th = ((iy + 0.5) * PITCH - s * ny) / uy;
            if (th > t0 + 1e-11 && th < t1 - 1e-11)
              ts.push_back(th);
          }
        }
        std::sort(ts.begin(), ts.end());
        Track tr;
        tr.weight = w_tr;
        tr.segs.reserve(ts.size() * 2);
        for (size_t i = 0; i + 1 < ts.size(); ++i) {
          double ta = ts[i], tb = ts[i + 1];
          if (tb - ta < 1e-11)
            continue;
          double tm = 0.5 * (ta + tb), xm = s * nx + tm * ux,
                 ym = s * ny + tm * uy, ax = std::fabs(xm), ay = std::fabs(ym);
          int ix = std::min(50, std::max(0, (int)(ax / PITCH))),
              iy = std::min(50, std::max(0, (int)(ay / PITCH)));
          if (mesh_mode == 0) {
            if (cell_out[iy][ix] < 0) {
              int f = cell_in[iy][ix];
              if (!tr.segs.empty() && tr.segs.back().fsr == f)
                tr.segs.back().len += (tb - ta);
              else
                tr.segs.push_back({f, tb - ta});
            } else {
              double cx = (xm >= 0 ? (ix + 0.5) : -(ix + 0.5)) * PITCH,
                     cy = (ym >= 0 ? (iy + 0.5) : -(iy + 0.5)) * PITCH;
              double dx0 = s * nx - cx, dy0 = s * ny - cy,
                     b = dx0 * ux + dy0 * uy,
                     disc = b * b - (dx0 * dx0 + dy0 * dy0 - R_PIN * R_PIN);
              if (disc <= 1e-18)
                tr.segs.push_back({cell_out[iy][ix], tb - ta});
              else {
                double sq = std::sqrt(disc), r1 = -b - sq, r2 = -b + sq, sub[4];
                int npts = 0;
                sub[npts++] = ta;
                if (r1 > ta + 1e-11 && r1 < tb - 1e-11)
                  sub[npts++] = r1;
                if (r2 > ta + 1e-11 && r2 < tb - 1e-11)
                  sub[npts++] = r2;
                sub[npts++] = tb;
                for (int j = 0; j + 1 < npts; ++j) {
                  double sm = 0.5 * (sub[j] + sub[j + 1]),
                         dxs = s * nx + sm * ux - cx,
                         dys = s * ny + sm * uy - cy;
                  int f = (dxs * dxs + dys * dys < R_PIN * R_PIN)
                              ? cell_in[iy][ix]
                              : cell_out[iy][ix];
                  tr.segs.push_back({f, sub[j + 1] - sub[j]});
                }
              }
            }
          } else {
            if (cell_type[iy][ix] != 0)
              tr.segs.push_back({locate_fine(ix, iy, ax, ay), tb - ta});
            else {
              double cx = (xm >= 0 ? (ix + 0.5) : -(ix + 0.5)) * PITCH,
                     cy = (ym >= 0 ? (iy + 0.5) : -(iy + 0.5)) * PITCH;
              double dx0 = s * nx - cx, dy0 = s * ny - cy,
                     b = dx0 * ux + dy0 * uy,
                     disc = b * b - (dx0 * dx0 + dy0 * dy0 - R_PIN * R_PIN);
              if (disc <= 1e-18)
                tr.segs.push_back({locate_fine(ix, iy, ax, ay), tb - ta});
              else {
                double sq = std::sqrt(disc), r1 = -b - sq, r2 = -b + sq, sub[4];
                int npts = 0;
                sub[npts++] = ta;
                if (r1 > ta + 1e-11 && r1 < tb - 1e-11)
                  sub[npts++] = r1;
                if (r2 > ta + 1e-11 && r2 < tb - 1e-11)
                  sub[npts++] = r2;
                sub[npts++] = tb;
                for (int j = 0; j + 1 < npts; ++j) {
                  double sm = 0.5 * (sub[j] + sub[j + 1]);
                  tr.segs.push_back(
                      {locate_fine(ix, iy, std::fabs(s * nx + sm * ux),
                                   std::fabs(s * ny + sm * uy)),
                       sub[j + 1] - sub[j]});
                }
              }
            }
          }
        }
        for (const auto &sg : tr.segs)
          vnum[sg.fsr] += 2.0 * w_tr * sg.len;
        tracks.push_back(std::move(tr));
      }
    }
    std::vector<double> sc(R);
    for (int r = 0; r < R; ++r)
      sc[r] = fsr_vol_exact[r] / vnum[r];
    size_t tot = 0;
    for (auto &tr : tracks) {
      tot += tr.segs.size();
      for (auto &sg : tr.segs)
        sg.len *= sc[sg.fsr];
    }
    std::printf("Built model mesh=%d n_az=%d sp=%.3f npol=%d => R=%d N=%d "
                "Tracks=%zu Segs=%zu\n",
                mesh_mode, n_azim_q, spacing, npol, R, R * G, tracks.size(),
                tot);
    std::fflush(stdout);
  }
};
