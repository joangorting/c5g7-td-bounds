// PUBLIC-OPEN-NUCLEAR RC1 Certificate Builder:
// OECD/NEA 2D C5G7 All-1,056-Pin Certified k_eff and Signed Adjoint
// Peak-Pin-Power Bounds. Generates compact zero-solver-trust binary witnesses +
// JSON summary for M1 (all 1,056 pins + 4 assemblies), M2 (dual-resolution
// ray/angle refinement), and M3 (5-FSR/pin spatial refinement reference).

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
  double st[G], ss[G][G], sf[G], nsf[G], chi[G];
  bool is_fuel;
};
static Mat MATS[7];
static const char *MAT_NAMES[7] = {"UO2",      "MOX-4.3%",        "MOX-7.0%",
                                   "MOX-8.7%", "Fission Chamber", "Guide Tube",
                                   "Water"};
static const char *ASSY_NAMES[4] = {"Inner_UO2", "MOX_NE", "MOX_SW",
                                    "Outer_UO2"};

void init_mats() {
  auto set_mat = [](int id, bool is_fuel, const double st[7],
                    const double ss_ft[49], const double sf[7],
                    const double nsf[7], const double chi[7]) {
    MATS[id].is_fuel = is_fuel;
    for (int g = 0; g < G; ++g) {
      MATS[id].st[g] = st[g];
      MATS[id].sf[g] = sf[g];
      MATS[id].nsf[g] = nsf[g];
      MATS[id].chi[g] = chi[g];
      for (int gp = 0; gp < G; ++gp)
        MATS[id].ss[g][gp] = ss_ft[gp * 7 + g];
    }
  };
  const double chi_f[7] = {5.87910E-01, 4.11760E-01, 3.39060E-04, 1.17610E-07,
                           0.,          0.,          0.};
  const double z7[7] = {0, 0, 0, 0, 0, 0, 0};
  {
    const double st[7] = {1.779490E-01, 3.298050E-01, 4.803880E-01,
                          5.543670E-01, 3.118010E-01, 3.951680E-01,
                          5.644060E-01};
    const double ss[49] = {
        1.275370E-01, 4.237800E-02, 9.437400E-06, 5.516300E-09, 0.,
        0.,           0.,           0.,           3.244560E-01, 1.631400E-03,
        3.142700E-09, 0.,           0.,           0.,           0.,
        0.,           4.509400E-01, 2.679200E-03, 0.,           0.,
        0.,           0.,           0.,           0.,           4.525650E-01,
        5.566400E-03, 0.,           0.,           0.,           0.,
        0.,           1.252500E-04, 2.714010E-01, 1.025500E-02, 1.002100E-08,
        0.,           0.,           0.,           0.,           1.296800E-03,
        2.658020E-01, 1.680900E-02, 0.,           0.,           0.,
        0.,           0.,           8.545800E-03, 2.730800E-01};
    const double sf[7] = {7.212060E-03, 8.193010E-04, 6.453200E-03,
                          1.856480E-02, 1.780840E-02, 8.303480E-02,
                          2.160040E-01};
    const double nsf[7] = {2.005998E-02, 2.027303E-03, 1.570599E-02,
                           4.518301E-02, 4.334208E-02, 2.020901E-01,
                           5.257105E-01};
    set_mat(0, true, st, ss, sf, nsf, chi_f);
  }
  {
    const double st[7] = {1.787310E-01, 3.308490E-01, 4.837720E-01,
                          5.669220E-01, 4.262270E-01, 6.789970E-01,
                          6.828520E-01};
    const double ss[49] = {
        1.288760E-01, 4.141300E-02, 8.229000E-06, 5.040500E-09, 0.,
        0.,           0.,           0.,           3.254520E-01, 1.639500E-03,
        1.598200E-09, 0.,           0.,           0.,           0.,
        0.,           4.531880E-01, 2.614200E-03, 0.,           0.,
        0.,           0.,           0.,           0.,           4.571730E-01,
        5.539400E-03, 0.,           0.,           0.,           0.,
        0.,           1.604600E-04, 2.768140E-01, 9.312700E-03, 9.165600E-09,
        0.,           0.,           0.,           0.,           2.005100E-03,
        2.529620E-01, 1.485000E-02, 0.,           0.,           0.,
        0.,           0.,           8.494800E-03, 2.650070E-01};
    const double sf[7] = {7.62704E-03, 8.76898E-04, 5.69835E-03, 2.28872E-02,
                          1.07635E-02, 2.32757E-01, 2.48968E-01};
    const double nsf[7] = {2.175300E-02, 2.535103E-03, 1.626799E-02,
                           6.547410E-02, 3.072409E-02, 6.666510E-01,
                           7.139904E-01};
    set_mat(1, true, st, ss, sf, nsf, chi_f);
  }
  {
    const double st[7] = {1.813230E-01, 3.343680E-01, 4.937850E-01,
                          5.912160E-01, 4.741980E-01, 8.336010E-01,
                          8.536030E-01};
    const double ss[49] = {
        1.304570E-01, 4.179200E-02, 8.510500E-06, 5.132900E-09, 0.,
        0.,           0.,           0.,           3.284280E-01, 1.643600E-03,
        2.201700E-09, 0.,           0.,           0.,           0.,
        0.,           4.583710E-01, 2.533100E-03, 0.,           0.,
        0.,           0.,           0.,           0.,           4.637090E-01,
        5.476600E-03, 0.,           0.,           0.,           0.,
        0.,           1.761900E-04, 2.823130E-01, 8.728900E-03, 9.001600E-09,
        0.,           0.,           0.,           0.,           2.276000E-03,
        2.497510E-01, 1.311400E-02, 0.,           0.,           0.,
        0.,           0.,           8.864500E-03, 2.595290E-01};
    const double sf[7] = {8.25446E-03, 1.32565E-03, 8.42156E-03, 3.28730E-02,
                          1.59636E-02, 3.23794E-01, 3.62803E-01};
    const double nsf[7] = {2.381395E-02, 3.858689E-03, 2.413400E-02,
                           9.436622E-02, 4.576988E-02, 9.281814E-01,
                           1.043200E+00};
    set_mat(2, true, st, ss, sf, nsf, chi_f);
  }
  {
    const double st[7] = {1.830450E-01, 3.367050E-01, 5.005070E-01,
                          6.061740E-01, 5.027540E-01, 9.210280E-01,
                          9.552310E-01};
    const double ss[49] = {
        1.315040E-01, 4.204600E-02, 8.697200E-06, 5.193800E-09, 0.,
        0.,           0.,           0.,           3.304030E-01, 1.646300E-03,
        2.600600E-09, 0.,           0.,           0.,           0.,
        0.,           4.617920E-01, 2.474900E-03, 0.,           0.,
        0.,           0.,           0.,           0.,           4.680210E-01,
        5.433000E-03, 0.,           0.,           0.,           0.,
        0.,           1.859700E-04, 2.857710E-01, 8.397300E-03, 8.928000E-09,
        0.,           0.,           0.,           0.,           2.391600E-03,
        2.476140E-01, 1.232200E-02, 0.,           0.,           0.,
        0.,           0.,           8.968100E-03, 2.560930E-01};
    const double sf[7] = {8.67209E-03, 1.62426E-03, 1.02716E-02, 3.90447E-02,
                          1.92576E-02, 3.74888E-01, 4.30599E-01};
    const double nsf[7] = {2.518600E-02, 4.739509E-03, 2.947805E-02,
                           1.122500E-01, 5.530301E-02, 1.074999E+00,
                           1.239298E+00};
    set_mat(3, true, st, ss, sf, nsf, chi_f);
  }
  {
    const double st[7] = {1.260320E-01, 2.931600E-01, 2.842500E-01,
                          2.810200E-01, 3.344600E-01, 5.656400E-01,
                          1.172140E+00};
    const double ss[49] = {
        6.616590E-02, 5.907000E-02, 2.833400E-04, 1.462200E-06, 2.064200E-08,
        0.,           0.,           0.,           2.403770E-01, 5.243500E-02,
        2.499000E-04, 1.923900E-05, 2.987500E-06, 4.214000E-07, 0.,
        0.,           1.834250E-01, 9.228800E-02, 6.936500E-03, 1.079000E-03,
        2.054300E-04, 0.,           0.,           0.,           7.907690E-02,
        1.699900E-01, 2.586000E-02, 4.925600E-03, 0.,           0.,
        0.,           3.734000E-05, 9.975700E-02, 2.067900E-01, 2.447800E-02,
        0.,           0.,           0.,           0.,           9.174200E-04,
        3.167740E-01, 2.387600E-01, 0.,           0.,           0.,
        0.,           0.,           4.979300E-02, 1.099100E+00};
    const double sf[7] = {4.79002E-09, 5.82564E-09, 4.63719E-07, 5.24406E-06,
                          1.45390E-07, 7.14972E-07, 2.08041E-06};
    const double nsf[7] = {1.323401E-08, 1.434500E-08, 1.128599E-06,
                           1.276299E-05, 3.538502E-07, 1.740099E-06,
                           5.063302E-06};
    set_mat(4, false, st, ss, sf, nsf, chi_f);
  }
  {
    const double st[7] = {1.260320E-01, 2.931600E-01, 2.842400E-01,
                          2.809600E-01, 3.344400E-01, 5.656400E-01,
                          1.172150E+00};
    const double ss[49] = {
        6.616590E-02, 5.907000E-02, 2.833400E-04, 1.462200E-06, 2.064200E-08,
        0.,           0.,           0.,           2.403770E-01, 5.243500E-02,
        2.499000E-04, 1.923900E-05, 2.987500E-06, 4.214000E-07, 0.,
        0.,           1.832970E-01, 9.239700E-02, 6.944600E-03, 1.080300E-03,
        2.056700E-04, 0.,           0.,           0.,           7.885110E-02,
        1.701400E-01, 2.588100E-02, 4.929700E-03, 0.,           0.,
        0.,           3.733300E-05, 9.973720E-02, 2.067900E-01, 2.447800E-02,
        0.,           0.,           0.,           0.,           9.172600E-04,
        3.167650E-01, 2.387700E-01, 0.,           0.,           0.,
        0.,           0.,           4.979200E-02, 1.099120E+00};
    set_mat(5, false, st, ss, z7, z7, z7);
  }
  {
    const double st[7] = {1.592060E-01, 4.129700E-01, 5.903100E-01,
                          5.843500E-01, 7.180000E-01, 1.254450E+00,
                          2.650380E+00};
    const double ss[49] = {
        4.447770E-02, 1.134000E-01, 7.234700E-04, 3.749900E-06, 5.318400E-08,
        0.,           0.,           0.,           2.823340E-01, 1.299400E-01,
        6.234000E-04, 4.800200E-05, 7.448600E-06, 1.045500E-06, 0.,
        0.,           3.452560E-01, 2.245700E-01, 1.699900E-02, 2.644300E-03,
        5.034400E-04, 0.,           0.,           0.,           9.102840E-02,
        4.155100E-01, 6.373200E-02, 1.213900E-02, 0.,           0.,
        0.,           7.143700E-05, 1.391380E-01, 5.118200E-01, 6.122900E-02,
        0.,           0.,           0.,           0.,           2.215700E-03,
        6.999130E-01, 5.373200E-01, 0.,           0.,           0.,
        0.,           0.,           1.324400E-01, 2.480700E+00};
    set_mat(6, false, st, ss, z7, z7, z7);
  }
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
            for (int q = 0; q < 8; ++q) {
              R++;
              fsr_mat.push_back(6);
              fsr_vol_exact.push_back(0.125 * a_mod);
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
    return (dx * dx + dy * dy < R_PIN * R_PIN)
               ? base
               : (base + 1 + 2 * q + int(std::abs(dx) > std::abs(dy)));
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
              double sub[6] = {ta, tb};
              int npts = 2;
              auto add = [&](double v) {
                if (v > ta + 1e-11 && v < tb - 1e-11)
                  sub[npts++] = v;
              };
              if (disc > 1e-18) {
                add(-b - std::sqrt(disc));
                add(-b + std::sqrt(disc));
              }
              add(-(dx0 - dy0) / (ux - uy));
              add(-(dx0 + dy0) / (ux + uy));
              std::sort(sub, sub + npts);
              for (int j = 0; j + 1 < npts; ++j) {
                double sm = 0.5 * (sub[j] + sub[j + 1]);
                int r = locate_fine(ix, iy, std::fabs(s * nx + sm * ux),
                                    std::fabs(s * ny + sm * uy));
                if (!tr.segs.empty() && tr.segs.back().fsr == r)
                  tr.segs.back().len += sub[j + 1] - sub[j];
                else
                  tr.segs.push_back({r, sub[j + 1] - sub[j]});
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
