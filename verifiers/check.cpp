#include "geo.hpp"
#include <cfenv>
#include <dispatch/dispatch.h>
#include <limits>
#include <stdexcept>
#pragma STDC FENV_ACCESS ON
using namespace std;
constexpr int R = 2670, N = 7 * R, n = N + 8480, nt = 8;
using V = vector<double>;
void need(bool t, const char *s) {
  if (!t)
    throw runtime_error(s);
}
void rd(istream &f, double *x, int m, bool pos = true) {
  need(bool(f.read((char *)x, m * 8)), "truncated");
  for (int i = 0; i < m; i++)
    need(isfinite(x[i]) && x[i] < 1e20 && (pos ? x[i] > 0 : x[i] >= 0),
         "data range");
}
void data(istream &f, V &a, bool positive = false) {
  rd(f, a.data(), a.size(), positive);
}
struct Seg {
  int k;
  double e[7], om[7], a[7], b[7];
};
C5G7Model M;
vector<vector<Seg>> ray;
V vel(N), powr(N), ns(N), pr(N), de(8 * N), lam(8), st[3], sc[3];
int yp[R];
double ql, qh, anchor;
V local[nt];
int phase = -1;
// The geometry and positive transfer factors are fixed binary64 inputs.
// Construct in round-to-nearest. No transcendental is used for interval
// arithmetic.
void build(int l) {
  need(!fesetround(FE_TONEAREST), "nearest");
  phase = l;
  ray.resize(2 * M.tracks.size());
  for (size_t j = 0; j < ray.size(); j++) {
    auto &t = M.tracks[j / 2];
    int p = j % 2;
    auto &a = ray[j];
    a.resize(t.segs.size());
    int i = 0;
    for (auto s : t.segs) {
      Seg &z = a[i++];
      int k = z.k = s.fsr * 7;
      double w = t.weight * M.pol_w[p] * s.len / M.fsr_vol_exact[s.fsr];
      for (int g = 0; g < 7; g++) {
        double tau = st[l][k + g] * s.len / M.pol_sin[p];
        double o = -expm1(-tau), alpha = o / tau;
        z.e[g] = 1 - o;
        z.om[g] = o;
        z.a[g] = w * alpha;
        z.b[g] = w * (1 - alpha);
        need(o > 0 && o <= 1 && alpha > 0 && alpha <= 1 && w > 0 && isfinite(w),
             "positive sweep");
      }
    }
  }
  need(!fesetround(FE_UPWARD), "upward");
}
void sweep(const V &src, V &res) {
  const double *q = src.data();
  dispatch_apply(nt, DISPATCH_APPLY_AUTO, ^(size_t l) {
    int old = fegetround();
    if (fesetround(FE_UPWARD))
      abort();
    volatile double one = 1, tiny = 0x1p-54;
    if (!(one + tiny > one))
      abort();
    V &o = local[l];
    fill(o.begin(), o.end(), 0.);
    for (size_t i = l; i < ray.size(); i += nt) {
      auto &a = ray[i];
      for (int d : {1, -1}) {
        double f[7] = {};
        for (int j = d == 1 ? 0 : int(a.size()) - 1;
             j >= 0 && j < int(a.size()); j += d) {
          auto &z = a[j];
          int k = z.k;
          for (int g = 0; g < 7; g++) {
            o[k + g] += z.a[g] * f[g] + z.b[g] * q[k + g];
            f[g] = z.e[g] * f[g] + z.om[g] * q[k + g];
          }
        }
      }
    }
    if (fesetround(old))
      abort();
  });
  need(fegetround() == FE_UPWARD, "restore");
  fill(res.begin(), res.begin() + N, 0.);
  for (auto &o : local)
    for (int j = 0; j < N; j++)
      res[j] += o[j];
}
double production(int k, const double *y, int sign, double q) {
  double u = 0;
  for (int g = 0; g < 7; g++)
    u += ns[k + g] * (sign * y[k + g]);
  return u * q;
}
// Upper bound on sign * T Q or sign * A y, by monotonic operations on signed
// inputs
V applyBound(const double *y, int sign, double q, bool steady,
             bool fixed = false) {
  V src(N), out(n);
  auto &s = st[phase];
  auto &S = sc[phase];
  for (int r = 0; r < R; r++) {
    int k = r * 7, j = yp[r];
    double u = (r == 0 && fixed) ? sign * anchor : production(k, y, sign, q);
    for (int g = k; g < k + 7; g++) {
      double a = pr[g] * u;
      for (int h = 0; h < 7; h++)
        a += S[7 * g + h] * (sign * y[k + h]);
      if (j >= 0)
        for (int h = 0; h < 8; h++)
          a += de[8 * g + h] * (steady ? u : sign * y[j + h]);
      src[g] = a / s[g];
    }
    if (j >= 0 && !steady)
      for (int h = 0; h < 8; h++)
        out[j + h] = lam[h] * (u - sign * y[j + h]);
  }
  sweep(src, out);
  if (!steady)
    for (int i = 0; i < N; i++)
      out[i] = ((out[i] - sign * y[i]) * s[i]) * vel[i];
  return out;
}
void setup() {
  ifstream f("input.dat", ios::binary);
  data(f, vel, true);
  data(f, powr);
  data(f, ns);
  data(f, pr);
  data(f, de);
  data(f, lam, true);
  for (int j = 0; j < 3; j++) {
    st[j].resize(N);
    sc[j].resize(7 * N);
    data(f, st[j], true);
    data(f, sc[j]);
  }
  need(f.peek() == EOF && f.eof(), "input length");
  init_mats();
  M.build_geometry(0);
  M.build_tracks(4, .25, 2);
  need(M.R == R && M.n_fuel_pins == 1056 && M.tracks.size() == 1318,
       "geometry");
  int k = N;
  for (int r = 0; r < R; r++) {
    yp[r] = M.fsr_mat[r] <= 4 ? k : -1;
    if (yp[r] >= 0)
      k += 8;
    else
      for (int i = r * 7; i < r * 7 + 7; i++) {
        need(ns[i] == 0 && pr[i] == 0, "empty production");
        for (int j = 0; j < 8; j++)
          need(de[i * 8 + j] == 0, "empty precursor");
      }
  }
  need(k == n && ns[0] > 0, "dimension");
  for (auto &v : local)
    v.resize(N);
  build(0);
}
double initial(double *y) {
  ifstream f("start.dat", ios::binary);
  rd(f, &ql, 1);
  rd(f, &qh, 1);
  rd(f, &anchor, 1);
  need(qh > ql, "q order");
  V z(N), lo(n), hi(n);
  for (int j = 0; j < 4; j++) {
    bool fixed = j >= 2;
    int sign = (j == 0 || j == 3) ? 1 : -1;
    double q = j % 2 ? qh : ql;
    data(f, z, true);
    V a = applyBound(z.data(), sign, q, true, fixed);
    double worst = -1;
    for (int i = 0; i < N; i++) {
      double diff = (a[i] - sign * z[i]) / z[i];
      need(isfinite(diff), "initial range");
      worst = max(worst, diff);
    }
    cout << "test " << j << " upper relative residual " << worst << endl;
    need(worst < 0, "root inequalities");
    if (fixed) {
      V &w = j == 2 ? lo : hi;
      copy(z.begin(), z.end(), w.begin());
      for (int r = 0; r < R; r++)
        if (yp[r] >= 0)
          for (int h = 0; h < 8; h++)
            w[yp[r] + h] = sign * production(r * 7, z.data(), sign, q);
    }
  }
  rd(f, y, n);
  need(f.peek() == EOF && f.eof(), "start length");
  double e = 0;
  for (int i = 0; i < n; i++) {
    need(lo[i] > 0 && lo[i] <= hi[i] && isfinite(hi[i]), "initial bounds");
    e = max({e, (hi[i] - y[i]) / y[i], (y[i] - lo[i]) / y[i]});
  }
  cout << "q [" << ql << "," << qh << "] initial delta " << e << endl;
  need(e < 1e-4, "start");
  return e;
}
double power(double *z, int sign) {
  double u = 0;
  for (int i = 0; i < N; i++)
    u += powr[i] * (sign * z[i]);
  need(isfinite(u) && sign * u > 0, "power");
  return sign * u;
}
#include "ramp.hpp"
int main(int argc, char **argv) try {
  auto t = chrono::steady_clock::now();
  cout << setprecision(17);
  setup();
  if (argc == 2 && string(argv[1]) == "factors") {
    for (int l = 0; l < 3; l++) {
      if (phase != l)
        build(l);
      for (auto &track : ray) {
        uint64_t count = track.size();
        cout.write((const char *)&count, 8);
        for (auto &z : track) {
          cout.write((const char *)&z.k, 4);
          for (const double *v : {z.e, z.om, z.a, z.b})
            cout.write((const char *)v, 56);
        }
      }
    }
    cout.flush();
    need(bool(cout), "factor output");
    return 0;
  }
  V y(6 * n);
  double e = initial(y.data());
  if (argc == 2 && string(argv[1]) == "root")
    return 0;
  bool spot = argc==2 && string(argv[1])=="spot";
  need(argc == 1 || spot, "usage");
  bool ramp = getenv("CASE") && string(getenv("CASE")).substr(0,3)!="TD0";
  if(ramp)rampSetup();
  V input(n);
  data(cin, input, true);
  need(equal(input.begin(), input.end(), y.begin()), "start mismatch");
  double p0l = power(y.data(), -1), p0h = power(y.data(), 1);
  ofstream out("envelope.pending");
  out << "a_ps,b_ps,eps_up_1e15,B_up_1e15,ratio_up_1e12";
  for (int j = 0; j < 6; j++)
    out << ",lo" << j << "_1e12,hi" << j << "_1e12";
  out << '\n';
  constexpr int64_t sec = 1000000000000LL;
  int64_t a = 0, b;
  double B = 0, mx = 1;
  int count = 0;
  while (a < 10 * sec) {
    need(bool(cin.read((char *)&b, 8)) && a < b &&
             b <= (a < sec       ? sec
                   : a < 2 * sec ? 2 * sec
                                 : 10 * sec) &&
             ++count < 5000,
         "time");
    rd(cin, y.data() + n, 5 * n);
    int j = a < sec ? 1 : a < 2 * sec ? 2 : 0;
    if (ramp && a==2*sec)build(0);
    if (!ramp && j != phase)
      build(j);
    double hl = -(-double(b - a) / 1e12), hh = double(b - a) / 1e12, err = 0;
    if(ramp && a<2*sec)err=rampResidual(y,a,b,hl,hh);
    else for (int d = 0; d <= 5; d++)
      for (int sign : {1, -1}) {
        double *z = y.data() + d * n;
        V w = applyBound(z, sign, sign == 1 ? qh : ql, false);
        for (int i = 0; i < n; i++) {
          double r = w[i] * (w[i] >= 0 ? hh : hl);
          if (d > 0)
            r += d * (sign * z[i - n] - sign * z[i]);
          if (d < 5)
            r += (5 - d) * (sign * z[i] - sign * z[i + n]);
          need(isfinite(r), "range");
          err = max(err, r / z[i]);
        }
      }
    B += err;
    need(B < .1, "budget");
    double shrink = -(B - 1), initialLow = -(e - 1);
    double lowfac = -(-shrink * initialLow), big = 1 + e;
    double lowDen = p0h * big, upDen = -(-p0l * lowfac);
    uint64_t lo[6], hi[6];
    for (int d = 0; d <= 5; d++) {
      double lower =
          -(((-power(y.data() + d * n, -1) * lowfac) / lowDen) * 1e12);
      double upper = ((power(y.data() + d * n, 1) * big) / upDen) * 1e12;
      need(lower >= 1 && upper < 0x1p52 && lower <= upper, "output");
      lo[d] = floor(lower);
      hi[d] = ceil(upper);
      mx = max(mx, double(hi[d]) / lo[d]);
    }
    uint64_t ratio = ceil(mx * 1e12);
    out << a << ',' << b << ',' << uint64_t(ceil(err * 1e15)) << ','
        << uint64_t(ceil(B * 1e15)) << ',' << ratio;
    for (int d = 0; d <= 5; d++)
      out << ',' << lo[d] << ',' << hi[d];
    out << '\n';
    if (count % 25 == 0 || b % sec == 0)
      cout << count << " ps " << b << " B " << B << " ratio " << ratio
           << " power " << lo[5] << " " << hi[5] << endl;
    copy(y.begin() + 5 * n, y.end(), y.begin());
    a = b;
    if(spot) break;
  }
  need(cin.peek() == EOF && cin.eof(), "trailing");
  out.close();
  need(bool(out) && mx <= 1.01, "ratio/write");
  need(!rename("envelope.pending", "envelope.csv"), "publish");
  cout << (spot?"SPOT":"PASS") << " pieces " << count << " max_ratio_e12 "
       << uint64_t(ceil(mx * 1e12)) << " seconds "
       << chrono::duration<double>(chrono::steady_clock::now() - t).count()
       << endl;
  return 0;
} catch (const exception &e) {
  cerr << "REJECT " << e.what() << endl;
  return 1;
}
