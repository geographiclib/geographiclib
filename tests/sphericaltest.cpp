/**
 * \file sphericaltest.cpp
 * \brief Test SphericalEngine, SphericalHarmonic{,1,2}, and CircularEngine
 *
 * Copyright (c) Charles Karney (2026) <karney@alum.mit.edu> and licensed
 * under the MIT/X11 License.  For more information, see
 * https://geographiclib.sourceforge.io/
 **********************************************************************/

#include <cmath>
#include <iostream>
#include <limits>
#include <vector>
#include <GeographicLib/Math.hpp>
#include <GeographicLib/Utility.hpp>
#include <GeographicLib/SphericalHarmonic.hpp>
#include <GeographicLib/SphericalHarmonic1.hpp>
#include <GeographicLib/SphericalHarmonic2.hpp>
#include <GeographicLib/CircularEngine.hpp>

using namespace std;
using namespace GeographicLib;

typedef Math::real T;

static int checkClose(const char* name, T actual, T expected, T tol) {
  T err = fabs(actual - expected);
  if (err <= tol)
    return 0;
  cout << name << " failed: actual=" << actual << " expected=" << expected
       << " err=" << err << " tol=" << tol << "\n";
  return 1;
}

static int checkExactZero(const char* name, T actual, T expected) {
  if (actual == 0 && expected == 0 && signbit(actual) == signbit(expected))
    return 0;
  cout << name << " failed: actual=" << actual << " (sign="
       << signbit(actual) << ") expected=" << expected << " (sign="
       << signbit(expected) << ")\n";
  return 1;
}

// Reference single-order Clenshaw evaluation (direct transcription of the
// recurrences documented in SphericalEngine.cpp) for cross-checking batched
// order evaluation across degrees, orders, normalizations, and L = 1..3.
static T refEval(bool gradp, unsigned norm,
                 const vector<SphericalEngine::coeff>& cs,
                 const vector<T>& f,
                 T x, T y, T z, T a,
                 T& gradx, T& grady, T& gradz) {
  int L = int(cs.size());
  int N = cs[0].nmx(), M = cs[0].mmx();
  T p = hypot(x, y),
    cl = p != 0 ? x / p : 1,
    sl = p != 0 ? y / p : 0,
    r = hypot(z, p),
    t = r != 0 ? z / r : 0,
    eps = numeric_limits<T>::epsilon() * sqrt(numeric_limits<T>::epsilon()),
    u = r != 0 ? fmax(p / r, eps) : 1,
    q = a / r,
    q2 = Math::sq(q),
    uq = u * q,
    uq2 = Math::sq(uq),
    tu = t / u;
  T scale = T(pow(T(numeric_limits<T>::radix),
                  -3 * (numeric_limits<T>::max_exponent < (1 << 14) ?
                        numeric_limits<T>::max_exponent : (1 << 14)) / 5));
  int rootN = max(2 * max(N, 0) + 5, 15) + 1;
  vector<T> root(rootN);
  for (int l = 0; l < rootN; ++l)
    root[l] = sqrt(T(l));

  T vc = 0, vc2 = 0, vs = 0, vs2 = 0;
  T vrc = 0, vrc2 = 0, vrs = 0, vrs2 = 0;
  T vtc = 0, vtc2 = 0, vts = 0, vts2 = 0;
  T vlc = 0, vlc2 = 0, vls = 0, vls2 = 0;
  vector<int> k(L);
  for (int m = M; m >= 0; --m) {
    T wc = 0, wc2 = 0, ws = 0, ws2 = 0;
    T wrc = 0, wrc2 = 0, wrs = 0, wrs2 = 0;
    T wtc = 0, wtc2 = 0, wts = 0, wts2 = 0;
    for (int l = 0; l < L; ++l)
      k[l] = cs[l].index(N, m) + 1;
    for (int n = N; n >= m; --n) {
      T w, A, Ax, B, R;
      if (norm == SphericalEngine::FULL) {
        w = root[2 * n + 1] / (root[n - m + 1] * root[n + m + 1]);
        Ax = q * w * root[2 * n + 3];
        A = t * Ax;
        B = -q2 * root[2 * n + 5] / (w * root[n - m + 2] * root[n + m + 2]);
      } else {
        w = root[n - m + 1] * root[n + m + 1];
        Ax = q * T(2 * n + 1) / w;
        A = t * Ax;
        B = -q2 * w / (root[n - m + 2] * root[n + m + 2]);
      }
      R = cs[0].Cv(--k[0]);
      for (int l = 1; l < L; ++l)
        R += cs[l].Cv(--k[l], n, m, f[l]);
      R *= scale;
      w = A * wc + B * wc2 + R; wc2 = wc; wc = w;
      if (gradp) {
        w = A * wrc + B * wrc2 + T(n + 1) * R; wrc2 = wrc; wrc = w;
        w = A * wtc + B * wtc2 - u * Ax * wc2; wtc2 = wtc; wtc = w;
      }
      if (m) {
        R = cs[0].Sv(k[0]);
        for (int l = 1; l < L; ++l)
          R += cs[l].Sv(k[l], n, m, f[l]);
        R *= scale;
        w = A * ws + B * ws2 + R; ws2 = ws; ws = w;
        if (gradp) {
          w = A * wrs + B * wrs2 + T(n + 1) * R; wrs2 = wrs; wrs = w;
          w = A * wts + B * wts2 - u * Ax * ws2; wts2 = wts; wts = w;
        }
      }
    }
    if (m) {
      T v, A, B;
      if (norm == SphericalEngine::FULL) {
        v = root[2] * root[2 * m + 3] / root[m + 1];
        A = cl * v * uq;
        B = -v * root[2 * m + 5] / (root[8] * root[m + 2]) * uq2;
      } else {
        v = root[2] * root[2 * m + 1] / root[m + 1];
        A = cl * v * uq;
        B = -v * root[2 * m + 3] / (root[8] * root[m + 2]) * uq2;
      }
      v = A * vc + B * vc2 + wc; vc2 = vc; vc = v;
      v = A * vs + B * vs2 + ws; vs2 = vs; vs = v;
      if (gradp) {
        wtc += m * tu * wc; wts += m * tu * ws;
        v = A * vrc + B * vrc2 + wrc; vrc2 = vrc; vrc = v;
        v = A * vrs + B * vrs2 + wrs; vrs2 = vrs; vrs = v;
        v = A * vtc + B * vtc2 + wtc; vtc2 = vtc; vtc = v;
        v = A * vts + B * vts2 + wts; vts2 = vts; vts = v;
        v = A * vlc + B * vlc2 + m * ws; vlc2 = vlc; vlc = v;
        v = A * vls + B * vls2 - m * wc; vls2 = vls; vls = v;
      }
    } else {
      T A = norm == SphericalEngine::FULL ? root[3] * uq : uq;
      T B = norm == SphericalEngine::FULL ? -root[15] / 2 * uq2 :
                                            -root[3] / 2 * uq2;
      T qs = q / scale;
      vc = qs * (wc + A * (cl * vc + sl * vs) + B * vc2);
      if (gradp) {
        qs /= r;
        vrc = -qs * (wrc + A * (cl * vrc + sl * vrs) + B * vrc2);
        vtc = qs * (wtc + A * (cl * vtc + sl * vts) + B * vtc2);
        vlc = qs / u * (A * (cl * vlc + sl * vls) + B * vlc2);
      }
    }
  }
  if (gradp) {
    gradx = cl * (u * vrc + t * vtc) - sl * vlc;
    grady = sl * (u * vrc + t * vtc) + cl * vlc;
    gradz = t * vrc - u * vtc;
  }
  return vc;
}

static T detCoeff(int idx, int seed) {
  unsigned long long v =
    (static_cast<unsigned long long>(idx + 1) * 6364136223846793005ULL +
     static_cast<unsigned long long>(seed) * 1442695040888963407ULL);
  long long s = static_cast<long long>((v >> 17) & 0xfffffULL) - 524288LL;
  return T(s) / T(524288.0 * 1024.0);
}

static int testAnalytical() {
  int err = 0;
  T eps = numeric_limits<T>::epsilon();
  T a = T(2.5);
  T x = T(1.3), y = T(-2.1), z = T(1.7);
  T r2 = x * x + y * y + z * z, r = sqrt(r2), r3 = r2 * r, r5 = r3 * r2;
  // Low-degree SCHMIDT harmonics:
  //   V_00 = (a/r)
  //   V_10 = (a/r)^2 * (z/r) = a^2 * z / r^3
  //   V_11c = (a/r)^2 * (x/r) = a^2 * x / r^3
  //   V_11s = (a/r)^2 * (y/r) = a^2 * y / r^3
  //   V_20 = (a/r)^3 * (3*z^2 - r^2) / (2*r^2)
  //   V_21c = (a/r)^3 * sqrt(3) * x * z / r^2
  //   V_22s = (a/r)^3 * sqrt(3) * x * y / r^2
  int N = 4;
  vector<T> C(SphericalEngine::coeff::Csize(N, N), 0);
  vector<T> S(SphericalEngine::coeff::Ssize(N, N), 0);
  SphericalEngine::coeff idx(C, S, N);
  T c00 = T(1.2), c10 = T(-0.5), c11 = T(0.8), s11 = T(-0.3),
    c20 = T(0.4), c21 = T(-0.7), s22 = T(0.6);
  C[idx.index(0, 0)] = c00;
  C[idx.index(1, 0)] = c10;
  C[idx.index(1, 1)] = c11;
  S[idx.index(1, 1) - (N + 1)] = s11;
  C[idx.index(2, 0)] = c20;
  C[idx.index(2, 1)] = c21;
  S[idx.index(2, 2) - (N + 1)] = s22;

  SphericalHarmonic sh(C, S, N, a, SphericalHarmonic::SCHMIDT);
  T gx = 0, gy = 0, gz = 0;
  T v = sh(x, y, z, gx, gy, gz);
  T v_only = sh(x, y, z);

  T a2 = a * a, a3 = a2 * a;
  T expected_v =
    c00 * (a / r) +
    c10 * (a2 * z / r3) +
    c11 * (a2 * x / r3) +
    s11 * (a2 * y / r3) +
    c20 * (a3 * (3 * z * z - r2) / (2 * r5)) +
    c21 * (a3 * sqrt(T(3)) * x * z / r5) +
    s22 * (a3 * sqrt(T(3)) * x * y / r5);

  T r7 = r5 * r2;
  T s3 = sqrt(T(3));
  T expected_gx =
    c00 * (-a * x / r3) +
    c10 * (-3 * a2 * x * z / r5) +
    c11 * (a2 * (r2 - 3 * x * x) / r5) +
    s11 * (-3 * a2 * x * y / r5) +
    c20 * (a3 * x * (3 * r2 - 15 * z * z) / (2 * r7)) +
    c21 * (a3 * s3 * z * (r2 - 5 * x * x) / r7) +
    s22 * (a3 * s3 * y * (r2 - 5 * x * x) / r7);
  T expected_gy =
    c00 * (-a * y / r3) +
    c10 * (-3 * a2 * y * z / r5) +
    c11 * (-3 * a2 * x * y / r5) +
    s11 * (a2 * (r2 - 3 * y * y) / r5) +
    c20 * (a3 * y * (3 * r2 - 15 * z * z) / (2 * r7)) +
    c21 * (-5 * a3 * s3 * x * y * z / r7) +
    s22 * (a3 * s3 * x * (r2 - 5 * y * y) / r7);
  T expected_gz =
    c00 * (-a * z / r3) +
    c10 * (a2 * (r2 - 3 * z * z) / r5) +
    c11 * (-3 * a2 * x * z / r5) +
    s11 * (-3 * a2 * y * z / r5) +
    c20 * (a3 * z * (9 * r2 - 15 * z * z) / (2 * r7)) +
    c21 * (a3 * s3 * x * (r2 - 5 * z * z) / r7) +
    s22 * (-5 * a3 * s3 * x * y * z / r7);

  T tol = 64 * eps;
  err += checkClose("analytical V", v, expected_v, tol * (1 + fabs(expected_v)));
  err += checkClose("analytical V_only", v_only, expected_v,
                    tol * (1 + fabs(expected_v)));
  err += checkClose("analytical gx", gx, expected_gx,
                    tol * (1 + fabs(expected_gx)));
  err += checkClose("analytical gy", gy, expected_gy,
                    tol * (1 + fabs(expected_gy)));
  err += checkClose("analytical gz", gz, expected_gz,
                    tol * (1 + fabs(expected_gz)));

  // Also check FULL normalization scaling: Pbar_{nm} = sqrt(2n+1) * Psch_{nm}
  vector<T> Cf = C, Sf = S;
  for (int m = 0; m <= N; ++m) {
    for (int n = m; n <= N; ++n) {
      T factor = sqrt(T(2 * n + 1));
      int k = idx.index(n, m);
      Cf[k] /= factor;
      if (m > 0)
        Sf[k - (N + 1)] /= factor;
    }
  }
  SphericalHarmonic shf(Cf, Sf, N, a, SphericalHarmonic::FULL);
  T gxf = 0, gyf = 0, gzf = 0;
  T vf = shf(x, y, z, gxf, gyf, gzf);
  err += checkClose("analytical FULL V", vf, expected_v,
                    tol * (1 + fabs(expected_v)));
  err += checkClose("analytical FULL gx", gxf, expected_gx,
                    tol * (1 + fabs(expected_gx)));
  err += checkClose("analytical FULL gy", gyf, expected_gy,
                    tol * (1 + fabs(expected_gy)));
  err += checkClose("analytical FULL gz", gzf, expected_gz,
                    tol * (1 + fabs(expected_gz)));
  return err;
}

static int testParitySuite() {
  int err = 0;
  T eps = numeric_limits<T>::epsilon();
  T a = T(6378137.0);

  struct Case { int N, nmx, mmx; };
  const Case cases[] = {
    {-1, -1, -1},
    {0, 0, 0},
    {1, 1, 0},
    {1, 1, 1},
    {2, 2, 2},
    {3, 3, 3},
    {4, 4, 4},
    {5, 5, 5},
    {6, 6, 4},
    {7, 7, 7},
    {8, 8, 8},
    {9, 9, 9},
    {12, 12, 12},
    {13, 13, 13},
    {20, 15, 11},
    {20, 15, 3},
    {20, 15, 0},
    {33, 33, 31},
    {65, 65, 65},
  };
  struct Point { T x, y, z; };
  const Point pts[] = {
    {T(3.1e6), T(4.2e6), T(4.5e6)},
    {T(-2.5e6), T(-3.7e6), T(-5.1e6)},
    {T(0.0), T(0.0), T(6356752.0)},     // North pole
    {T(0.0), T(0.0), T(-6356752.0)},    // South pole
    {T(6378137.0), T(0.0), T(0.0)},     // Equator
    {T(1e-6), T(-2e-6), T(6356752.0)},  // Near pole
  };
  const unsigned norms[] = { SphericalHarmonic::FULL,
                             SphericalHarmonic::SCHMIDT };

  for (const auto& cs : cases) {
    vector<T> C, S, C1, S1, C2, S2;
    if (cs.N >= 0) {
      C.resize(SphericalEngine::coeff::Csize(cs.N, cs.N));
      S.resize(SphericalEngine::coeff::Ssize(cs.N, cs.N));
      for (size_t i = 0; i < C.size(); ++i) C[i] = detCoeff(int(i), 1);
      for (size_t i = 0; i < S.size(); ++i) S[i] = detCoeff(int(i), 2);
      if (!C.empty()) C[0] = -T(0);
      if (!S.empty()) S[0] = -T(0);
    }
    int n1 = cs.nmx >= 2 ? cs.nmx / 2 : cs.nmx;
    int m1 = min(n1, cs.mmx >= 4 ? cs.mmx / 3 : cs.mmx);
    if (n1 >= 0) {
      C1.resize(SphericalEngine::coeff::Csize(n1, n1));
      S1.resize(SphericalEngine::coeff::Ssize(n1, n1));
      for (size_t i = 0; i < C1.size(); ++i) C1[i] = detCoeff(int(i), 3);
      for (size_t i = 0; i < S1.size(); ++i) S1[i] = detCoeff(int(i), 4);
    }
    int n2 = cs.nmx >= 3 ? cs.nmx / 3 : cs.nmx;
    int m2 = min(n2, cs.mmx >= 3 ? 0 : cs.mmx);
    if (n2 >= 0) {
      C2.resize(SphericalEngine::coeff::Csize(n2, n2));
      S2.resize(SphericalEngine::coeff::Ssize(n2, n2));
      for (size_t i = 0; i < C2.size(); ++i) C2[i] = detCoeff(int(i), 5);
      for (size_t i = 0; i < S2.size(); ++i) S2[i] = detCoeff(int(i), 6);
    }

    SphericalEngine::coeff c0(C, S, cs.N, cs.nmx, cs.mmx);
    SphericalEngine::coeff c1(C1, S1, n1, n1, m1);
    SphericalEngine::coeff c2(C2, S2, n2, n2, m2);
    T tau1 = T(0.37), tau2 = T(-0.81);

    for (unsigned norm : norms) {
      SphericalHarmonic sh(C, S, cs.N, cs.nmx, cs.mmx, a, norm);
      SphericalHarmonic1 sh1(C, S, cs.N, cs.nmx, cs.mmx,
                             C1, S1, n1, n1, m1, a, norm);
      SphericalHarmonic2 sh2(C, S, cs.N, cs.nmx, cs.mmx,
                             C1, S1, n1, n1, m1,
                             C2, S2, n2, n2, m2, a, norm);

      for (const auto& pt : pts) {
        T tol = 32 * eps * (cs.nmx + 2);
        T gx = 0, gy = 0, gz = 0, rgx = 0, rgy = 0, rgz = 0;

        // L = 1
        T v = sh(pt.x, pt.y, pt.z);
        T rv = refEval(false, norm, {c0}, {1},
                       pt.x, pt.y, pt.z, a, rgx, rgy, rgz);
        err += checkClose("SH val", v, rv, tol * (1 + fabs(rv)));

        v = sh(pt.x, pt.y, pt.z, gx, gy, gz);
        rv = refEval(true, norm, {c0}, {1},
                     pt.x, pt.y, pt.z, a, rgx, rgy, rgz);
        err += checkClose("SH grad V", v, rv, tol * (1 + fabs(rv)));
        err += checkClose("SH grad x", gx, rgx, tol * (1 + fabs(rgx)));
        err += checkClose("SH grad y", gy, rgy, tol * (1 + fabs(rgy)));
        err += checkClose("SH grad z", gz, rgz, tol * (1 + fabs(rgz)));

        // Circle vs Value (L = 1)
        T p = hypot(pt.x, pt.y);
        T cl = p != 0 ? pt.x / p : 1, sl = p != 0 ? pt.y / p : 0;
        CircularEngine ce = sh.Circle(p, pt.z, true);
        T cgx = 0, cgy = 0, cgz = 0;
        T cv = ce(sl, cl, cgx, cgy, cgz);
        err += checkClose("Circle V", cv, rv, tol * (1 + fabs(rv)));
        err += checkClose("Circle gx", cgx, rgx, tol * (1 + fabs(rgx)));
        err += checkClose("Circle gy", cgy, rgy, tol * (1 + fabs(rgy)));
        err += checkClose("Circle gz", cgz, rgz, tol * (1 + fabs(rgz)));

        // L = 2
        v = sh1(tau1, pt.x, pt.y, pt.z, gx, gy, gz);
        rv = refEval(true, norm, {c0, c1}, {1, tau1},
                     pt.x, pt.y, pt.z, a, rgx, rgy, rgz);
        err += checkClose("SH1 grad V", v, rv, tol * (1 + fabs(rv)));
        err += checkClose("SH1 grad x", gx, rgx, tol * (1 + fabs(rgx)));
        err += checkClose("SH1 grad y", gy, rgy, tol * (1 + fabs(rgy)));
        err += checkClose("SH1 grad z", gz, rgz, tol * (1 + fabs(rgz)));

        // L = 3 (includes m2 = 0 zonal-only tail like GravityModel)
        v = sh2(tau1, tau2, pt.x, pt.y, pt.z, gx, gy, gz);
        rv = refEval(true, norm, {c0, c1, c2}, {1, tau1, tau2},
                     pt.x, pt.y, pt.z, a, rgx, rgy, rgz);
        err += checkClose("SH2 grad V", v, rv, tol * (1 + fabs(rv)));
        err += checkClose("SH2 grad x", gx, rgx, tol * (1 + fabs(rgx)));
        err += checkClose("SH2 grad y", gy, rgy, tol * (1 + fabs(rgy)));
        err += checkClose("SH2 grad z", gz, rgz, tol * (1 + fabs(rgz)));

        CircularEngine ce2 = sh2.Circle(tau1, tau2, p, pt.z, true);
        cv = ce2(sl, cl, cgx, cgy, cgz);
        err += checkClose("Circle2 V", cv, rv, tol * (1 + fabs(rv)));
        err += checkClose("Circle2 gx", cgx, rgx, tol * (1 + fabs(rgx)));
        err += checkClose("Circle2 gy", cgy, rgy, tol * (1 + fabs(rgy)));
        err += checkClose("Circle2 gz", cgz, rgz, tol * (1 + fabs(rgz)));

        if (cs.N == -1) {
          err += checkExactZero("empty SH V", v, rv);
          err += checkExactZero("empty SH gx", gx, rgx);
          err += checkExactZero("empty SH gy", gy, rgy);
          err += checkExactZero("empty SH gz", gz, rgz);
        }
      }
    }
  }
  return err;
}

int main() {
  Utility::set_digits();
  int n = 0;
  n += testAnalytical();
  n += testParitySuite();
  if (n) {
    cout << n << " failure" << (n > 1 ? "s" : "") << "\n";
    return 1;
  }
  return 0;
}
