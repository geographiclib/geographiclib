/**
 * \file SphericalEngine.cpp
 * \brief Implementation for GeographicLib::SphericalEngine class
 *
 * Copyright (c) Charles Karney (2011-2022) <karney@alum.mit.edu> and licensed
 * under the MIT/X11 License.  For more information, see
 * https://geographiclib.sourceforge.io/
 *
 * The general sum is\verbatim
 V(r, theta, lambda) = sum(n = 0..N) sum(m = 0..n)
   q^(n+1) * (C[n,m] * cos(m*lambda) + S[n,m] * sin(m*lambda)) * P[n,m](t)
\endverbatim
 * where <tt>t = cos(theta)</tt>, <tt>q = a/r</tt>.  In addition write <tt>u =
 * sin(theta)</tt>.
 *
 * <tt>P[n,m]</tt> is a normalized associated Legendre function of degree
 * <tt>n</tt> and order <tt>m</tt>.  Here the formulas are given for full
 * normalized functions (usually denoted <tt>Pbar</tt>).
 *
 * Rewrite outer sum\verbatim
 V(r, theta, lambda) = sum(m = 0..N) * P[m,m](t) * q^(m+1) *
    [Sc[m] * cos(m*lambda) + Ss[m] * sin(m*lambda)]
\endverbatim
 * where the inner sums are\verbatim
   Sc[m] = sum(n = m..N) q^(n-m) * C[n,m] * P[n,m](t)/P[m,m](t)
   Ss[m] = sum(n = m..N) q^(n-m) * S[n,m] * P[n,m](t)/P[m,m](t)
\endverbatim
 * Evaluate sums via Clenshaw method.  The overall framework is similar to
 * Deakin with the following changes:
 * - Clenshaw summation is used to roll the computation of
 *   <tt>cos(m*lambda)</tt> and <tt>sin(m*lambda)</tt> into the evaluation of
 *   the outer sum (rather than independently computing an array of these
 *   trigonometric terms).
 * - Scale the coefficients to guard against overflow when <tt>N</tt> is large.
 * .
 * For the general framework of Clenshaw, see
 * http://mathworld.wolfram.com/ClenshawRecurrenceFormula.html
 *
 * Let\verbatim
    S = sum(k = 0..N) c[k] * F[k](x)
    F[n+1](x) = alpha[n](x) * F[n](x) + beta[n](x) * F[n-1](x)
\endverbatim
 * Evaluate <tt>S</tt> with\verbatim
    y[N+2] = y[N+1] = 0
    y[k] = alpha[k] * y[k+1] + beta[k+1] * y[k+2] + c[k]
    S = c[0] * F[0] + y[1] * F[1] + beta[1] * F[0] * y[2]
\endverbatim
 * \e IF <tt>F[0](x) = 1</tt> and <tt>beta(0,x) = 0</tt>, then <tt>F[1](x) =
 * alpha(0,x)</tt> and we can continue the recursion for <tt>y[k]</tt> until
 * <tt>y[0]</tt>, giving\verbatim
    S = y[0]
\endverbatim
 *
 * Evaluating the inner sum\verbatim
 l = n-m; n = l+m
 Sc[m] = sum(l = 0..N-m) C[l+m,m] * q^l * P[l+m,m](t)/P[m,m](t)
 F[l] = q^l * P[l+m,m](t)/P[m,m](t)
\endverbatim
 * Holmes + Featherstone, Eq. (11), give\verbatim
   P[n,m] = sqrt((2*n-1)*(2*n+1)/((n-m)*(n+m))) * t * P[n-1,m] -
            sqrt((2*n+1)*(n+m-1)*(n-m-1)/((n-m)*(n+m)*(2*n-3))) * P[n-2,m]
\endverbatim
 * thus\verbatim
   alpha[l] = t * q * sqrt(((2*n+1)*(2*n+3))/
                           ((n-m+1)*(n+m+1)))
   beta[l+1] = - q^2 * sqrt(((n-m+1)*(n+m+1)*(2*n+5))/
                            ((n-m+2)*(n+m+2)*(2*n+1)))
\endverbatim
 * In this case, <tt>F[0] = 1</tt> and <tt>beta[0] = 0</tt>, so the <tt>Sc[m]
 * = y[0]</tt>.
 *
 * Evaluating the outer sum\verbatim
 V = sum(m = 0..N) Sc[m] * q^(m+1) * cos(m*lambda) * P[m,m](t)
   + sum(m = 0..N) Ss[m] * q^(m+1) * cos(m*lambda) * P[m,m](t)
 F[m] = q^(m+1) * cos(m*lambda) * P[m,m](t) [or sin(m*lambda)]
\endverbatim
 * Holmes + Featherstone, Eq. (13), give\verbatim
   P[m,m] = u * sqrt((2*m+1)/((m>1?2:1)*m)) * P[m-1,m-1]
\endverbatim
 * also, we have\verbatim
   cos((m+1)*lambda) = 2*cos(lambda)*cos(m*lambda) - cos((m-1)*lambda)
\endverbatim
 * thus\verbatim
   alpha[m] = 2*cos(lambda) * sqrt((2*m+3)/(2*(m+1))) * u * q
            =   cos(lambda) * sqrt( 2*(2*m+3)/(m+1) ) * u * q
   beta[m+1] = -sqrt((2*m+3)*(2*m+5)/(4*(m+1)*(m+2))) * u^2 * q^2
               * (m == 0 ? sqrt(2) : 1)
\endverbatim
 * Thus\verbatim
 F[0] = q                                [or 0]
 F[1] = cos(lambda) * sqrt(3) * u * q^2  [or sin(lambda)]
 beta[1] = - sqrt(15/4) * u^2 * q^2
\endverbatim
 *
 * Here is how the various components of the gradient are computed
 *
 * Differentiate wrt <tt>r</tt>\verbatim
   d q^(n+1) / dr = (-1/r) * (n+1) * q^(n+1)
\endverbatim
 * so multiply <tt>C[n,m]</tt> by <tt>n+1</tt> in inner sum and multiply the
 * sum by <tt>-1/r</tt>.
 *
 * Differentiate wrt <tt>lambda</tt>\verbatim
   d cos(m*lambda) = -m * sin(m*lambda)
   d sin(m*lambda) =  m * cos(m*lambda)
\endverbatim
 * so multiply terms by <tt>m</tt> in outer sum and swap sine and cosine
 * variables.
 *
 * Differentiate wrt <tt>theta</tt>\verbatim
  dV/dtheta = V' = -u * dV/dt = -u * V'
\endverbatim
 * here <tt>'</tt> denotes differentiation wrt <tt>theta</tt>.\verbatim
   d/dtheta (Sc[m] * P[m,m](t)) = Sc'[m] * P[m,m](t) + Sc[m] * P'[m,m](t)
\endverbatim
 * Now <tt>P[m,m](t) = const * u^m</tt>, so <tt>P'[m,m](t) = m * t/u *
 * P[m,m](t)</tt>, thus\verbatim
   d/dtheta (Sc[m] * P[m,m](t)) = (Sc'[m] + m * t/u * Sc[m]) * P[m,m](t)
\endverbatim
 * Clenshaw recursion for <tt>Sc[m]</tt> reads\verbatim
    y[k] = alpha[k] * y[k+1] + beta[k+1] * y[k+2] + c[k]
\endverbatim
 * Substituting <tt>alpha[k] = const * t</tt>, <tt>alpha'[k] = -u/t *
 * alpha[k]</tt>, <tt>beta'[k] = c'[k] = 0</tt> gives\verbatim
    y'[k] = alpha[k] * y'[k+1] + beta[k+1] * y'[k+2] - u/t * alpha[k] * y[k+1]
\endverbatim
 *
 * Finally, given the derivatives of <tt>V</tt>, we can compute the components
 * of the gradient in spherical coordinates and transform the result into
 * cartesian coordinates.
 **********************************************************************/

#include <GeographicLib/SphericalEngine.hpp>
#include <GeographicLib/CircularEngine.hpp>
#include <GeographicLib/Utility.hpp>

#if defined(_MSC_VER)
// Squelch warnings about potentially uninitialized local variables
#  pragma warning (disable: 4701)
#endif

namespace GeographicLib {

  using namespace std;

  vector<Math::real>& SphericalEngine::sqrttable() {
    static vector<real> sqrttable(0);
    return sqrttable;
  }

  // Helpers for the inner sums Sc[m] and Ss[m] (see the notes at the top of
  // this file).  For a fixed order m, the inner sum is a Clenshaw recurrence
  // that runs down the column n = N .. m.  Each step depends on the previous
  // two steps and contains two divisions, so a single column is one long
  // serial chain.  Different orders are independent of each other, though, so
  // InnerSumBatch runs W adjacent columns side by side.  This gives the
  // compiler W independent chains to interleave or vectorize.
  //
  // Notation shared by these helpers:
  //   r[j] = sqrt(j), from sqrttable.  The square roots in alpha[l] and
  //     beta[l+1] are entries such as r[2*n+1].
  //   A = alpha[l], B = beta[l+1], Ax = A/t, mq2 = -q^2, s = scale().
  //   (wc, wc2) = (y[l], y[l+1]) for Sc[m], and (ws, ws2) is the same pair
  //     for Ss[m].  wr* and wt* are the r and theta derivatives of these.
  //   k[l] is the one-dimensional index into c[l] for (n, m).  Coefficients
  //     are stored column by column, so for fixed m, k[l] decreases by one
  //     per step as n decreases.
  //
  // The results must match the original single-order loop bit for bit.  Do
  // not reorder or regroup the floating-point operations, and keep the
  // additions into R in the same order.
  namespace {

    // One Clenshaw step at degree n for order m.  This is the body of the
    // original "for (int n = N; n >= m; --n)" loop.  Let l = n - m.  On
    // entry the w* variables hold y[l+1] and y[l+2].  On exit they hold y[l]
    // and y[l+1].
    template<bool gradp, SphericalEngine::normalization norm, int L>
    inline void InnerStepScalar(const SphericalEngine::coeff c[],
                                const Math::real f[],
                                const Math::real* r,
                                int n, int m, int k[],
                                Math::real q, Math::real mq2,
                                Math::real t, Math::real u, Math::real s,
                                Math::real& wc, Math::real& wc2,
                                Math::real& ws, Math::real& ws2,
                                Math::real& wrc, Math::real& wrc2,
                                Math::real& wrs, Math::real& wrs2,
                                Math::real& wtc, Math::real& wtc2,
                                Math::real& wts, Math::real& wts2) {
      using real = Math::real;
      real w, A, Ax, B, R;
      if constexpr (norm == SphericalEngine::FULL) {
        w = r[2 * n + 1] / (r[n - m + 1] * r[n + m + 1]);
        Ax = q * w * r[2 * n + 3];
        A = t * Ax;
        B = mq2 * r[2 * n + 5] / (w * r[n - m + 2] * r[n + m + 2]);
      } else {
        w = r[n - m + 1] * r[n + m + 1];
        Ax = q * real(2 * n + 1) / w;
        A = t * Ax;
        B = mq2 * w / (r[n - m + 2] * r[n + m + 2]);
      }
      R = c[0].Cv(--k[0]);
      for (int l = 1; l < L; ++l)
        R += c[l].Cv(--k[l], n, m, f[l]);
      R *= s;
      w = A * wc + B * wc2 + R; wc2 = wc; wc = w;
      if constexpr (gradp) {
        w = A * wrc + B * wrc2 + real(n + 1) * R; wrc2 = wrc; wrc = w;
        w = A * wtc + B * wtc2 - u * Ax * wc2; wtc2 = wtc; wtc = w;
      }
      if (m) {
        R = c[0].Sv(k[0]);
        for (int l = 1; l < L; ++l)
          R += c[l].Sv(k[l], n, m, f[l]);
        R *= s;
        w = A * ws + B * ws2 + R; ws2 = ws; ws = w;
        if constexpr (gradp) {
          w = A * wrs + B * wrs2 + real(n + 1) * R; wrs2 = wrs; wrs = w;
          w = A * wts + B * wts2 - u * Ax * ws2; wts2 = wts; wts = w;
        }
      }
    }

    // The whole inner sum for one order m: start from y[N-m+1] = y[N-m+2] = 0
    // and step n = N .. m.  The outputs are Sc[m], Ss[m] and their
    // derivatives, exactly as the original loop left them in wc, ws, etc.
    template<bool gradp, SphericalEngine::normalization norm, int L>
    void InnerSumScalar(const SphericalEngine::coeff c[],
                        const Math::real f[],
                        const Math::real* r,
                        int N, int m,
                        Math::real q, Math::real mq2,
                        Math::real t, Math::real u, Math::real s,
                        Math::real& wc_out, Math::real& ws_out,
                        Math::real& wrc_out, Math::real& wrs_out,
                        Math::real& wtc_out, Math::real& wts_out) {
      using real = Math::real;
      real
        wc  = 0, wc2  = 0, ws  = 0, ws2  = 0,
        wrc = 0, wrc2 = 0, wrs = 0, wrs2 = 0,
        wtc = 0, wtc2 = 0, wts = 0, wts2 = 0;
      int k[L];
      for (int l = 0; l < L; ++l)
        k[l] = c[l].index(N, m) + 1;
      for (int n = N; n >= m; --n)
        InnerStepScalar<gradp, norm, L>(c, f, r, n, m, k,
                                        q, mq2, t, u, s,
                                        wc, wc2, ws, ws2,
                                        wrc, wrc2, wrs, wrs2,
                                        wtc, wtc2, wts, wts2);
      wc_out = wc; ws_out = ws;
      if constexpr (gradp) {
        wrc_out = wrc; wrs_out = wrs;
        wtc_out = wtc; wts_out = wts;
      }
    }

    // The inner sums for the W orders m, m - 1, ..., m - W + 1.  The caller
    // passes m >= W, so every order is at least 1 and has a sine part.
    //
    // Lane i (0 <= i < W) holds order mi = m - i.  The column for order mi
    // runs n = N .. mi, so all lanes share n = N .. m, and lane i then needs
    // i more steps, n = m - 1 .. mi.  The work is done in two phases:
    //
    //   1. Shared phase: n = N .. m with all W lanes in lockstep.
    //   2. Triangular tail: for lane i = 1 .. W - 1, run InnerStepScalar for
    //      n = m - 1 .. mi, continuing from the lane's state after phase 1.
    //      Lane 0 has no tail.  The tail has W*(W-1)/2 steps in all.
    //
    // Each lane does the same floating-point operations, in the same order,
    // as InnerSumScalar would for its order, so the results agree bit for
    // bit.  The outputs are indexed by lane: wc_out[i] = Sc[m - i], etc.
    template<bool gradp, SphericalEngine::normalization norm, int L, int W>
    void InnerSumBatch(const SphericalEngine::coeff c[],
                       const Math::real f[],
                       const Math::real* r,
                       int N, int m,
                       Math::real q, Math::real mq2,
                       Math::real t, Math::real u, Math::real s,
                       Math::real wc_out[W], Math::real ws_out[W],
                       Math::real wrc_out[W], Math::real wrs_out[W],
                       Math::real wtc_out[W], Math::real wts_out[W]) {
      using real = Math::real;
      real wc[W], wc2[W], ws[W], ws2[W];
      real wrc[W], wrc2[W], wrs[W], wrs2[W];
      real wtc[W], wtc2[W], wts[W], wts2[W];
      int k[W][L];              // k[i][l]: index into c[l] for lane i
      // The divisor of B at step n is r[n - mi + 2] * r[n + mi + 2], and
      // these are the same square roots that step n + 1 used as
      // r[(n+1) - mi + 1] and r[(n+1) + mi + 1].  So each step passes its
      // values on to the next one instead of reloading them.
      // Invariant at the top of the step for degree n, for each lane i:
      //   prev_nm[i] = r[n - mi + 2],  prev_np[i] = r[n + mi + 2],
      //   prev_d[i]  = prev_nm[i] * prev_np[i]   (SCHMIDT only).
      // For SCHMIDT, prev_d[i] is the value of w from step n + 1, which the
      // original code recomputed as the divisor of B.
      real prev_nm[W], prev_np[W], prev_d[W];
      for (int i = 0; i < W; ++i) {
        wc[i] = wc2[i] = ws[i] = ws2[i] = 0;
        if constexpr (gradp) {
          wrc[i] = wrc2[i] = wrs[i] = wrs2[i] = 0;
          wtc[i] = wtc2[i] = wts[i] = wts2[i] = 0;
        }
        for (int l = 0; l < L; ++l)
          k[i][l] = c[l].index(N, m - i) + 1;
        prev_nm[i] = r[N - m + 2 + i];
        prev_np[i] = r[N + m + 2 - i];
        if constexpr (norm != SphericalEngine::FULL)
          prev_d[i] = prev_nm[i] * prev_np[i];
      }

      // Here "tail" means the extra coefficient sets c[1] .. c[L-1], not the
      // triangular tail.  Those sets often have a smaller mmx() than c[0].
      // For example, GravityModel's disturbing potential adds a zonal set
      // with mmx() = 0.
      // If every lane's order exceeds c[l].mmx() for all l >= 1, then every
      // c[l].Cv(k, n, mi, f) call in the shared phase would return 0.  In
      // that case the shared phase skips those calls (TAIL = false) and
      // instead moves k[i][l] past the column afterwards.
      bool tail_active = false;
      if constexpr (L > 1) {
        for (int l = 1; l < L; ++l)
          if (m - (W - 1) <= c[l].mmx())
            tail_active = true;
      }

      auto run_shared = [&](auto has_tail) {
        constexpr bool TAIL = decltype(has_tail)::value;
        for (int n = N; n >= m; --n) {
          real cur_nm[W], cur_np[W], Rc[W], Rs[W];
          // With mi = m - i:
          //   cur_nm[i] = r_nm1[i]  = r[n - mi + 1],
          //   cur_np[i] = r_np1[-i] = r[n + mi + 1].
          // The lanes read consecutive entries of r, in opposite directions.
          const real* r_nm1 = r + (n - m + 1);
          const real* r_np1 = r + (n + m + 1);
          // R for each lane.  This is the same as InnerStepScalar, except
          // that mi >= 1 always, so the sine part is never skipped.
          for (int i = 0; i < W; ++i) {
            cur_nm[i] = r_nm1[i];
            cur_np[i] = r_np1[-i];
            int ki0 = --k[i][0];
            real rc = c[0].Cv(ki0);
            real rs = c[0].Sv(ki0);
            if constexpr (TAIL) {
              int mi = m - i;
              for (int l = 1; l < L; ++l) {
                int kil = --k[i][l];
                rc += c[l].Cv(kil, n, mi, f[l]);
                rs += c[l].Sv(kil, n, mi, f[l]);
              }
            } else if constexpr (L > 1) {
              // The skipped calls would each have added 0, and -0 + 0 is +0.
              // Add one 0 to keep the sign of a zero sum the same.  Adding
              // more zeros would change nothing further.
              rc += real(0);
              rs += real(0);
            }
            Rc[i] = rc * s;
            Rs[i] = rs * s;
          }
          // A = alpha[l], B = beta[l+1] and uAx = u * A/t for each lane.  The
          // grouping matches InnerStepScalar exactly:
          //   FULL:    w = r[2n+1] / (r[n-mi+1] * r[n+mi+1])
          //            B = (-q^2 * r[2n+5]) / ((w * r[n-mi+2]) * r[n+mi+2])
          //   SCHMIDT: w = r[n-mi+1] * r[n+mi+1]
          //            B = (-q^2 * w) / (r[n-mi+2] * r[n+mi+2])
          // The FULL case is split into short loops so that the two
          // divisions of all W lanes can be issued together.
          real A[W], B[W], uAx[W];
          if constexpr (norm == SphericalEngine::FULL) {
            real r2n1 = r[2 * n + 1];
            real r2n3 = r[2 * n + 3];
            real mq2_r2n5 = mq2 * r[2 * n + 5];
            real d1[W], wv[W], d2[W];
            for (int i = 0; i < W; ++i)
              d1[i] = cur_nm[i] * cur_np[i];
            for (int i = 0; i < W; ++i)
              wv[i] = r2n1 / d1[i];
            for (int i = 0; i < W; ++i) {
              real ax = q * wv[i] * r2n3;
              A[i] = t * ax;
              if constexpr (gradp) uAx[i] = u * ax;
              d2[i] = wv[i] * prev_nm[i] * prev_np[i];
            }
            for (int i = 0; i < W; ++i)
              B[i] = mq2_r2n5 / d2[i];
            for (int i = 0; i < W; ++i) {
              prev_nm[i] = cur_nm[i];
              prev_np[i] = cur_np[i];
            }
          } else {
            real q_2n1 = q * real(2 * n + 1);
            for (int i = 0; i < W; ++i) {
              real w = cur_nm[i] * cur_np[i];
              real ax = q_2n1 / w;
              A[i] = t * ax;
              if constexpr (gradp) uAx[i] = u * ax;
              B[i] = mq2 * w / prev_d[i];
              prev_d[i] = w;
            }
          }
          // The Clenshaw update.  The theta derivative uses wc2[i] after
          // wc2[i] has been set to the old wc[i], i.e., y[l+1].  This is the
          // same order as in InnerStepScalar.
          real np1 = 0;
          if constexpr (gradp) np1 = real(n + 1);
          for (int i = 0; i < W; ++i) {
            real nw = A[i] * wc[i] + B[i] * wc2[i] + Rc[i];
            wc2[i] = wc[i]; wc[i] = nw;
            nw = A[i] * ws[i] + B[i] * ws2[i] + Rs[i];
            ws2[i] = ws[i]; ws[i] = nw;
            if constexpr (gradp) {
              nw = A[i] * wrc[i] + B[i] * wrc2[i] + np1 * Rc[i];
              wrc2[i] = wrc[i]; wrc[i] = nw;
              nw = A[i] * wtc[i] + B[i] * wtc2[i] - uAx[i] * wc2[i];
              wtc2[i] = wtc[i]; wtc[i] = nw;
              nw = A[i] * wrs[i] + B[i] * wrs2[i] + np1 * Rs[i];
              wrs2[i] = wrs[i]; wrs[i] = nw;
              nw = A[i] * wts[i] + B[i] * wts2[i] - uAx[i] * ws2[i];
              wts2[i] = wts[i]; wts[i] = nw;
            }
          }
        }
      };

      if (tail_active)
        run_shared(std::true_type{});
      else {
        run_shared(std::false_type{});
        // The shared phase did not decrement k[i][l] for l >= 1.  Move each
        // index down by the N - m + 1 steps it skipped, so the triangular
        // tail starts at the right entry.
        if constexpr (L > 1) {
          int done = N - m + 1;
          for (int i = 0; i < W; ++i)
            for (int l = 1; l < L; ++l)
              k[i][l] -= done;
        }
      }

      // Triangular tail: lane i continues its own column for n = m - 1 .. mi
      // with the scalar step, using its own w* state and indices k[i].
      for (int i = 1; i < W; ++i) {
        int mi = m - i;
        for (int n = m - 1; n >= mi; --n)
          InnerStepScalar<gradp, norm, L>(c, f, r, n, mi, k[i],
                                          q, mq2, t, u, s,
                                          wc[i], wc2[i], ws[i], ws2[i],
                                          wrc[i], wrc2[i], wrs[i], wrs2[i],
                                          wtc[i], wtc2[i], wts[i], wts2[i]);
      }

      for (int i = 0; i < W; ++i) {
        wc_out[i] = wc[i]; ws_out[i] = ws[i];
        if constexpr (gradp) {
          wrc_out[i] = wrc[i]; wrs_out[i] = wrs[i];
          wtc_out[i] = wtc[i]; wts_out[i] = wts[i];
        }
      }
    }

  } // anonymous namespace

  template<bool gradp, SphericalEngine::normalization norm, int L>
  Math::real SphericalEngine::Value(const coeff c[], const real f[],
                                    real x, real y, real z, real a,
                                    real& gradx, real& grady, real& gradz)
    {
    static_assert(L > 0, "L must be positive");
    static_assert(norm == FULL || norm == SCHMIDT, "Unknown normalization");
    int N = c[0].nmx(), M = c[0].mmx();

    real
      p = hypot(x, y),
      cl = p != 0 ? x / p : 1,  // cos(lambda); at pole, pick lambda = 0
      sl = p != 0 ? y / p : 0,  // sin(lambda)
      r = hypot(z, p),
      t = r != 0 ? z / r : 0,   // cos(theta); at origin, pick theta = pi/2
      u = r != 0 ? fmax(p / r, eps()) : 1, // sin(theta); but avoid the pole
      q = a / r;
    real
      q2 = Math::sq(q),
      mq2 = -q2,
      uq = u * q,
      uq2 = Math::sq(uq),
      tu = t / u,
      s = scale();
    // Initialize outer sum
    real vc  = 0, vc2  = 0, vs  = 0, vs2  = 0;   // v [N + 1], v [N + 2]
    // vr, vt, vl and similar w variable accumulate the sums for the
    // derivatives wrt r, theta, and lambda, respectively.
    real vrc = 0, vrc2 = 0, vrs = 0, vrs2 = 0;   // vr[N + 1], vr[N + 2]
    real vtc = 0, vtc2 = 0, vts = 0, vts2 = 0;   // vt[N + 1], vt[N + 2]
    real vlc = 0, vlc2 = 0, vls = 0, vls2 = 0;   // vl[N + 1], vl[N + 2]
    const vector<real>& root( sqrttable() );
    const real* rdata = root.data();

    // One step of the outer Clenshaw sum over m, given the inner sums for
    // order m.  This is the code that followed the inner loop in the original
    // version.  The outer sum is itself a recurrence, so this must be called
    // once for each m = M .. 0, in that order.
    auto accum_outer = [&](int m, real wc, real ws,
                           real wrc, real wrs, real wtc, real wts) {
      // Now Sc[m] = wc, Ss[m] = ws
      // Sc'[m] = wtc, Ss'[m] = wts
      if (m) {
        real v, A, B;           // alpha[m], beta[m + 1]
        if constexpr (norm == FULL) {
          v = root[2] * root[2 * m + 3] / root[m + 1];
          A = cl * v * uq;
          B = - v * root[2 * m + 5] / (root[8] * root[m + 2]) * uq2;
        } else {
          v = root[2] * root[2 * m + 1] / root[m + 1];
          A = cl * v * uq;
          B = - v * root[2 * m + 3] / (root[8] * root[m + 2]) * uq2;
        }
        v = A * vc  + B * vc2  +  wc ; vc2  = vc ; vc  = v;
        v = A * vs  + B * vs2  +  ws ; vs2  = vs ; vs  = v;
        if constexpr (gradp) {
          // Include the terms Sc[m] * P'[m,m](t) and Ss[m] * P'[m,m](t)
          wtc += m * tu * wc; wts += m * tu * ws;
          v = A * vrc + B * vrc2 +  wrc; vrc2 = vrc; vrc = v;
          v = A * vrs + B * vrs2 +  wrs; vrs2 = vrs; vrs = v;
          v = A * vtc + B * vtc2 +  wtc; vtc2 = vtc; vtc = v;
          v = A * vts + B * vts2 +  wts; vts2 = vts; vts = v;
          v = A * vlc + B * vlc2 + m*ws; vlc2 = vlc; vlc = v;
          v = A * vls + B * vls2 - m*wc; vls2 = vls; vls = v;
        }
      } else {
        real A, B, qs;
        if constexpr (norm == FULL) {
          A = root[3] * uq;       // F[1]/(q*cl) or F[1]/(q*sl)
          B = - root[15]/2 * uq2; // beta[1]/q
        } else {
          A = uq;
          B = - root[3]/2 * uq2;
        }
        qs = q / s;
        vc = qs * (wc + A * (cl * vc + sl * vs ) + B * vc2);
        if constexpr (gradp) {
          qs /= r;
          // The components of the gradient in spherical coordinates are
          // r: dV/dr
          // theta: 1/r * dV/dtheta
          // lambda: 1/(r*u) * dV/dlambda
          vrc =   - qs * (wrc + A * (cl * vrc + sl * vrs) + B * vrc2);
          vtc =     qs * (wtc + A * (cl * vtc + sl * vts) + B * vtc2);
          vlc = qs / u * (      A * (cl * vlc + sl * vls) + B * vlc2);
        }
      }
    };

    auto run_scalar_order = [&](int m) {
      real wc = 0, ws = 0, wrc = 0, wrs = 0, wtc = 0, wts = 0;
      InnerSumScalar<gradp, norm, L>(c, f, rdata, N, m, q, mq2, t, u, s,
                                     wc, ws, wrc, wrs, wtc, wts);
      accum_outer(m, wc, ws, wrc, wrs, wtc, wts);
    };

    // Visit the orders m = M .. 0 in three phases:
    //   1. Orders with N - m < W - 1 are done one at a time.  Their columns
    //      are shorter than the triangular tail of a batch, so batching them
    //      gains little.  This is a cost choice.  InnerSumBatch would also
    //      give the right results for them.
    //   2. While m >= W, do the W orders m .. m - W + 1 in one InnerSumBatch.
    //      The condition m >= W keeps every batched order >= 1, so the m = 0
    //      special case in the outer sum is never batched.
    //   3. The remaining orders (fewer than W, down to 0) one at a time.
    // The batch results are passed to accum_outer in decreasing order, so the
    // outer sum sees the same sequence as in the original loop.
    static constexpr int W = 4;
    int m = M;
    for (; m >= 0 && N - m < W - 1; --m)
      run_scalar_order(m);
    for (; m >= W; m -= W) {
      real wc[W], ws[W], wrc[W], wrs[W], wtc[W], wts[W];
      InnerSumBatch<gradp, norm, L, W>(c, f, rdata, N, m, q, mq2, t, u, s,
                                       wc, ws, wrc, wrs, wtc, wts);
      for (int i = 0; i < W; ++i)
        accum_outer(m - i, wc[i], ws[i], wrc[i], wrs[i], wtc[i], wts[i]);
    }
    for (; m >= 0; --m)
      run_scalar_order(m);

    if (gradp) {
      // Rotate into cartesian (geocentric) coordinates
      gradx = cl * (u * vrc + t * vtc) - sl * vlc;
      grady = sl * (u * vrc + t * vtc) + cl * vlc;
      gradz =       t * vrc - u * vtc            ;
    }
    return vc;
  }

  template<bool gradp, SphericalEngine::normalization norm, int L>
  CircularEngine SphericalEngine::Circle(const coeff c[], const real f[],
                                         real p, real z, real a) {

    static_assert(L > 0, "L must be positive");
    static_assert(norm == FULL || norm == SCHMIDT, "Unknown normalization");
    int N = c[0].nmx(), M = c[0].mmx();

    real
      r = hypot(z, p),
      t = r != 0 ? z / r : 0,   // cos(theta); at origin, pick theta = pi/2
      u = r != 0 ? fmax(p / r, eps()) : 1, // sin(theta); but avoid the pole
      q = a / r;
    real
      q2 = Math::sq(q),
      mq2 = -q2,
      tu = t / u,
      s = scale();
    CircularEngine circ(M, gradp, norm, a, r, u, t);
    const vector<real>& root( sqrttable() );
    const real* rdata = root.data();

    auto set_circ = [&](int m, real wc, real ws,
                        real wrc, real wrs, real wtc, real wts) {
      if constexpr (!gradp)
        circ.SetCoeff(m, wc, ws);
      else {
        // Include the terms Sc[m] * P'[m,m](t) and  Ss[m] * P'[m,m](t)
        wtc += m * tu * wc; wts += m * tu * ws;
        circ.SetCoeff(m, wc, ws, wrc, wrs, wtc, wts);
      }
    };

    auto run_scalar_order = [&](int m) {
      real wc = 0, ws = 0, wrc = 0, wrs = 0, wtc = 0, wts = 0;
      InnerSumScalar<gradp, norm, L>(c, f, rdata, N, m, q, mq2, t, u, s,
                                     wc, ws, wrc, wrs, wtc, wts);
      set_circ(m, wc, ws, wrc, wrs, wtc, wts);
    };

    // The same three phases as in Value.  Here each order's results are only
    // stored in circ, so the order of the calls does not affect the results.
    static constexpr int W = 4;
    int m = M;
    for (; m >= 0 && N - m < W - 1; --m)
      run_scalar_order(m);
    for (; m >= W; m -= W) {
      real wc[W], ws[W], wrc[W], wrs[W], wtc[W], wts[W];
      InnerSumBatch<gradp, norm, L, W>(c, f, rdata, N, m, q, mq2, t, u, s,
                                       wc, ws, wrc, wrs, wtc, wts);
      for (int i = 0; i < W; ++i)
        set_circ(m - i, wc[i], ws[i], wrc[i], wrs[i], wtc[i], wts[i]);
    }
    for (; m >= 0; --m)
      run_scalar_order(m);

    return circ;
  }

  void SphericalEngine::RootTable(int N) {
    // Need square roots up to max(2 * N + 5, 15).
    vector<real>& root( sqrttable() );
    int L = max(2 * N + 5, 15) + 1, oldL = int(root.size());
    if (oldL >= L)
      return;
    root.resize(L);
    for (int l = oldL; l < L; ++l)
      root[l] = sqrt(real(l));
  }

  void SphericalEngine::coeff::readcoeffs(istream& stream, int& N, int& M,
                                          vector<real>& C,
                                          vector<real>& S,
                                          bool truncate) {
    if (truncate) {
      if (!((N >= M && M >= 0) || (N == -1 && M == -1)))
        // The last condition is that M = -1 implies N = -1.
        throw GeographicErr("Bad requested degree and order " +
                            Utility::str(N) + " " + Utility::str(M));
    }
    int nm[2];
    Utility::readarray<int, int, false>(stream, nm, 2);
    int N0 = nm[0], M0 = nm[1];
    if (!((N0 >= M0 && M0 >= 0) || (N0 == -1 && M0 == -1)))
      // The last condition is that M0 = -1 implies N0 = -1.
      throw GeographicErr("Bad degree and order " +
                          Utility::str(N0) + " " + Utility::str(M0));
    N = truncate ? min(N, N0) : N0;
    M = truncate ? min(M, M0) : M0;
    C.resize(SphericalEngine::coeff::Csize(N, M));
    S.resize(SphericalEngine::coeff::Ssize(N, M));
    int skip = (SphericalEngine::coeff::Csize(N0, M0) -
                SphericalEngine::coeff::Csize(N0, M )) * sizeof(double);
    if (N == N0) {
      Utility::readarray<double, real, false>(stream, C);
      if (skip) stream.seekg(streamoff(skip), ios::cur);
      Utility::readarray<double, real, false>(stream, S);
      if (skip) stream.seekg(streamoff(skip), ios::cur);
    } else {
      for (int m = 0, k = 0; m <= M; ++m) {
        Utility::readarray<double, real, false>(stream, &C[k], N + 1 - m);
        stream.seekg((N0 - N) * sizeof(double), ios::cur);
        k += N + 1 - m;
      }
      if (skip) stream.seekg(streamoff(skip), ios::cur);
      for (int m = 1, k = 0; m <= M; ++m) {
        Utility::readarray<double, real, false>(stream, &S[k], N + 1 - m);
        stream.seekg((N0 - N) * sizeof(double), ios::cur);
        k += N + 1 - m;
      }
      if (skip) stream.seekg(streamoff(skip), ios::cur);
    }
    return;
  }

  /// \cond SKIP
  template Math::real GEOGRAPHICLIB_EXPORT
  SphericalEngine::Value<true, SphericalEngine::FULL, 1>
  (const coeff[], const real[], real, real, real, real, real&, real&, real&);
  template Math::real GEOGRAPHICLIB_EXPORT
  SphericalEngine::Value<false, SphericalEngine::FULL, 1>
  (const coeff[], const real[], real, real, real, real, real&, real&, real&);
  template Math::real GEOGRAPHICLIB_EXPORT
  SphericalEngine::Value<true, SphericalEngine::SCHMIDT, 1>
  (const coeff[], const real[], real, real, real, real, real&, real&, real&);
  template Math::real GEOGRAPHICLIB_EXPORT
  SphericalEngine::Value<false, SphericalEngine::SCHMIDT, 1>
  (const coeff[], const real[], real, real, real, real, real&, real&, real&);

  template Math::real GEOGRAPHICLIB_EXPORT
  SphericalEngine::Value<true, SphericalEngine::FULL, 2>
  (const coeff[], const real[], real, real, real, real, real&, real&, real&);
  template Math::real GEOGRAPHICLIB_EXPORT
  SphericalEngine::Value<false, SphericalEngine::FULL, 2>
  (const coeff[], const real[], real, real, real, real, real&, real&, real&);
  template Math::real GEOGRAPHICLIB_EXPORT
  SphericalEngine::Value<true, SphericalEngine::SCHMIDT, 2>
  (const coeff[], const real[], real, real, real, real, real&, real&, real&);
  template Math::real GEOGRAPHICLIB_EXPORT
  SphericalEngine::Value<false, SphericalEngine::SCHMIDT, 2>
  (const coeff[], const real[], real, real, real, real, real&, real&, real&);

  template Math::real GEOGRAPHICLIB_EXPORT
  SphericalEngine::Value<true, SphericalEngine::FULL, 3>
  (const coeff[], const real[], real, real, real, real, real&, real&, real&);
  template Math::real GEOGRAPHICLIB_EXPORT
  SphericalEngine::Value<false, SphericalEngine::FULL, 3>
  (const coeff[], const real[], real, real, real, real, real&, real&, real&);
  template Math::real GEOGRAPHICLIB_EXPORT
  SphericalEngine::Value<true, SphericalEngine::SCHMIDT, 3>
  (const coeff[], const real[], real, real, real, real, real&, real&, real&);
  template Math::real GEOGRAPHICLIB_EXPORT
  SphericalEngine::Value<false, SphericalEngine::SCHMIDT, 3>
  (const coeff[], const real[], real, real, real, real, real&, real&, real&);

  template CircularEngine GEOGRAPHICLIB_EXPORT
  SphericalEngine::Circle<true, SphericalEngine::FULL, 1>
  (const coeff[], const real[], real, real, real);
  template CircularEngine GEOGRAPHICLIB_EXPORT
  SphericalEngine::Circle<false, SphericalEngine::FULL, 1>
  (const coeff[], const real[], real, real, real);
  template CircularEngine GEOGRAPHICLIB_EXPORT
  SphericalEngine::Circle<true, SphericalEngine::SCHMIDT, 1>
  (const coeff[], const real[], real, real, real);
  template CircularEngine GEOGRAPHICLIB_EXPORT
  SphericalEngine::Circle<false, SphericalEngine::SCHMIDT, 1>
  (const coeff[], const real[], real, real, real);

  template CircularEngine GEOGRAPHICLIB_EXPORT
  SphericalEngine::Circle<true, SphericalEngine::FULL, 2>
  (const coeff[], const real[], real, real, real);
  template CircularEngine GEOGRAPHICLIB_EXPORT
  SphericalEngine::Circle<false, SphericalEngine::FULL, 2>
  (const coeff[], const real[], real, real, real);
  template CircularEngine GEOGRAPHICLIB_EXPORT
  SphericalEngine::Circle<true, SphericalEngine::SCHMIDT, 2>
  (const coeff[], const real[], real, real, real);
  template CircularEngine GEOGRAPHICLIB_EXPORT
  SphericalEngine::Circle<false, SphericalEngine::SCHMIDT, 2>
  (const coeff[], const real[], real, real, real);

  template CircularEngine GEOGRAPHICLIB_EXPORT
  SphericalEngine::Circle<true, SphericalEngine::FULL, 3>
  (const coeff[], const real[], real, real, real);
  template CircularEngine GEOGRAPHICLIB_EXPORT
  SphericalEngine::Circle<false, SphericalEngine::FULL, 3>
  (const coeff[], const real[], real, real, real);
  template CircularEngine GEOGRAPHICLIB_EXPORT
  SphericalEngine::Circle<true, SphericalEngine::SCHMIDT, 3>
  (const coeff[], const real[], real, real, real);
  template CircularEngine GEOGRAPHICLIB_EXPORT
  SphericalEngine::Circle<false, SphericalEngine::SCHMIDT, 3>
  (const coeff[], const real[], real, real, real);
  /// \endcond

} // namespace GeographicLib
