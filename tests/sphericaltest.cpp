/**
 * \file sphericaltest.cpp
 * \brief Check paired orders in SphericalEngine
 *
 * Licensed under the MIT/X11 License.  For more information, see
 * https://geographiclib.sourceforge.io/
 **********************************************************************/

#include <iostream>
#include <limits>
#include <vector>
#include <GeographicLib/SphericalHarmonic.hpp>
#include <GeographicLib/SphericalHarmonic1.hpp>
#include <GeographicLib/Utility.hpp>

using namespace std;
using namespace GeographicLib;

int main() {
  Utility::set_digits();
  typedef Math::real T;
  const int N = 8;
  vector<T> C(SphericalEngine::coeff::Csize(N, N)),
    S(SphericalEngine::coeff::Ssize(N, N));
  for (int i = 0; i < int(C.size()); ++i) C[i] = T(i % 11 - 5) / 16;
  for (int i = 0; i < int(S.size()); ++i) S[i] = T(i % 7 - 3) / 8;

  // Compare every possible last order with the single-column calculation.
  // Setting tau = 0 in SphericalHarmonic1 cancels the second set.
  int errors = 0;
  for (unsigned norm : {SphericalHarmonic::FULL, SphericalHarmonic::SCHMIDT})
    for (int M = 0; M <= N; ++M) {
      SphericalHarmonic sh(C, S, N, N, M, 5, norm);
      SphericalHarmonic1 ref(C, S, N, N, M, C, S, N, N, M, 5, norm);
      T x, y, z, rx, ry, rz, cx, cy, cz,
        v = sh(3, 4, 2, x, y, z),
        r = ref(0, 3, 4, 2, rx, ry, rz),
        c = sh.Circle(5, 2, true)(T(4)/5, T(3)/5, cx, cy, cz);
      T tol = 512 * numeric_limits<T>::epsilon();
      const T diff[] = {
        v-r, x-rx, y-ry, z-rz, c-r, cx-rx, cy-ry, cz-rz,
        sh(3, 4, 2)-r, sh.Circle(5, 2, false)(T(4)/5, T(3)/5)-r};
      for (T d : diff)
        if (!(fabs(d) <= tol)) {
          cout << "norm = " << norm << ", M = " << M << ", error = "
               << d << "\n";
          ++errors;
        }
    }
  return errors ? 1 : 0;
}
