/*
 * Chih-Chi Hu, Dec 2026
 */

#ifndef UFO_PREDICTORS_TENTBASIS_H_
#define UFO_PREDICTORS_TENTBASIS_H_

#include <algorithm>
#include <cmath>

namespace ufo {

/// \brief Value at \p x of tent \p j (1..n) of a set of n evenly spaced tents on [0, xmax]
/// (Hu & Tong 2026, JAMES Part II, eqs. 11-13).
///
/// Centres c_j = j d, half width d = xmax / n. Tents 1..n-1 are 1 - |x - c_j| / d (0 outside
/// that range); the last one rises from c_(n-1) to 1 at xmax and stays 1 above. All are 0 at
/// x = 0: the clear-sky bias belongs to the constant predictor.
inline double tentBasis(const double x, const int j, const int n, const double xmax) {
  const double d = xmax / n;
  if (j < n) return std::max(0.0, 1.0 - std::abs(x - j * d) / d);
  return std::min(1.0, std::max(0.0, (x - (n - 1) * d) / d));
}

}  // namespace ufo

#endif  // UFO_PREDICTORS_TENTBASIS_H_
