/*
 * Only let observations that are clear-sky in BOTH model and observation update the bias coefficients
 * Chih-Chi Hu, Dec 2026
 */

#ifndef UFO_QCBIASFILTERS_CLEARSKYFILTER_H_
#define UFO_QCBIASFILTERS_CLEARSKYFILTER_H_

#include <string>
#include <vector>

#include "oops/util/parameters/OptionalParameter.h"
#include "oops/util/parameters/RequiredParameter.h"
#include "ufo/qcbiasfilters/QcBiasFilterBase.h"

namespace ufo {

class ClearSkyFilterParameters : public QcBiasFilterParametersBase {
  OOPS_CONCRETE_PARAMETERS(ClearSkyFilterParameters, QcBiasFilterParametersBase)
 public:
  /// How "clear" is decided:
  ///   "bt_window":      abs(model BT - BTref) < threshold AND abs(obs BT - BTref) < threshold
  ///   "ahi_cloud_type": abs(model BT - clear-sky BT) < threshold AND MetaData/cloudType = 0
  oops::RequiredParameter<std::string> method{"method", this};
  /// bt_window only (required there):
  ///   "O14": BTref = clear-sky BT of each observation (ObsDiagnostics)
  ///   "H16": BTref = 'btlim', a fixed value per channel
  oops::OptionalParameter<std::string> cloudDefinition{"cloud definition", this};
  /// BT limit (K) per selected channel. Required for H16, not allowed otherwise.
  oops::OptionalParameter<std::vector<float>> btlim{"btlim", this};
  /// One threshold (K) per channel selected via 'channels', in ascending channel order.
  /// Required for bt_window; defaults to 0.01 K for ahi_cloud_type.
  oops::OptionalParameter<std::vector<float>> threshold{"threshold", this};
};

/// \brief Keeps an observation in the VarBC coefficient update only if both the model and
/// the observation are clear-sky. The model BT is H(x) before bias correction.
class ClearSkyFilter : public QcBiasFilterBase {
 public:
  typedef ClearSkyFilterParameters Parameters_;

  ClearSkyFilter(const Parameters_ &, const oops::ObsVariables &);

  void compute(const ioda::ObsSpace &, const GeoVaLs &, const ObsDiagnostics &,
               const ioda::ObsVector & hofx, ioda::ObsDataVector<int> & qc_bias) const override;

 private:
  bool useCloudType_;               ///< true: ahi_cloud_type, false: bt_window
  bool useH16_;                     ///< true: BTref = btlim_, false: BTref = clear-sky BT
  std::vector<float> threshold_;
  std::vector<float> btlim_;        ///< only filled for H16
};

}  // namespace ufo

#endif  // UFO_QCBIASFILTERS_CLEARSKYFILTER_H_
