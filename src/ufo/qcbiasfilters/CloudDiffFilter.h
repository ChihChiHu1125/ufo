/*
 * Define model & obs cloud as max(BTref - BT, 0), keep the obs if abs(model cloud - obs cloud) < threshold
 * Chih-Chi Hu, Sep 2026
 */

#ifndef UFO_QCBIASFILTERS_CLOUDDIFFFILTER_H_
#define UFO_QCBIASFILTERS_CLOUDDIFFFILTER_H_

#include <string>
#include <vector>

#include "oops/util/parameters/OptionalParameter.h"
#include "oops/util/parameters/RequiredParameter.h"
#include "ufo/qcbiasfilters/QcBiasFilterBase.h"

namespace ufo {

class CloudDiffFilterParameters : public QcBiasFilterParametersBase {
  OOPS_CONCRETE_PARAMETERS(CloudDiffFilterParameters, QcBiasFilterParametersBase)
 public:
  /// Reference BT used to define the cloud amount max(BTref - BT, 0):
  ///   "O14": BTref = clear-sky BT of each observation (ObsDiagnostics)
  ///   "H16": BTref = 'btlim', a fixed value per channel
  oops::RequiredParameter<std::string> cloudDefinition{"cloud definition", this};
  /// BT limit (K) per selected channel, same order as 'threshold'. Required for H16,
  /// not allowed for O14.
  oops::OptionalParameter<std::vector<float>> btlim{"btlim", this};
  /// One threshold (K) per channel selected via 'channels', in ascending channel order
  /// (per simulated channel of this obs space if 'channels' is not set).
  oops::RequiredParameter<std::vector<float>> threshold{"threshold", this};
};

/// \brief Keeps an observation in the VarBC coefficient update only if
/// abs(obs cloud - model cloud) < threshold, where cloud = max(BTref - BT, 0).
/// See 'cloud definition' for the choice of BTref.
class CloudDiffFilter : public QcBiasFilterBase {
 public:
  typedef CloudDiffFilterParameters Parameters_;

  CloudDiffFilter(const Parameters_ &, const oops::ObsVariables &);

  void compute(const ioda::ObsSpace &, const GeoVaLs &, const ObsDiagnostics &,
              const ioda::ObsVector & hofx, ioda::ObsDataVector<int> & qc_bias) const override;

 private:
  std::vector<float> threshold_;
  bool useH16_;                ///< true: H16, false: O14
  std::vector<float> btlim_;   ///< only filled for H16
};

}  // namespace ufo

#endif  // UFO_QCBIASFILTERS_CLOUDDIFFFILTER_H_
