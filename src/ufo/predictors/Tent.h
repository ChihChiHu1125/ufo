/*
 * Chih-Chi Hu, Dec 2026
 */

#ifndef UFO_PREDICTORS_TENT_H_
#define UFO_PREDICTORS_TENT_H_

#include <string>
#include <vector>

#include "oops/util/parameters/OptionalParameter.h"
#include "oops/util/parameters/Parameter.h"
#include "oops/util/parameters/RequiredParameter.h"
#include "ufo/predictors/PredictorBase.h"

namespace ufo {

// -----------------------------------------------------------------------------

/// The option names follow the offline estimator (mpas_jedi_satbias_offline.py,
/// `{compute: tent, ...}`).
class TentParameters : public PredictorParametersBase {
  OOPS_CONCRETE_PARAMETERS(TentParameters, PredictorParametersBase)

 public:
  /// Reference BT (Bclr) of the cloud effect max(Bclr - BT, 0):
  ///   "O14": clear-sky BT of each observation (ObsDiagnostics)
  ///   "H16": 'fixed_bclr', one value per channel
  oops::RequiredParameter<std::string> method{"method", this};
  /// "model": cloud effect of the model only; "both": mean of the model and observed ones
  oops::Parameter<std::string> cloud{"cloud", "model", this};
  /// Number of tents. This one YAML entry creates n predictors.
  oops::RequiredParameter<int> n{"n", this};
  /// Upper end of the tents (K), one value per channel in the order of the obs space channels
  oops::RequiredParameter<std::vector<float>> max{"max", this};
  /// Bclr (K), one value per channel. Required for H16, not allowed for O14.
  oops::OptionalParameter<std::vector<float>> fixedBclr{"fixed_bclr", this};
};

// -----------------------------------------------------------------------------

/// \brief Piecewise-linear ("tent") functions of the cloud effect as VarBC predictors
///
/// Predictor j of the n created by one entry is tentBasis(CA, j, n, max), with CA the cloud
/// effect selected by 'method' and 'cloud'. The coefficient names in the satbias files are
/// SymmCldImpact_tent_<j> (cloud: both) or ModelCldImpact_tent_<j> (cloud: model), j = 1..n,
/// as written by the offline estimator.
class Tent : public PredictorBase {
 public:
  typedef TentParameters Parameters_;

  Tent(const Parameters_ &, const oops::ObsVariables &);

  std::size_t numberOfElements() const override {return number_;}
  void setElement(std::size_t) override;

  void compute(const ioda::ObsSpace &,
               const GeoVaLs &,
               const ObsDiagnostics &,
               const ObsBias &,
               ioda::ObsVector &) const override;

 private:
  std::vector<int> channels_;
  std::vector<float> max_;
  std::vector<float> fixedBclr_;
  std::string prefix_;
  int number_;
  int element_;        ///< tent index j, 1..number_
  bool useH16_;
  bool useObs_;        ///< cloud: both
};

// -----------------------------------------------------------------------------

}  // namespace ufo

#endif  // UFO_PREDICTORS_TENT_H_
