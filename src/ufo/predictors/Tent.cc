/*
 * Chih-Chi Hu, Dec 2026
 */

#include "ufo/predictors/Tent.h"

#include <algorithm>
#include <string>
#include <vector>

#include "eckit/exception/Exceptions.h"

#include "ioda/ObsSpace.h"
#include "ioda/ObsVector.h"

#include "oops/util/Logger.h"
#include "oops/util/missingValues.h"

#include "ufo/ObsDiagnostics.h"
#include "ufo/predictors/TentBasis.h"

namespace ufo {

static PredictorMaker<Tent> makerFuncTent_("tent");

// -----------------------------------------------------------------------------

Tent::Tent(const Parameters_ & parameters, const oops::ObsVariables & vars)
  : PredictorBase(parameters, vars), channels_(vars.channels()),
    number_(parameters.n.value()), element_(1) {
  const std::string method = parameters.method.value();
  if (method != "O14" && method != "H16") {
    throw eckit::BadValue("tent predictor: 'method' must be O14 or H16, got '" + method + "'",
                          Here());
  }
  useH16_ = (method == "H16");

  const std::string cloud = parameters.cloud.value();
  if (cloud != "model" && cloud != "both") {
    throw eckit::BadValue("tent predictor: 'cloud' must be model or both, got '" + cloud + "'",
                          Here());
  }
  useObs_ = (cloud == "both");

  if (channels_.empty()) {
    throw eckit::BadValue("tent predictor: the obs space has no channels", Here());
  }
  if (number_ < 1) {
    throw eckit::BadValue("tent predictor: 'n' must be at least 1", Here());
  }
  max_ = parameters.max.value();
  if (max_.size() != channels_.size() ||
      !std::all_of(max_.begin(), max_.end(), [](float x) {return x > 0.0f;})) {
    throw eckit::BadValue("tent predictor: 'max' must have one positive value per channel",
                          Here());
  }
  if (useH16_) {
    if (parameters.fixedBclr.value() == boost::none ||
        parameters.fixedBclr.value()->size() != channels_.size()) {
      throw eckit::BadValue("tent predictor: H16 requires 'fixed_bclr' with one value per "
                            "channel", Here());
    }
    fixedBclr_ = *parameters.fixedBclr.value();
  } else {
    if (parameters.fixedBclr.value() != boost::none) {
      throw eckit::BadValue("tent predictor: 'fixed_bclr' is only used with H16", Here());
    }
    hdiags_ += oops::ObsVariables({"brightness_temperature_assuming_clear_sky"}, channels_);
  }
  hdiags_ += oops::ObsVariables({"brightness_temperature"}, channels_);

  prefix_ = useObs_ ? "SymmCldImpact" : "ModelCldImpact";
  setElement(0);
}

// -----------------------------------------------------------------------------

void Tent::setElement(std::size_t j) {
  element_ = static_cast<int>(j) + 1;
  name() = prefix_ + "_tent_" + std::to_string(element_);
}

// -----------------------------------------------------------------------------

void Tent::compute(const ioda::ObsSpace & odb, const GeoVaLs &, const ObsDiagnostics & ydiags,
                   const ObsBias &, ioda::ObsVector & out) const {
  const std::size_t nlocs = out.nlocs();
  const std::size_t nvars = out.nvars();
  ASSERT(nvars == channels_.size());
  const double missing = util::missingValue<double>();

  // a valid IR BT lies within (0, 400) K; this rejects missing and fill values
  const auto valid = [](double bt) {return bt > 0.0 && bt < 400.0;};

  std::vector<float> model(nlocs);
  std::vector<float> obs(nlocs);
  std::vector<float> clear(nlocs);

  for (std::size_t jvar = 0; jvar < nvars; ++jvar) {
    const std::string chstr = std::to_string(channels_[jvar]);
    ydiags.get(model, "brightness_temperature_" + chstr);
    if (useObs_) odb.get_db("ObsValue", "brightnessTemperature", obs, {channels_[jvar]});
    if (useH16_) {
      std::fill(clear.begin(), clear.end(), fixedBclr_[jvar]);
    } else {
      ydiags.get(clear, "brightness_temperature_assuming_clear_sky_" + chstr);
    }

    for (std::size_t jloc = 0; jloc < nlocs; ++jloc) {
      const std::size_t idx = jloc * nvars + jvar;
      const double b = model[jloc];
      const double c = clear[jloc];
      if (!valid(b) || !valid(c) || (useObs_ && !valid(obs[jloc]))) {
        out[idx] = missing;
        continue;
      }
      double cloudEffect = std::max(c - b, 0.0);
      if (useObs_) cloudEffect = 0.5 * (cloudEffect + std::max(c - obs[jloc], 0.0));
      out[idx] = tentBasis(cloudEffect, element_, number_, max_[jvar]);
    }
  }
}

// -----------------------------------------------------------------------------

}  // namespace ufo
