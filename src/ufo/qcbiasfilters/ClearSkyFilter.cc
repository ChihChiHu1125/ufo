/*
 * Chih-Chi Hu, Dec 2026
 */

#include "ufo/qcbiasfilters/ClearSkyFilter.h"

#include <algorithm>
#include <cmath>
#include <string>
#include <vector>

#include "eckit/exception/Exceptions.h"

#include "ioda/ObsDataVector.h"
#include "ioda/ObsSpace.h"
#include "ioda/ObsVector.h"

#include "ufo/ObsDiagnostics.h"

namespace ufo {

static QcBiasFilterMaker<ClearSkyFilter> makerClearSkyFilter_("clear_sky_filter");

// -----------------------------------------------------------------------------

ClearSkyFilter::ClearSkyFilter(const Parameters_ & parameters, const oops::ObsVariables & vars)
  : QcBiasFilterBase(parameters, vars), useCloudType_(false), useH16_(false)
{
  const std::string method = parameters.method.value();
  if (method != "bt_window" && method != "ahi_cloud_type") {
    throw eckit::BadValue("clear_sky_filter: 'method' must be bt_window or ahi_cloud_type, "
                          "got '" + method + "'", Here());
  }
  useCloudType_ = (method == "ahi_cloud_type");

  if (useCloudType_) {
    // the model side always uses the clear-sky BT (O14)
    if (parameters.cloudDefinition.value() != boost::none) {
      throw eckit::BadValue("clear_sky_filter: 'cloud definition' is only used with bt_window",
                            Here());
    }
  } else {
    if (parameters.cloudDefinition.value() == boost::none) {
      throw eckit::BadValue("clear_sky_filter: bt_window requires 'cloud definition' "
                            "(O14 or H16)", Here());
    }
    const std::string definition = *parameters.cloudDefinition.value();
    if (definition != "O14" && definition != "H16") {
      throw eckit::BadValue("clear_sky_filter: 'cloud definition' must be O14 or H16, got '" +
                            definition + "'", Here());
    }
    useH16_ = (definition == "H16");
  }

  if (useH16_) {
    if (parameters.btlim.value() == boost::none ||
        parameters.btlim.value()->size() != selectedChannels_.size()) {
      throw eckit::BadValue("clear_sky_filter: H16 requires 'btlim' with one entry per "
                            "selected channel", Here());
    }
    btlim_ = *parameters.btlim.value();
  } else {
    if (parameters.btlim.value() != boost::none) {
      throw eckit::BadValue("clear_sky_filter: 'btlim' is only used with H16", Here());
    }
    // the clear-sky diagnostic from the obs operator
    hdiags_ += oops::ObsVariables({"brightness_temperature_assuming_clear_sky"},
                                  selectedChannels_);
  }

  if (parameters.threshold.value() != boost::none) {
    threshold_ = *parameters.threshold.value();
  } else if (useCloudType_) {
    threshold_.assign(selectedChannels_.size(), 0.01f);
  } else {
    throw eckit::BadValue("clear_sky_filter: bt_window requires 'threshold'", Here());
  }
  if (threshold_.size() != selectedChannels_.size()) {
    throw eckit::BadValue("clear_sky_filter: 'threshold' must have one entry per selected "
                          "channel", Here());
  }
}

// -----------------------------------------------------------------------------

void ClearSkyFilter::compute(const ioda::ObsSpace & odb, const GeoVaLs &,
                             const ObsDiagnostics & ydiags, const ioda::ObsVector & hofx,
                             ioda::ObsDataVector<int> & qc_bias) const {
  const std::size_t nlocs = hofx.nlocs();

  std::vector<float> obsBT(nlocs);
  std::vector<float> btRef(nlocs);   // O14: clear-sky BT; H16: btlim
  std::vector<float> cloudType;      // one value per location, 0 = clear
  if (useCloudType_) {
    cloudType.resize(nlocs);
    odb.get_db("MetaData", "cloudType", cloudType);
  }

  // a valid IR BT lies within (0, 400) K; this rejects missing and fill values
  const auto valid = [](double bt) { return bt > 0.0 && bt < 400.0; };

  for (std::size_t jsel = 0; jsel < selectedChannels_.size(); ++jsel) {
    const int channel = selectedChannels_[jsel];
    const std::size_t jch = channelIndices_[jsel];   // position in the FULL channel list

    odb.get_db("ObsValue", "brightnessTemperature", obsBT, {channel});
    if (useH16_) {
      std::fill(btRef.begin(), btRef.end(), btlim_[jsel]);
    } else {
      ydiags.get(btRef, "brightness_temperature_assuming_clear_sky_" + std::to_string(channel));
    }

    for (std::size_t jloc = 0; jloc < nlocs; ++jloc) {
      const std::size_t idx = jloc * hofx.nvars() + jch;
      const double modelBT = hofx[idx];   // pre-bias-correction model BT, per ObsOperator.cc
      const double obs = obsBT[jloc];
      const double ref = btRef[jloc];

      const bool modelClear = std::abs(modelBT - ref) < threshold_[jsel];
      const bool obsClear = useCloudType_ ? cloudType[jloc] == 0.0f
                                          : std::abs(obs - ref) < threshold_[jsel];
      const bool keep = valid(modelBT) && valid(obs) && valid(ref) && modelClear && obsClear;

      // 0 = keep in the bias coefficient update, 1 = exclude
      qc_bias[jch][jloc] = keep ? 0 : 1;
    }
  }
}

}  // namespace ufo
