/*
 * Chih-Chi Hu, Sep 2026
 */

#include "ufo/qcbiasfilters/CloudDiffFilter.h"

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

static QcBiasFilterMaker<CloudDiffFilter> makerCloudDiffFilter_("cloud_diff_filter");

// -----------------------------------------------------------------------------

CloudDiffFilter::CloudDiffFilter(const Parameters_ & parameters, const oops::ObsVariables & vars)
  : QcBiasFilterBase(parameters, vars)
{
  threshold_ = parameters.threshold.value();
  if (threshold_.size() != selectedChannels_.size()) {
    throw eckit::BadValue("cloud_diff_filter: 'threshold' must have one entry per channel "
                          "selected via 'channels' (or per channel of this obs space, "
                          "if 'channels' is not set)", Here());
  }

  const std::string definition = parameters.cloudDefinition.value();
  if (definition != "O14" && definition != "H16") {
    throw eckit::BadValue("cloud_diff_filter: 'cloud definition' must be O14 or H16, got '" +
                          definition + "'", Here());
  }
  useH16_ = (definition == "H16");

  if (useH16_) {
    if (parameters.btlim.value() == boost::none ||
        parameters.btlim.value()->size() != selectedChannels_.size()) {
      throw eckit::BadValue("cloud_diff_filter: H16 requires 'btlim' with one entry per "
                            "selected channel", Here());
    }
    btlim_ = *parameters.btlim.value();
  } else {
    if (parameters.btlim.value() != boost::none) {
      throw eckit::BadValue("cloud_diff_filter: 'btlim' is only used with H16", Here());
    }
    // only O14 needs the clear-sky diagnostic from the obs operator
    hdiags_ += oops::ObsVariables({"brightness_temperature_assuming_clear_sky"},
                                  selectedChannels_);
  }
}

// -----------------------------------------------------------------------------

void CloudDiffFilter::compute(const ioda::ObsSpace & odb, const GeoVaLs &,
                              const ObsDiagnostics & ydiags, const ioda::ObsVector & hofx,
                              ioda::ObsDataVector<int> & qc_bias) const {
  const std::size_t nlocs = hofx.nlocs();

  std::vector<float> obsBT(nlocs);
  std::vector<float> btRef(nlocs);   // O14: clear-sky BT; H16: btlim

  for (std::size_t jsel = 0; jsel < selectedChannels_.size(); ++jsel) {
    const int channel = selectedChannels_[jsel];
    const std::size_t jch = channelIndices_[jsel];   // position in the FULL channel list

    // observed brightness temperature for this channel, straight from the obs database
    odb.get_db("ObsValue", "brightnessTemperature", obsBT, {channel});
    // reference BT for this channel
    if (useH16_) {
      std::fill(btRef.begin(), btRef.end(), btlim_[jsel]);
    } else {
      ydiags.get(btRef, "brightness_temperature_assuming_clear_sky_" + std::to_string(channel));
    }

    for (std::size_t jloc = 0; jloc < nlocs; ++jloc) {
      const std::size_t idx = jloc * hofx.nvars() + jch;
      const double modelBT = hofx[idx];   // pre-bias-correction model BT, per ObsOperator.cc

      const double modelCloud = std::max(0.0, static_cast<double>(btRef[jloc]) - modelBT);
      const double obsCloud   = std::max(0.0, static_cast<double>(btRef[jloc]) -
                                              static_cast<double>(obsBT[jloc]));

      // 0 = keep in the bias coefficient update, 1 = exclude
      qc_bias[jch][jloc] =
          (std::abs(obsCloud - modelCloud) < threshold_[jsel]) ? 0 : 1;
    }
  }
}

}  // namespace ufo
