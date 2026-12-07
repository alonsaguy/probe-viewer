#include "LocalizationExport.hpp"

#include <cmath>
#include <limits>

namespace ProbeViewer::Localization
{
namespace
{
using Realtime::V3;

// Allen CCF position (µm; AP, DV, ML) of an IBL position (µm), as iblatlas AllenAtlas.xyz2ccf:
// bregma is at CCF ML 5739, AP 5400, DV 332 µm.
std::array<double, 3> ccfApDvMl (const V3& xyzUm)
{
    return { 5400.0 - xyzUm[1], 332.0 - xyzUm[2], 5739.0 + xyzUm[0] };
}

juce::String num (double v, int decimals)
{
    return std::isfinite (v) ? juce::String (v, decimals) : juce::String();
}

juce::var numVar (double v, int decimals)
{
    if (! std::isfinite (v))
        return {};
    const double scale = std::pow (10.0, decimals);
    return std::round (v * scale) / scale;
}

juce::var triple (const std::array<double, 3>& p, int decimals)
{
    juce::Array<juce::var> a;
    for (double v : p)
        a.add (numVar (v, decimals));
    return a;
}

juce::String regionId (const Realtime::LocalizerBundle& b, int row)
{
    return row >= 0 ? juce::String (b.regions[static_cast<size_t> (row)].id) : juce::String();
}

juce::String regionAcronym (const Realtime::LocalizerBundle& b, int row)
{
    return row >= 0 ? juce::String (b.regions[static_cast<size_t> (row)].acronym) : juce::String();
}

template <typename T>
T at (const std::vector<T>& v, size_t i, T fallback)
{
    return i < v.size() ? v[i] : fallback;
}
} // namespace

bool saveLocalization (const juce::File& dir, const LocalizationRecord& rec, juce::String& error)
{
    if (! dir.isDirectory() && dir.createDirectory().failed())
    {
        error = "cannot create " + dir.getFullPathName();
        return false;
    }
    const auto& out = rec.output;
    const auto& res = rec.result;
    const auto& b = rec.bundle;
    const auto& cm = b.confidence;
    const double nan = std::numeric_limits<double>::quiet_NaN();
    const auto time = juce::Time::getCurrentTime().toISO8601 (true);
    const size_t C = out.channelXyzM.size();
    std::vector<V3> um (C);
    for (size_t c = 0; c < C; ++c)
        for (size_t k = 0; k < 3; ++k)
            um[c][k] = out.channelXyzM[c][k] * 1e6;
    const V3 top = C > 0 ? um.front() : V3 { nan, nan, nan };
    const V3 tip = C > 0 ? um.back() : V3 { nan, nan, nan };

    // channels.csv: the latest estimate, one row per channel, top of the probe first.
    juce::String csv ("row,channel,electrode,depth_um,valid,x_um,y_um,z_um,ccf_ap_um,ccf_dv_um,ccf_ml_um,"
                      "cosmos_id,cosmos_acronym,cosmos_confidence,beryl_id,beryl_acronym,beryl_confidence,bin_fit\n");
    for (size_t r = 0; r < C; ++r)
    {
        const auto ccf = ccfApDvMl (um[r]);
        const int bin = at (out.binOfChannel, r, -1);
        const double fit = bin >= 0 ? at (out.binFit, static_cast<size_t> (bin), nan) : nan;
        const int cosmos = at (out.cosmosRow, r, -1), beryl = at (out.berylRow, r, -1);
        csv << static_cast<int> (r) << "," << static_cast<int> (C - 1 - r) << ","
            << (r < res.channels.size() ? res.channels[r].electrodeIndex : -1) << ","
            << (r < res.channels.size() ? num (res.channels[r].depthUm, 0) : juce::String()) << ","
            << (at (out.valid, r, uint8_t (0)) ? 1 : 0) << ","
            << num (um[r][0], 1) << "," << num (um[r][1], 1) << "," << num (um[r][2], 1) << ","
            << num (ccf[0], 1) << "," << num (ccf[1], 1) << "," << num (ccf[2], 1) << ","
            << regionId (b, cosmos) << "," << regionAcronym (b, cosmos) << "," << num (at (out.cosmosConfidence, r, nan), 3) << ","
            << regionId (b, beryl) << "," << regionAcronym (b, beryl) << "," << num (at (out.berylConfidence, r, nan), 3) << ","
            << num (fit, 4) << "\n";
    }

    // localization.json: the latest update.
    auto* fit = new juce::DynamicObject();
    fit->setProperty ("estimate", numVar (out.fit, 4));
    fit->setProperty ("plan", numVar (out.planFit, 4));
    fit->setProperty ("heldout_ibl_p10", numVar (cm.fitP10, 4));
    fit->setProperty ("heldout_ibl_median", numVar (cm.fitP50, 4));
    fit->setProperty ("heldout_ibl_p90", numVar (cm.fitP90, 4));
    auto* accuracy = new juce::DynamicObject();
    accuracy->setProperty ("cosmos", numVar (out.cosmosExpectedAccuracy, 4));
    accuracy->setProperty ("beryl", numVar (out.berylExpectedAccuracy, 4));
    auto* trajectory = new juce::DynamicObject();
    trajectory->setProperty ("top_channel_xyz_um", triple (top, 1));
    trajectory->setProperty ("deepest_channel_xyz_um", triple (tip, 1));
    trajectory->setProperty ("top_channel_ccf_apdvml_um", triple (ccfApDvMl (top), 1));
    trajectory->setProperty ("deepest_channel_ccf_apdvml_um", triple (ccfApDvMl (tip), 1));
    trajectory->setProperty ("theta_deg", numVar (out.thetaDeg, 3));
    trajectory->setProperty ("phi_deg", numVar (out.phiDeg, 3));
    trajectory->setProperty ("length_um", numVar (out.lengthUm, 1));
    juce::Array<juce::var> trace;
    for (const auto& p : out.traceXyzM)
        trace.add (triple ({ p[0] * 1e6, p[1] * 1e6, p[2] * 1e6 }, 1));
    trajectory->setProperty ("bin_centres_xyz_um", trace);

    auto* o = new juce::DynamicObject();
    o->setProperty ("format", "probe-localizer/1");
    o->setProperty ("time", time);
    o->setProperty ("probe", res.probe.displayName);
    o->setProperty ("probe_serial_number", res.probe.serialNumber);
    o->setProperty ("ap_stream", res.apStreamKey);
    o->setProperty ("lf_stream", res.lfStreamKey);
    o->setProperty ("snippets", res.snippetCount);
    o->setProperty ("update_seconds", numVar (rec.seconds, 2));
    o->setProperty ("plan_file", rec.planFile);
    o->setProperty ("plan_probe", rec.planProbe);
    o->setProperty ("plan_format", rec.planSource);
    o->setProperty ("bundle", rec.bundleDirectory);
    o->setProperty ("feature_set", juce::String (b.featureSet));
    o->setProperty ("displayed_region_level", res.regionLevel);
    o->setProperty ("feature_fit", fit);
    o->setProperty ("expected_accuracy", accuracy);
    o->setProperty ("confidence_calibration", cm.fromBundle ? juce::String ("bundle")
                                                            : "built-in: " + juce::String (cm.calibrationInsertions) + " held-out IBL insertions (2026_W45 model)");
    o->setProperty ("score", numVar (out.score, 5));
    o->setProperty ("trajectory", trajectory);
    o->setProperty ("coordinates", "xyz: IBL, um from bregma (x ML right +, y AP anterior +, z DV up +); "
                                   "ccf: Allen CCF, um (AP, DV, ML), as iblatlas AllenAtlas.xyz2ccf");
    o->setProperty ("channels", "channels.csv");

    const auto updateLine = time + "," + juce::String (res.snippetCount) + "," + num (rec.seconds, 2) + "," + num (out.fit, 4) + ","
                          + num (out.planFit, 4) + "," + num (out.cosmosExpectedAccuracy, 4) + "," + num (out.berylExpectedAccuracy, 4) + ","
                          + num (out.score, 5) + "," + num (out.thetaDeg, 3) + "," + num (out.phiDeg, 3) + "," + num (out.lengthUm, 1) + ","
                          + num (top[0], 1) + "," + num (top[1], 1) + "," + num (top[2], 1) + ","
                          + num (tip[0], 1) + "," + num (tip[1], 1) + "," + num (tip[2], 1) + "\n";
    const auto updates = dir.getChildFile ("updates.csv");
    bool ok = true;
    if (! updates.existsAsFile())
        ok = updates.replaceWithText ("time,snippets,update_seconds,feature_fit,plan_feature_fit,expected_accuracy_cosmos,"
                                      "expected_accuracy_beryl,score,theta_deg,phi_deg,length_um,top_x_um,top_y_um,top_z_um,"
                                      "deepest_x_um,deepest_y_um,deepest_z_um\n");
    // replaceWithText writes a temporary file and then swaps it in: a reader never sees half a file.
    ok = ok && updates.appendText (updateLine)
         && dir.getChildFile ("channels.csv").replaceWithText (csv)
         && dir.getChildFile ("localization.json").replaceWithText (juce::JSON::toString (juce::var (o)));
    if (! ok)
        error = "cannot write in " + dir.getFullPathName();
    return ok;
}
} // namespace ProbeViewer::Localization
