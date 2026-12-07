#pragma once
#include "LocalizationResult.hpp"
#include "Realtime/EphysOnlyLocalizer.hpp"

#include <JuceHeader.h>

namespace ProbeViewer::Localization
{
// Saves the estimate of every update in the folder of its localization session (Localize ...
// Reset): localization.json and channels.csv hold the latest update and are rewritten each time;
// updates.csv gets one line per update. Positions are in IBL coordinates (µm from bregma: x ML,
// right positive; y AP, anterior positive; z DV, up positive) and in Allen CCF coordinates (µm from
// the corner of the CCF volume: AP, DV, ML, as iblatlas AllenAtlas.xyz2ccf).
struct LocalizationRecord
{
    const LocalizationResult& result;
    const Realtime::LocalizationOutput& output;
    const Realtime::LocalizerBundle& bundle;
    juce::String bundleDirectory, planFile, planProbe, planSource;
    double seconds = 0.0;
};

bool saveLocalization (const juce::File& sessionDirectory, const LocalizationRecord& record, juce::String& error);
} // namespace ProbeViewer::Localization
