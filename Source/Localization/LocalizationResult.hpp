#pragma once
#include "LocalizationTypes.hpp"
#include <JuceHeader.h>
#include <array>
#include <memory>
#include <vector>

namespace ProbeViewer::Localization
{
struct ChannelLocalization
{
    int channelIndex = -1;      // row order: 0 is the top of the probe
    int electrodeIndex = -1;    // Open Ephys neuropixels.electrode_index when available
    float depthUm = 0.0f;       // distance from the tip
    int regionId = 0;           // Allen id
    juce::String acronym { "OUT" };
    juce::Colour colour { juce::Colours::darkgrey };
    float confidence = 0.0f;    // P(region correct) at the displayed level (calibrated on held-out IBL
                                // insertions); 0 for channels without a signal
    CcfPoint ccf;
};

struct SliceVoxel
{
    float uUm = 0.0f;
    float vUm = 0.0f;
    int regionId = 0;
    juce::Colour colour { juce::Colours::black };
};

// A plane of the atlas: voxel colours at (u, v), and the basis that maps xyz (µm) onto it.
struct AtlasSlice
{
    bool valid = false;
    std::array<float, 3> originXyzUm {};
    std::array<float, 3> basisUXyz {};
    std::array<float, 3> basisVXyz {};
    std::array<float, 3> normalXyz {};
    float voxelSizeUm = 200.0f;
    float minUUm = 0.0f;
    float maxUUm = 0.0f;
    float minVUm = 0.0f;
    float maxVUm = 0.0f;
    std::vector<SliceVoxel> voxels;
};

struct LocalizationResult
{
    bool valid = false;
    juce::String status;
    juce::String modelName;
    ProbeIdentity probe;

    juce::String apStreamKey;
    juce::String lfStreamKey;
    juce::String streamKey;

    juce::String initializationSource; // what the plan came from, shown in the slice title
    juce::String initializationFilePath;
    double createdTimeSeconds = 0.0;
    double objectiveScore = 0.0;
    int localizationFeatureCount = 0;
    int snippetCount = 0;              // snippets used by this update

    // Quality of the estimate: the feature fit (no plan prior; Realtime::LocalizationOutput::fit) at
    // the estimate and at the plan, with its 10th-90th percentile on held-out IBL insertions; and the
    // expected share of the channels in the right region (displayed level, and both levels).
    double featureFit = 0.0, planFeatureFit = 0.0, fitReferenceLow = 0.0, fitReferenceHigh = 0.0;
    double expectedAccuracy = 0.0, expectedAccuracyCosmos = 0.0, expectedAccuracyBeryl = 0.0;
    juce::String regionLevel { "Beryl" };
    juce::String exportDirectory;      // where this update was saved (empty if it was not)

    CcfPoint entry;
    CcfPoint tip;
    std::vector<ChannelLocalization> channels;

    std::vector<std::array<float, 3>> initialTrajectoryXyzUm;   // the plan (µm)
    std::vector<std::array<float, 3>> predictedTrajectoryXyzUm; // the estimate (µm)

    // Tilted coronal slice, and the tilted sagittal one drawn beside it.
    AtlasSlice atlasSlice;
    AtlasSlice secondarySlice;
};

using LocalizationResultPtr = std::shared_ptr<const LocalizationResult>;
}
