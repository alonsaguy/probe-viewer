# Probe Localizer

Probe Localizer is a fork of the Open Ephys [Probe Viewer](https://github.com/open-ephys-plugins/probe-viewer) that adds real-time probe localization (see [below](#real-time-probe-localization-experimental)). It is a separate plugin, named **Probe Localizer** in the GUI and built as `probe-localizer.dll` (`.so`, `.bundle`), so it can be installed next to the standard Probe Viewer without replacing it.

![probe-viewer-editor](https://open-ephys.github.io/gui-docs/_images/probeviewer-01.png)

Visualizes the signal from a high-channel-count linear probe as a heatmap (**time** x **channels**). Can be configured to display RMS signal, spike rate, or power in different frequency bands.

## Installation

Probe Localizer is not in the Open Ephys GUI Plugin Installer: build it from source (see [Building from source](#building-from-source)). The standard Probe Viewer can still be installed with the Plugin Installer (**ctrl-P** or **⌘P** in the GUI).

**Updating from an earlier build of this fork**, which was still called Probe Viewer: delete the `probe-viewer` library that it installed (`probe-viewer.dll` and `probe-viewer.pdb` in the GUI's `plugins` folder on Windows; `probe-viewer.so` on Linux; `probe-viewer.bundle` on macOS), then install Probe Localizer. If the standard Probe Viewer was installed with the Plugin Installer and was overwritten by that build, reinstall it from the Plugin Installer. In saved signal chains, replace the old node with a Probe Localizer node.

## Usage

### Plugin Editor

`Displayed Stream` controls the currently selected stream to be viewed. The selected stream can be changed while acquisition is active.

### Visualizer Window

![probe-viewer-visualizer](https://open-ephys.github.io/gui-docs/_images/probeviewer-02.png)

#### Channel Browser

Used to select a region of the probe to view.

#### Display Options

  * **Render Mode** - RMS amplitude, Frequency Band Power, or Spike Rate.
  * **Colour Scheme** - Inferno, Plasma, Magma, Viridis, Jet 

## Real-time probe localization (experimental)

The plugin can estimate, while you record, which brain region each channel of a Neuropixels 1.0 probe is in. It uses the LFP and AP bands only (no spike sorting or spike detection) and starts from the planned trajectory of the insertion. Every 5 s snippet of AP + LFP data updates the estimate; the regions appear next to the channels in the Channel Browser, and the **Localization** tab of the visualizer shows the estimated track (solid) and the plan (dashed) on tilted coronal and sagittal atlas slices.

The method is the ephys-only localizer of the [IBL ephys atlas](https://github.com/int-brain-lab/ibleatools) (`ephysatlas.alignment.ephys_only`), restricted to its 27 LFP and AP features: the plugin computes the same features as the IBL Python pipeline (bad-channel detection, destriping, Cadzow-denoised bipolar LFP, aperiodic fits), aggregates the snippets as the atlas does, and searches the atlas for the trajectory whose predicted features best explain them, under a prior on how far real insertions end up from their plan. The predictions come from the IBL channel model [`int-brain-lab/ea-encoder-channel`](https://huggingface.co/int-brain-lab/ea-encoder-channel) (release 2026_W45).

**Requirements**

- A Neuropixels 1.0 probe (384 channels, bank 0) with its AP (30 kHz) and LFP (2.5 kHz) streams, from the Neuropixels plugin or a recording played back with the File Reader.
- The localizer bundle (~40 MB, the model's predictions on the atlas): download `probe-viewer-localizer-2026_W45.zip` from the [releases page](https://github.com/alonsaguy/probe-viewer/releases) and unzip it.
- The planned trajectory of the insertion, in one of these formats:
  - a [Pinpoint](https://pinpoint.allenneuraldynamics.org) v5 experiment file (the JSON Pinpoint exports), planned in the `qiu2018_mouse` or `allen_mouse` atlas; when it holds several probes, **Plan...** asks which one;
  - an `ephysatlas-plan/1` JSON file, made with `ephysatlas.realtime.plan` in ibleatools (`plan_from_trajectory` for IBL-convention coordinates: entry point, depth, theta, phi);
  - a text file with labelled entry AP, ML, DV (relative to bregma), insertion depth, theta and phi (µm or mm);
  - a text file with at least two `x y z` points of the track (IBL coordinates: ML, AP, DV from bregma; µm or mm), the deepest one being the tip.

**Usage**

1. In the plugin editor, click **Bundle...** and choose the unzipped bundle folder (or set the `PROBE_VIEWER_LOCALIZER_BUNDLE` environment variable to it).
2. Click **Plan...** and choose the planned trajectory file. For a Pinpoint experiment with several probes, pick the probe in the menu that opens (the one whose name matches the displayed stream, e.g. `Probe A` for `ProbeA-AP`, is ticked).
3. Select the probe's AP or LFP stream as the displayed stream, start acquisition and, once the probe is at its final depth, click **Localize**. Snippets are taken only after the click, so none from the insertion itself are used. The status line shows the snippets as they are collected and localized. If the probe moves afterwards, click **Reset** (which stops and forgets the snippets) and then **Localize** again.
4. To localize another probe, select its stream (and, for a Pinpoint experiment, its probe in **Plan...**) and click **Localize**: a different stream or plan starts a new localization, in a new folder, without the previous probe's snippets.

Processing a snippet takes about 12 s on a 16-core laptop (the status line shows the time of each one); snippets are taken back to back whenever the previous one is done, so the estimate updates every 15-20 s. It is about as good after the first snippet as after five minutes. The localization runs below normal priority on at most 8 threads (half the logical processors), so acquisition and the UI keep priority; to change the number of threads, set the environment variable `PROBE_VIEWER_LOCALIZER_THREADS` before starting the GUI (fewer threads: a lighter load and slower updates).

**Accuracy** on 196 held-out IBL insertions (features of the IBL release, compared with the histology-based alignment; medians over insertions):

| | channel distance to histology | Cosmos region accuracy | Beryl region accuracy |
|---|---|---|---|
| real-time localizer (27 features) | 536 µm | 0.74 | 0.35 |
| planned trajectory | 754 µm | 0.57 | 0.21 |

The estimate is closer to the histology than the plan for 76% of the insertions. On held-out test recordings the plugin's C++ features match those of the IBL Python pipeline (correlation ≥ 0.995 for every feature, the same bad channels).

**Reading the estimate**

After each update the status line shows, for example, `fit 0.79 (IBL 0.49-1.22), Beryl accuracy ~33%`. The **Localization** tab shows the same values in more detail.

- **Channel confidence** (the stripe next to each channel in the Channel Browser: red 0, white 0.5, blue 1) is the probability that the channel is in the region shown, at the displayed level (Beryl by default). It depends on how far the channel is from the region's boundaries compared with the localizer's typical error. It is computed from the share of 128 positions around the channel, spread over about 250 µm, that are in the same region. It was calibrated on 72,840 channels of the 195 held-out IBL insertions, and the calibration holds on them (cross-validated): of the channels given about 0.3, 0.5 or 0.7, about that share are in the right region. Only Beryl's highest values, around 0.8, are about 0.05 too high. Its cross-validated AUC is 0.78 for Cosmos regions and 0.71 for Beryl regions; the IBL Python localizer's own confidence model reaches 0.77 and 0.60.
- **Accuracy** is the mean confidence of the channels with a signal that are estimated inside the brain: the expected share of them in the right region. On a single insertion it is rough: on the held-out insertions it was typically 0.12 (Cosmos) to 0.15 (Beryl) away from the share actually found with histology.
- **fit** is how far the recorded features are from the atlas model's predictions at the estimated position: the mean squared whitened residual per feature, without the prior on the plan. Lower is better. On the held-out IBL insertions it is 0.49-1.22 (10th-90th percentile; median 0.76), and about the same at their histology positions (median 0.80). It is only weakly related to the error: the third of the insertions with the lowest fit (median 0.52) had a median error of 466 µm, Cosmos accuracy 0.77 and Beryl accuracy 0.43; the third with the highest fit (median 1.06) had 659 µm, 0.68 and 0.27. Read it mainly as a check that the recording looks like the IBL recordings the model was trained on. A fit well above ~1.3 (the 95th percentile) suggests noise, a different referencing or a different preparation, and a less reliable estimate. The **Localization** tab also shows the fit at the plan: if the estimate fits no better than the plan, the recording gives little information about the position.
- The **score** of earlier versions was the search objective, including the prior on the plan. It is rescaled at every update, so it cannot be compared between updates or recordings. It is still saved, but the fit replaces it.

**Saved estimates**

Every update is saved in a folder per localization session (from **Localize** to **Reset**, or to the switch to another probe): `<recording directory>/Probe Localizer/<date>_<time>_<probe>/`, where the recording directory is the one set in the GUI's record controls (it is read when **Localize** is clicked). The **Localization** tab shows the folder. It holds:

- `channels.csv`: the latest estimate, one row per channel from the top of the probe. Columns: channel and electrode index, depth from the tip, whether the channel has a signal, position in IBL coordinates (`x_um`, `y_um`, `z_um`: µm from bregma, x ML with right positive, y AP with anterior positive, z DV with up positive) and in Allen CCF coordinates (`ccf_ap_um`, `ccf_dv_um`, `ccf_ml_um`, as iblatlas `AllenAtlas.xyz2ccf`), the Cosmos and Beryl regions (Allen id, acronym) with their confidences, and the fit of the channel's depth bin.
- `localization.json`: a summary of the latest estimate: time, probe, streams, plan, bundle, snippets, fit (at the estimate and at the plan, with the held-out range), expected accuracy, the trajectory (top and deepest channels in both coordinate systems, angles, length, the depth-bin centres) and the score.
- `updates.csv`: one line per update (time, snippets, fit, expected accuracies, score, angles, top and deepest channel). It shows how the estimate settles.

The latest files are rewritten after each update. The last estimate before the probe is removed is the one to compare with histology.

**Limitations**

- Neuropixels 1.0 only, one probe at a time.
- The search starts from the plan: plans off by up to ~0.25 mm or 10° cost nothing, but a plan 1 mm or more off is only partly corrected.
- Pinpoint v5 plans in the `qiu2018_mouse` (MRI) atlas are mapped to the Allen CCF with the scaling of the IBL `MRITorontoAtlas` (ML 0.952, AP 1.031, DV 0.885 about bregma), an affine approximation of the MRI-to-CCF registration. The channels sit at the probe's contact positions (bank 0).
- For the two text formats the channels are placed along the planned track as given, with no Needles-frame correction; for IBL (Needles-convention) coordinates make the plan JSON with `plan_from_trajectory`.
- Validated on recordings played back from disk; it has not yet been tested during a live experiment.

A self-test checks the C++ localizer against the Python one on the example stored in the bundle, including the fit and the channel confidence: configure with `-DPROBE_VIEWER_BUILD_SELFTEST=ON` and run `probe-viewer-localizer-selftest <bundle folder>`. The same tool checks a plan file: `probe-viewer-localizer-selftest <bundle folder> --plan <file> ["Probe A"]` prints the regions of the planned channels, top of the probe first.

## Building from source

First, follow the instructions on [this page](https://open-ephys.github.io/gui-docs/Developer-Guide/Compiling-the-GUI.html) to build the Open Ephys GUI.

**Important:** This plugin is intended for use with the latest version of the GUI (0.6.0 and higher). The GUI should be compiled from the [`main`](https://github.com/open-ephys/plugin-gui/tree/main) branch, rather than the former `master` branch.

Then, clone this repository into a directory at the same level as the `plugin-GUI`, e.g.:
 
```
Code
├── plugin-GUI
│   ├── Build
│   ├── Source
│   └── ...
├── OEPlugins
│   └── probe-viewer   (this repository; any folder name works)
│       ├── Build
│       ├── Source
│       └── ...
```

### Windows

**Requirements:** [Visual Studio](https://visualstudio.microsoft.com/) and [CMake](https://cmake.org/install/)

From the `Build` directory, enter:

```bash
cmake -G "Visual Studio 17 2022" -A x64 ..
```

Next, launch Visual Studio and open the `OE_PLUGIN_probe-localizer.sln` file that was just created. Select the appropriate configuration (Debug/Release) and build the solution.

Selecting the `INSTALL` project and manually building it will copy the `.dll` and any other required files into the GUI's `plugins` directory. The next time you launch the GUI from Visual Studio, the Probe Localizer plugin should be available.


### Linux

**Requirements:** [CMake](https://cmake.org/install/)

From the `Build` directory, enter:

```bash
cmake -G "Unix Makefiles" ..
cd Debug
make -j
make install
```

This will build the plugin and copy the `.so` file into the GUI's `plugins` directory. The next time you launch the compiled version of the GUI, the Probe Localizer plugin should be available.


### macOS

**Requirements:** [Xcode](https://developer.apple.com/xcode/) and [CMake](https://cmake.org/install/)

From the `Build` directory, enter:

```bash
cmake -G "Xcode" ..
```

Next, launch Xcode and open the `OE_PLUGIN_probe-localizer.xcodeproj` file that now lives in the “Build” directory.

Running the `ALL_BUILD` scheme will compile the plugin; running the `INSTALL` scheme will install the `.bundle` file to `/Users/<username>/Library/Application Support/open-ephys/plugins-api`. The Probe Localizer plugin should be available the next time you launch the GUI from Xcode.