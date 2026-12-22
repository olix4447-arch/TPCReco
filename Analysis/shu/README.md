# shuAnalysis in TPCReco (devel_AK)

Two ports of the stand-alone `shuAnalysis` program (12C + alpha reconstruction:
2.8 sigma denoising + largest charge island, 2D line fits per U/V/W plane, 3D points
from the best pair of planes).

| | Version 1 | Version 2 |
|---|---|---|
| code | `Analysis/bin/shuAnalysis.cpp` (one file) | `Reconstruction/{include/TPCReco,src}/Shu*.{h,cpp}` (5 modules) |
| program | `shuAnalysis` (own event loop) | `tpcReco`, `tpcWebGUI`, `tpcGUI` with `--reconstruction.algorithm shu` |
| output | `BATCH_<outputName>`, TTree `tree` (unchanged) | `TrackTree_*.root`: `trackTree` (+ branch `shu`), `shuTree`, optional `TPCRecoData` |
| parameters | constants in the code (as the original) | JSON file `reconstruction.shuConfigFile` (defaults = original constants) |
| tpcWebGUI | no | yes (automatic reconstruction, develMode panels) |

Both versions give identical results for the same TRandom3 seed (checked entry by entry
on all branches of the original tree with a test bench, see the end).

## Version 1: `shuAnalysis` (minimal port)

The reconstruction code is the hand-cleaned file without any change. Modifications, all
tagged `[PORT-n]` in the source: includes of removed old modules (`EventGenerator.h`,
`SimEvent.h`, `EventSourceMC.h`) dropped and indirect ones added; `lowerst()` (does not
compile) replaced by the `min()` of the original code; a missing `;`;
`numberOfEntries()` -> `numberOfEvents()`; `setRemovePedestal(true)` -> `"remove": true`
in the pedestal block; nested config keys `input.dataFile` / `input.geometryFile` accepted;
options `--geometryFile` and `--seed`; usage check `argc<2`; exit code 0; in
`getMaxCharge_time()` the cloned histogram is detached from the ROOT directory before
`Clear()` renames it (the original crashed on the first event with ROOT 6.34).

```bash
shuAnalysis config.json --dataFile <4 GRAW files, comma separated> --singleAsadGrawFile 1 \
            --draw 0 --outputName E984_<run>_C0.root [--seed 12345]
# or for a list of chunks:
TPCRECO_BIN=<install>/bin Analysis/shu/run_shuAnalysis_v1.sh -r 20260812121341 -c 0,1,2,3 -C config.json -D <data dir>
```
`config.json`: the old flat format (`dataFile`, `geometryFile`, `pedestal{...}`) or a TPCReco
run config (`input.dataFile`, `input.geometryFile`; without a `pedestal` block the TPCReco
defaults 5/25/5/506 are used). Without `--seed` the seed is `time(NULL)` as in the original.

Version 1 does not work with tpcWebGUI: the GUI shows what the `TrackBuilder` of the event
source reconstructs; Version 1 has its own event loop and output, so this needs the
integration done in Version 2.

## Version 2: shuAnalysis reconstruction in the TrackBuilder

Modules (namespace `shu`):

1. `ShuDenoising` - applyThreshold (mean + 2.8 sigma of the time bins >= 11), islands
   (> 0.08 x maximum, 4-neighbour flood fill, largest kept), mask, charge / pixel counting.
2. `ShuTrack2D` - per plane: most separated pixels, maximum, far/near end, charge profile
   along far end -> maximum (45 bins, x1.5, smoothed) and its largest gradient (vertex
   candidate), line fit of the alpha side (`QEMS`), line end points, direction points at
   x = -10 / 44 mm, dithering by +- half a bin.
3. `ShuGeometry3D` - 3D points for the pairs UV, UW, VW (strip crossing + mean time),
   choice of the pair with the closest (z_V, z_A, z_C), swap if the carbon arm is longer.
4. `ShuPipeline` - pipeline of one event, conversion to `Track3D`, reprojection, drawing,
   output trees (`ShuTreeWriter`, `ShuTrackTreeBranch`, `ShuEventClock`).
5. `ShuConfig` - all constants, read from JSON (`resources/shuAnalysis_config.json`).

`TrackBuilder::reconstruct()` calls `reconstructShu()` when `reconstruction.algorithm` is
`shu`: rec hits = shu clean clusters, track = segment ALPHA (vertex -> alpha end) +
segment CARBON_12 (vertex -> carbon end); the TPCReco dE/dx fit of this 2-prong line
(vertex constrained to the shu vertex, geometry unchanged) gives `dEdxFitLoss`,
`dEdxFitSigma`; with a gain table: `chargeEnergy` and R = Q/(G_raw E_dep(shu ranges)).

```bash
tpcReco --meta.configJson Analysis/python/HIgS_2026_runs/2026-08-12T12-13-41.json \
        --input.dataFile <4 GRAW files> --reconstruction.algorithm shu \
        --reconstruction.shuConfigFile shuAnalysis_config.json [--output.recoTree true]
TPCRECO_BIN=<install>/bin Analysis/shu/run_shuAnalysis_v2.sh -r 20260812121341 -c 0,1,2,3 \
        -C Analysis/python/HIgS_2026_runs/2026-08-12T12-13-41.json -D <data dir>
tpcWebGUI --meta.configJson <run config> --reconstruction.algorithm shu \
          --reconstruction.shuConfigFile shuAnalysis_config_reproducible.json \
          --display.develMode true --display.recoMode false
```
`shuAnalysis_config_reproducible.json` (seed 12345, one seed per event) gives the same
picture each time an event is shown. The hit filters (`hitFilter.*`) and the deconvolution
switch do not act on the shu reconstruction; the pedestal block does (use the same as for
Version 1 to get the same results).

Output of `tpcReco`:
- `trackTree`, branch `track`: the standard leaves, from the shu track (eventType = 3);
  branch `shu`: eventIndex, skipped, isFlipped, selectedPair (0 UV, 1 UW, 2 VW),
  distanceUV/UW/VW, chi2pdof1/2, chi2pdofU/V/W, fitStatusU/V/W, chargeAlphaU/V/W,
  chargeCarbonU/V/W, totalNumberLitPixelsU/V/W, raw_max_charge, raw_total_charge,
  rawInput_max_charge, rawInput_total_charge, cluster_max_charge, cluster_total_charge,
  beamtrigger_65_5, deltaTimeSec.
- `shuTree` (name: `output.shuTreeName`): all branches of the original `tree`, same names
  and types, one entry per event (skipped events included), plus `cart_VW_Save`,
  `beamtrigger_65_5`, `rawInput_*`, `distanceUV/UW/VW`, `fitStatusU/V/W`.
- with `--display.develMode true`: a canvas `c_shu_run..._evt...` per event (the draw mode of
  the original) in `tpcReco_debug_histos.root`.

## Properties of the original kept on purpose

- `raw_max_charge`, `raw_total_charge` are computed after the denoising on the input
  histograms, which then hold the island masks (-1): `raw_total_charge` = -(number of island
  pixels). The values of the unprocessed projections are in the new `rawInput_*`.
- For a skipped event `cart_UV_Save`, `cart_UW_Save` and `selected` keep the values of the
  previous event; `trackFoundU/V/W` are always true.
- `findMinima` starts from `numeric_limits<double>::min()` (smallest positive double):
  only rising gradients are taken. `track2D.minimaGradientInit = "lowest"` gives the
  variant intended in the hand-cleaned file.
- The dithering draws its random numbers inside the arguments of `TVector2::Set(x, y)`;
  the order is chosen by the compiler, the same in both versions.

## Verification (test bench, without ROOT)

`mocktest/` (delivered separately): minimal ROOT classes (histogram algorithms taken from
the ROOT 6.34 sources), Version 1 compiled with its `mainloop()` unchanged and Version 2
(`ShuPipeline` + `ShuTreeWriter`), run on synthetic 12C + alpha events. Result: all 37
branches of the original tree identical (hex float comparison) for 250 events, including
skipped events, failed fits and isFlipped.
