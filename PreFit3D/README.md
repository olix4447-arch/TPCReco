# PreFit3D

3D reconstruction of the selected 16O + 12C events (ELITPC, HIgS 2026). One model of the whole event is fitted to the pixels of U, V and W together. The vertex, the direction, the energy and the reaction come from the same fit, and u + v + w = 0 holds for every point of the track.

## How it works

1. **Cleaning.** The base line of every time cell and the cross-talk are subtracted. The core of the track is the connected pixels above 7% of the strongest signal. The input files are not changed.
2. **Start.** Two axes: the ends of the pre-filter and the main axis of the charge. The fit uses only the region up to 13 mm from the pre-filter segment.
3. **Model.** 3D tracks from the kinematics of the reaction, dQ/dx from Geant4 energy-loss curves, diffusion, strips, strip saturation, AGET pulse.
4. **Fit.** Levenberg-Marquardt with a Huber cost, 14 free parameters for each reaction. The kink of the alpha track is tried at three places in the last stage. It stays only if it lowers the cost by more than `gate`.
5. **Choice.** Every event is fitted as 16O -> alpha + 12C, as 12C -> alpha + 8Be -> 3 alpha and as a single alpha. The reaction is the better of the first two. The single alpha gives only the indicator `alpha_score` = (cost of the single alpha - cost of the chosen reaction) / 100 and the flag `alpha_like` (1 = `alpha_score` below 0.5, looks like a single alpha). Both are columns of the table, so histograms of `alpha_score` against any other column can be made. No event is removed: suspicious events stay in the table with their flags (`alpha_like`, `long_drift`, `vertex_in_beam`).

## Free parameters

"Freedom" is the penalty in the fit: sigma of the allowed change from the starting value. "Free" = no penalty, only the pixels decide.

### Main version (final7): 14 parameters

| No. | Parameter | What it describes | Start | Freedom |
|---|---|---|---|---|
| 1-3 | vertex x, y, z | place of the reaction | centre of the charge | free |
| 4-5 | direction of the alpha, 2 angles | where the alpha goes | ends of the pre-filter, axis of the charge | free |
| 6 | energy of the reaction | lengths of all arms and their charge | total charge and track length | free |
| 7-8 | second particle, 2 angles | 16O: angle of the 12C against the alpha; 12C: direction of the 8Be decay | 16O: opposite to the alpha; 12C: three directions | 16O: 0.1 rad (6 degrees); 12C: free |
| 9 | width of the track | diffusion, gives the drift distance = 9.8 cm x width^2 | 1 = width of a track from the beam (9.8 cm) | 0.5 in ln(width), 1 sigma = 3.6 to 27 cm |
| 10-11 | bend of the alpha track, 2 directions | many small scatterings: a smooth arc | 0 mm | 0.5 mm at the end of the track, in each direction |
| 12-13 | kink of the alpha track, 2 directions | one stronger scattering | 0 mm | 0.4 mm at the end of the track, in each direction |
| 14 | place of the kink | 0 = vertex, 1 = end of the alpha | 0.35, 0.6 and 0.8 are tried | 0.3, limits 0.15 and 0.92 |

All 14 belong to one event and one reaction. The single-alpha test uses 12 of them (no second particle).

Parameter 9 is not needed for the vertex and the ends of tracks from the beam: with the width fixed at 1 they stay practically the same. It is kept because it recognises tracks that started far from the readout (column `long_drift`, more than 14 cm). With the fixed width their pixels are described badly.

It can be switched off with `--no-drift`, see "Parts that can be switched off".

Where it comes from: the drifting electrons make a random walk, so sigma^2 grows linearly with the drift distance L and the width as its square root. The MC tuned to the data gives sigma = 0.29 mm x sqrt(L [cm]) across the drift, 0.22 mm x sqrt(L [cm]) along it, and a constant part of 0.47 mm across. 9.8 cm is the distance from the beam to the GEM: the beam runs in the middle of the 19.6 cm long drift cage. Simplification: across the drift the fit scales the whole width, also the constant part. `drift_cm` is therefore an estimate, too small for far tracks: about 17.5 cm instead of 19.6 cm at the cathode.

### Additional 4 parameters of the version with 18 (final6)

They describe the detector, not the event. In the main version they stay at the calibration.

| No. | Parameter | What it describes | Start | Freedom |
|---|---|---|---|---|
| 15 | range scale | all tracks longer or shorter than in the energy-loss table (pressure, curves) | 0% | 0.4% |
| 16-18 | gains of U, V, W | charge scale of each plane | calibration | 0.4% each |

How to choose the version:

| | 14 (default) | 18 |
|---|---|---|
| Reconstruction | `bash uruchom.sh` | `bash uruchom.sh --18` |
| WebGUI | `bash webgui.sh` | `bash webgui.sh --18`, or `?par=18` at the end of the address |
| `scripts/fit.py` | `par=14` | `par=18` |

### Parts that can be switched off

**In the normal analysis nothing is switched off.** The flags are only for tests, for example to show what a part of the model does. Without flags the result is exactly the main version.

| Part of the model | Parameters | Flag of `uruchom.sh` | `fit.py` | Without it the model assumes | REAL DATA: other reaction (of 1 487) | MC v4: error of the alpha end, 16O / 12C (mm) |
|---|---|---|---|---|---|---|
| everything on (main version) | 14 | no flag | | | | 0.71 / 0.67 |
| width of the track (drift distance) | 1 | `--no-drift` | `width=0` | width as for the beam (drift 9.8 cm) | 6 | 0.72 / 0.67 |
| bend of the alpha track | 2 | `--no-bend` | `bend=0` | no smooth arc, the kink stays | 8 | 0.79 / 0.76 |
| kink of the alpha track and its place | 3 | `--no-kink` | `kink=0` | no kink, the smooth arc stays | 7 | 1.09 / 1.05 |
| angle between alpha and 12C (16O only) | 2 | `--no-angle` | `angle=0` | 12C exactly opposite to the alpha (centre of mass) | 5 | 0.72 / 0.67 |
| bend and kink together | 5 | `--no-bend --no-kink` | `bend=0 kink=0` | the alpha track is straight | 26 | 1.49 / 1.49 |
| all four parts | 8 (12C: 6) | all four flags | `width=0 bend=0 kink=0 angle=0` | only the vertex, the directions and the energy | 67 | 1.59 / 1.47 |
| range scale and gains of U, V, W | 4 | already off, `--18` switches them on | `par=18` | the calibration | 3 (14 against 18) | 0.70 / 0.66 with `--18` |

The error is the median distance to the true end, for MC v4 events completely inside the detector: 268 16O and 264 12C.

**Cannot be switched off:** vertex (3), direction of the alpha (2), energy (1), and for 12C the direction of the 8Be decay (2). Without them there is no event to fit.

- The flags can be combined, also with `--18`. The results go to separate files, for example `wyniki/PreFit3D_strict_nobend_nokink.csv` and `.root`.
- With `--no-drift` the column `drift_cm` is empty (nan) and `long_drift` is -1.
- `alpha_score` and `alpha_like` have a meaning only in the complete model: without some parts the number of marked events in the 16O class changes a lot.
- The WebGUI always shows the complete model.

## Other settings (constant for all events)

| Setting | Value | Where |
|---|---|---|
| core of the track | 7% of the maximum | `common.clean` |
| region around the pre-filter segment | 13 mm | `Fitter.box` |
| rounding of the kink (half width of the arc) | 0.2 of the track length, 0 = sharp | `kw` in `CAL0` |
| smallest gain of the cost that keeps the kink | 100 | `gate` |
| Huber limit: a pixel further from the model than this counts linearly, not squared (foreign tracks, sparks) | 3 sigma | `huber` |
| model error: added to the noise of every pixel | 10% of the model charge | `frac` |
| penalties of the parameters above | see "Freedom" | `prior` in `Fitter` |
| detector constants | `CAL0` | `common.py` |

The settings are for the 8.26 MeV data (CO2, 110 mbar). Higher energies need `--tmax=4.5` (largest reaction energy of the fit in MeV, 3.2 without the flag). Above 3.2 the program reads `results/bragg_wide.txt`, an energy-loss table that covers the longer alpha tracks.

## Output for TPCReco: `-track3D`

```
bash uruchom.sh -track3D
```

(`-Track3D` works too.) The normal results stay the same. One more file is written, `wyniki/PreFit3D_strict_Track3D.root`, with the tree `TPCRecoData` (branches `RecoEvent` = `Track3D` and `EventInfo`), the same as from `tpcReco --output.recoTree`. The programs of the TPCReco analysis read it, for example:

```
recoEventsAnalysis --input.geometryFile GEOMETRY.dat --input.dataFile wyniki/PreFit3D_strict_Track3D.root \
    --beamParameters.energy 8.26 --conditions.pressure 110.9 --conditions.temperature 297.11
```

A finished table is converted without a new fit: `bash scripts/track3d.sh TABLE.root OUT.root`.

- Needed: ROOT and a compiled TPCReco. The source is this repository, the compiled libraries are looked for in `build/` and `install/`. Other places: variables `TPCRECO_SOURCE`, `TPCRECO_BUILD` (folder with `lib/`), `TPCRECO_GEOMETRY` (geometry file, default 110 mbar).
- 16O = two segments (alpha, 12C), 12C = three alphas. Every segment is a straight line from the vertex to the end of the track.
- `Track3D` has no place for the energy, the flags, the bend and the kink: they are only in the normal table, join the events by `run` and `run_event`. Suspicious events (`alpha_like`, `long_drift`) are in the file too. Hits, charge profile and time stamp are empty.
- `recoEventsAnalysis` applies its own cuts (beam, border, lengths) and calculates the energy from the length and its own range table, so its energy differs from PreFit3D. `phi` has the opposite sign to `phi_deg`.

## Files

- `scripts/core.py`: model and fit (numba). `scripts/common.py`: cleaning, starting points, stages of the fit. `scripts/fit.py`: all events of a sample
- `uruchom.sh`: fit of the selected events and the table of results (`scripts/table.py`)
- `scripts/track3d.sh`, `track3d.C`: table of results -> file with `Track3D` for TPCReco
- `scripts/compare.py`, `evalfit.py`, `flip.py`, `flipcheck.py`, `offbeam.py`, `realcheck.py`, `realclass.py`: tests on MC and on data
- `scripts/sheets.py`: sheets for the check by eye
- `other_methods/`: not part of PreFit3D, only for the comparison. `old.py` collects the results of the pre-filter, shu and tpcReco (`old_prefilter.sh` and `old_algorithms.sh` run them on the MC), `methods1d.py` = simpler methods on the charge profile, `ml.py` = neural network
- `webgui.sh`, `web/`, `scripts/webdata.py`, `scripts/badfits.py`: WebGUI with PreFit3D and the list "Bad fits"
- `src/bragg.cpp`: energy-loss curves from Geant4 files. `src/geom.cpp`: geometry of the strips

## Not in the repository

Data, event lists, results and the reports are not here. To run the programs you need, next to `scripts/`:

- `maps/SAMPLE/`: events as pixel maps
- `results/old_SAMPLE.npz`: ends of the pre-filter, the starting point of the fit (`other_methods/old.py`)
- `results/bragg_geant.txt`: energy-loss curves (`src/bragg.cpp`); `results/bragg_wide.txt` the same up to higher energies, only for `--tmax`
- `web/`: also `app.js`, `style.css` and `plotly.min.js` from `WebServerClient/web`, and `prefit3d_data.js` made by `scripts/webdata.py` (`prefit3d_data_18.js` with `par=18`)

Python: numpy, numba, scipy, matplotlib, uproot; scikit-learn only for `ml.py`.
