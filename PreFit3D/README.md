# PreFit3D

3D reconstruction of the selected 16O + 12C events (ELITPC, HIgS 2026). One model of the whole event is fitted to the pixels of U, V and W together. The vertex, the direction, the energy and the reaction come from the same fit, and u + v + w = 0 holds for every point of the track.

## How it works

1. **Cleaning.** The base line of every time cell and the cross-talk are subtracted. The core of the track is the connected pixels above 7% of the strongest signal. The input files are not changed.
2. **Start.** Two axes: the ends of the pre-filter and the main axis of the charge. The fit uses only the region up to 13 mm from the pre-filter segment.
3. **Model.** 3D tracks from the kinematics of the reaction, dQ/dx from Geant4 energy-loss curves, diffusion, strips, strip saturation, AGET pulse.
4. **Fit.** Levenberg-Marquardt with a Huber cost, 14 free parameters for each reaction. The kink of the alpha track is tried at three places in the last stage. It stays only if it lowers the cost by more than `gate`.
5. **Choice.** Every event is fitted as 16O -> alpha + 12C, as 12C -> alpha + 8Be -> 3 alpha and as a single alpha. The reaction is the better of the first two. The single alpha gives only the indicator `alpha_score`.

## Free parameters: 14 or 18

The main version (final7) has 14: vertex (3), direction of the alpha (2), energy (1), second particle (2), drift distance (1), bend (2), kink and its place (3). The range scale and the gains of U, V, W stay at the calibration. With 18 (final6) these four are free too.

| | 14 (default) | 18 |
|---|---|---|
| Reconstruction | `bash uruchom.sh` | `bash uruchom.sh --18` |
| WebGUI | `bash webgui.sh` | `bash webgui.sh --18`, or `?par=18` at the end of the address |
| `scripts/fit.py` | `par=14` | `par=18` |

## Settings of this version (final7, 2026-12-28)

| Setting | Value | Where |
|---|---|---|
| core of the track | 7% of the maximum | `common.clean` |
| region around the pre-filter segment | 13 mm | `Fitter.box` |
| range scale, gains U V W | fixed; with 18 parameters 0.4% (sigma of the penalty) | `Fitter`, prior[0], prior[1] |
| ln of the width of the track (drift distance = 9.8 cm x width^2) | 0.5 | prior[2] |
| bend of the alpha track | 0.5 mm | prior[3] |
| angle between alpha and 12C (16O only) | 0.1 rad | prior[4] |
| kink of the alpha track | 0.4 x 1.5 = 0.6 mm | prior[5] |
| rounding of the kink (half width of the arc) | 0.2 of the track length, 0 = sharp | `kw` in `CAL0` |
| smallest gain of the cost that keeps the kink | 100 | `gate` |
| place of the kink | 0.6 +- 0.3 of the track, limits 0.15 and 0.92 | p[19] |
| Huber limit, model error | 3 sigma, 10% | huber, frac |
| detector constants | `CAL0` | `common.py` |

The settings are for the 8.26 MeV data (CO2, 110 mbar). Higher energies need an energy-loss table that covers the longer alpha tracks: above the end of the table the range is only extrapolated.

## Files

- `scripts/core.py`: model and fit (numba). `scripts/common.py`: cleaning, starting points, stages of the fit. `scripts/fit.py`: all events of a sample
- `uruchom.sh`: fit of the selected events and the table of results (`scripts/table.py`)
- `scripts/compare.py`, `evalfit.py`, `flip.py`, `flipcheck.py`, `offbeam.py`, `realcheck.py`, `realclass.py`: tests on MC and on data
- `scripts/methods1d.py`, `ml.py`, `old.py`, `old_*.sh`: the other methods used in the comparison
- `scripts/sheets.py`: sheets for the check by eye
- `webgui.sh`, `web/`, `scripts/webdata.py`, `scripts/badfits.py`: WebGUI with PreFit3D and the list "Bad fits"
- `src/bragg.cpp`: energy-loss curves from Geant4 files. `src/geom.cpp`: geometry of the strips

## Not in the repository

Data, event lists, results and the reports are not here. To run the programs you need, next to `scripts/`:

- `maps/SAMPLE/`: events as pixel maps
- `results/old_SAMPLE.npz`: ends of the pre-filter (`scripts/old.py`)
- `results/bragg_geant.txt`: energy-loss curves (`src/bragg.cpp`)
- `web/`: also `app.js`, `style.css` and `plotly.min.js` from `WebServerClient/web`, and `prefit3d_data.js` made by `scripts/webdata.py` (`prefit3d_data_18.js` with `par=18`)

Python: numpy, numba, scipy, matplotlib, uproot; scikit-learn only for `ml.py`.
