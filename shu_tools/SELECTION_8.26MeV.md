# 8.26 MeV: selection of 16O + 12C, work with the selected events, shu check, corrected MC

Scripts only. Data, event lists, results and plots are not in this repository.

| Folder | What it does |
|---|---|
| `prefilter/final_islands.py`, `final_islands_plots.py`, `final_islands_lists.py` | loose and strict cut on the measured charge and the total length, dividing lines between 16O + 12C and 17O + 18O |
| `prefilter/two_options.py`, `loose_strict.py` | comparison of the cuts, event lists |
| `prefilter/graw_tables.py`, `select_graw.py`, `selected_tables.py` | one GRAW file and one ROOT table per selected set |
| `selected_events/` | `rozdziel.py` splits a selected GRAW file into the 4 AsAd files, `wybrane.sh` reconstructs a set, `webgui.sh` opens it in tpcWebGUI with a switch between tpcReco, shu and prefilter (`config/algorytmy.json`) |
| `shu_check/` | shu with its original constants on the selected events and on the MC, comparison of track lengths and other parameters: prefilter, shu, tpcReco |
| `mc/e826/` | MC of 8.26 MeV; the parameters `stripQs`, `stripPower`, `stripMode`, `gainU/V/W` of `make_configs.py` switch on the strip saturation of `TPCNoiseSimulator` (see `MonteCarlo/Modules/README.md`) |

Notes:

- The paths are those of our server: the scripts expect the layout `HIgS_analysis/{shu_tools, analiza_wybrane, shuanalys/skrypty, shu_output, build_*}`. `selected_events/` belongs in `analiza_wybrane/`, `shu_check/` in `shuanalys/skrypty/`.
- `final_islands*.py`, `two_options.py` and `loose_strict.py` need two input files (`CACHE.pkl`, `STRIP.json`) made by scripts that are not published; `analiza_mc.sh` uses one of these scripts too.
- Charge is always the measured one; the saturation is put into the MC, the data are not corrected.
