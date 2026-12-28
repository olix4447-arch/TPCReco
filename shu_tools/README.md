# shu_tools – rekonstrukcja standard / shu / hybrid i tpcWebGUI na serwerze JupyterLab

Skrypty dla TPCReco `devel_AK` z patchami:
1. `shuAnalysis_port_devel_AK.patch` (moduły shu, wersja 2 w `TrackBuilder`),
2. `shuAnalysis_fix_webgui_crash.patch` (awaria tpcWebGUI z shu),
3. `hybrid_algorithm.patch` (algorytm `hybrid`).

Wersja 1 (`shuAnalysis`) nie jest już używana; jej skrypty usunięto.

Selekcja 8,26 MeV, praca na wybranych eventach i poprawione MC: `SELECTION_8.26MeV.md`.

## Algorytmy (`--reconstruction.algorithm`)

| algorytm | wierzchołek | ramiona α i C |
|---|---|---|
| `standard` | fit dE/dx TPCReco wzdłuż jednej prostej | jedna prosta (ramiona współliniowe) |
| `shu` | gradient ładunku wzdłuż toru (shu) | dwa niezależne fity 2D shu na płaszczyznę + najlepsza para płaszczyzn |
| `hybrid` | z `standard` (początek segmentu ALPHA fitu 2-prong) | shu, fity 2D startują od rzutu wierzchołka TPCReco |

`hybrid`: gdy TPCReco nie dopasuje hipotezy 2-prong (np. tor < 30 mm), używany jest wierzchołek shu.
Gałąź `shu` w `trackTree` i `shuTree` mają nowe zmienne `vertexSource` (1 = wierzchołek TPCReco,
0 = shu) i `tpcrecoVertex(X,Y,Z)`. Parametry w pliku JSON shu (`resources/shuAnalysis_config*.json`):

```json
"hybrid": { "vertex3D": "tpcreco", "seed2DFits": true }
```

* `vertex3D`: `tpcreco` = wierzchołek 3D wprost z TPCReco; `shu` = wierzchołek 3D z fitów 2D shu
  zasianych wierzchołkiem TPCReco.
* `seed2DFits`: `false` = fity 2D jak w shu, z TPCReco brany tylko wierzchołek 3D.

Opcje `--pedestal.*`, `--hitFilter.*`, `--reconstruction.cleanCluster*`, `dEdx*` działają w `hybrid`
na krok wyznaczania wierzchołka (rekonstrukcja standard).

## Instalacja

```bash
export LD_LIBRARY_PATH="/home/jovyan/.local/lib"
cd /home/jovyan/HIgS_analysis/TPCReco_develAK
git apply hybrid_algorithm.patch          # po wcześniejszych patchach
cd build && make -j5 install               # bez cmake: brak nowych plików
cd /home/jovyan/HIgS_analysis && rm -rf shu_tools && tar xzf shu_tools.tar.gz && cd shu_tools
./00_check.sh

```

## Skrypty

| skrypt | co robi |
|---|---|
| `00_check.sh` | programy, biblioteki, kod shu/hybrid w kompilacji, profile, pliki GRAW, proxy |
| `02_run_v2.sh` | tpcReco wsadowo: `-P profil[,profil]` albo `-a standard\|shu\|hybrid`, `-c` chunki, `-n` liczba zdarzeń, `-t` drzewo `TPCRecoData` |
| `04_webgui_start.sh` | tpcWebGUI w tle (`-P` profile, kilka naraz na różnych portach), `-L` lista profili |
| `05_webgui_stop.sh` | zatrzymanie GUI (`-p port`, bez opcji: wszystkie) |
| `06_diagnose_webgui.sh` | diagnostyka awarii GUI (gdb + warianty), raport do jednego pliku |
| `reco_profiles.conf` | profile: `NAZWA PORT [opcje TPCReco]` |

```bash
./02_run_v2.sh -c 0,1,2,3 -P standard,shu,hybrid     # trzy algorytmy na wszystkich chunkach
./04_webgui_start.sh -P standard,shu,hybrid           # porty 8081, 8080, 8084
```

Długi przebieg w tle: `nohup ./02_run_v2.sh -c 0,1,2,3 -P standard,shu,hybrid > run.log 2>&1 &`.

## Monte Carlo (`mc/`)

Pełny opis: dokument „Symulacje Monte Carlo w TPCReco”. W skrócie (z katalogu `mc/`):

```bash
./mc_setup.sh                                               # odpowiedź pasków dla 110 mbar / 1470 V (raz)
./mc_generate.sh -c montecarlo_E984_2prong_O16.json -n 500 -j 10 -s 1000
./mc_generate.sh -c montecarlo_E984_3prong_C12.json -n 500 -j 10 -s 2000
./mc_reconstruct.sh -i "../../Analys984MeV/mc/MC_E984/montecarlo_E984_2prong_O16/*.root" -P standard,clean_plus,shu,hybrid
```

Seed: `RandomSeed` musi stać w węźle `EventGenerator` (tak jest teraz w `montecarlo_E984_*.json` i w
`mc_generate.sh`). Wcześniej stał poziom wyżej i był ignorowany — każda generacja miała inne zdarzenia.
Teraz ten sam `-s` daje te same zdarzenia, także z szumem (próbki do porównań parami).

### MC dla 8,26 MeV, 110 mbar (`mc/e826/`)

- aktualna próbka: `shu_output/mc/E826_110_20k_tuned` (prefilter 2,6 sigma, zmienna `NSIG`)
- `run_mc.sh -n 10000 -j 8 -v full -k "O16 O17 O18 3prong dots" -o KATALOG`: generacja i prefilter; parametry w `make_configs.py` (słownik `P`, zmiana przez `-p "KEY=VALUE"`)
- `analyse_mc.sh -v full -k "..." -o KATALOG`: te same cięcia i wykresy co dla danych, dodatkowo folder `all` = próbki razem (kolumna `run`: 16, 17, 18, 3 = 3prong, 1 = kropki)
- `endpoint_check.py`: skuteczność wyboru endpointów 1 i 2 względem prawdy MC
- `../../report/make_summary_pdf.py`: PDF z porównaniem z danymi
- wymaga `build_merge_geant` (źródła `TPCReco_merge_AK`, `-DBUILD_GEANT_MODULE=ON`)

## Dane bez wiązki (`no_beam/`)

Prefilter, tpcReco z `merge_AK` i shu na danych bez wiązki. Kolejność poleceń: `README_prefilter_8.26MeV.md`, rozdział 6.

## Szum elektroniki i przesłuch w MC (`noise/`)

Moduł MC `TPCNoiseSimulator` (łatka `noise_module.patch`) i skrypty: profil szumu z plików `.graw`
(`noise_profile.sh`), MC z szumem (`noise_mc.sh`), walidacja (`noise_validate.sh`), porównanie modeli
(`noise_benchmark.sh`), wpływ na rekonstrukcję (`noise_reco_impact.py`). Opis: `noise/README.md`.

## Wyniki (`OUTDIR/runs_<ENERGIA>/<RUNID>/`)

```
v2/E985_<run>_C<n>_<profil>.root     trackTree (gałąź track, dla shu/hybrid też gałąź shu), shuTree
v2/E985_<run>_C<n>_shuV2.root        -a shu bez profilu (standard / hybrid: _standard / _hybrid)
logs/                                logi każdego przebiegu
tpcreco_config_<run>.json            konfiguracja TPCReco zrobiona z pliku runu
shuAnalysis_config_seed12345.json    parametry shu/hybrid użyte wsadowo
OUTDIR/tpcWebGUI/<RUNID>_<profil>_p<port>/   log GUI, command.txt, plik TPCReco_*.root z przycisku "▶ & Save"
```

## tpcWebGUI w JupyterLab (bez X11)

GUI działa na `127.0.0.1:<port>` i otwierasz je przez jupyter-server-proxy:
`https://<serwer>/user/<użytkownik>/proxy/<port>/` (ukośnik na końcu jest konieczny).
Parametry shu/hybrid w GUI: `shuAnalysis_config_reproducible.json` (ziarno na zdarzenie).

## Pliki `HIgS_2026_runs/*.json` to nie konfiguracje tpcReco

Zawierają metadane logbooka (`run.*`), na których `tpcReco` i `tpcWebGUI` się zatrzymują
(`node 'run.beam_on' of unknown type`). Skrypty robią z nich oczyszczoną konfigurację.

## Gdy coś nie działa

| objaw | przyczyna / naprawa |
|---|---|
| `libtensorflow.so: cannot open shared object file` | skrypty dodają `$TENSORFLOW_ROOT/lib`; przy ręcznym uruchamianiu zrób to samo |
| `00_check`: ERROR przy allowedOptions | `~/.tpcreco/config/allowedOptions.json` jest stary: `make install` w `build` |
| `00_check`: WARN "no hybrid algorithm" | `hybrid_algorithm.patch` nie nałożony albo brak `make install` |
| `undefined reference to shu::…` | po `git apply` pierwszego patcha brak `cmake ..` |
| `port … in use` | `./05_webgui_stop.sh -p <port>` albo `-p 8090` |
| GUI bez wykresów, 404 | adres bez ukośnika na końcu |

## Porównanie standard / shu: cztery GUI naraz (`07_webgui_compare.sh`)

| port | dane | algorytm |
|---|---|---|
| 8080 | prawdziwe (run 20260812121341, chunk 0) | standard |
| 8081 | prawdziwe | shu |
| 8082 | MC (`montecarlo_E986_110mbar_mixed`, 44% 16O + 56% 12C) | standard |
| 8083 | MC | shu |

Wspólna konfiguracja: 9.86 MeV, 110 mbar (`-e`, `-p` zmieniają; logbook tego runu: 9.84 MeV, 111 mbar).
Pary różnią się tylko opcją `reconstruction.algorithm`. Logi: `shu_output/tpcWebGUI/webgui_compare/<nazwa>_p<port>/`.

```bash
# obraz ELITPC (Ubuntu, /opt/root): od razu
./07_webgui_compare.sh
# obraz AlmaLinux 9 (bez ROOT-a): środowisko LCG z CVMFS i osobny build ~/HIgS_analysis/build_lcg
# (shu_settings.sh ładuje je teraz automatycznie, gdy w obrazie nie ma ROOT-a; pierwszy raz może trwać kilka minut)
./build_lcg.sh             # tylko po zmianie źródeł
./07_webgui_compare.sh
# stop
for p in 8080 8081 8082 8083; do ./05_webgui_stop.sh -p $p; done
```

Próbka MC: `cd mc && ./mc_generate.sh -c montecarlo_E986_110mbar_mixed.json -n 100 -s 2000`.

## Scalony kod (`devel_OM_merge_AK`)
Źródła: `~/HIgS_analysis/TPCReco_merge_AK`, build: `~/HIgS_analysis/build_merge_geant` (obraz Ubuntu, z Geant4). Własny `HOME` chroni
`~/.tpcreco/config/allowedOptions.json` używany przez starszy build. Uruchamianie skryptów:
```bash
export HOME=/home/jovyan/HIgS_analysis/build_merge_geant/home TPCRECO_SRC=/home/jovyan/HIgS_analysis/TPCReco_merge_AK TPCRECO_BUILD=/home/jovyan/HIgS_analysis/build_merge_geant
./02_run_v2.sh -c 0 -a shu
```
`mcRunController` został usunięty z devel_AK; `mc_generate.sh` używa wtedy `makeMCTrackTree`.

## Background: rozkłady XY i Z, GUI po cięciach, angielskie podpisy

- `no_beam/positions_like_slides.py`: rozkłady XY i Z w stylu prezentacji 9,85 MeV (`Background_rozklady_XY_Z.pdf`).
- `no_beam/make_selected_lists.py`: listy zdarzeń po cięciach na ładunek, brzeg i Z: po 25. binie czasu i co najmniej 2 mm przed końcem okna czasu (bez Y i X wierzchołka), po jednej na warunki dryfu.
- `no_beam/webgui_selected.sh [PORT]`: jedno GUI (shu, domyślnie port 8080) z tymi listami. Stop: `05_webgui_stop.sh -p PORT`.
- `report/labels_en.py`, `labels_en.json`: tłumaczą podpisy na wykresach na angielski przy zapisie. Tekst stron zostaje polski. Nowy polski podpis trzeba dopisać do `labels_en.json`.
