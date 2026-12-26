# Prefiltr bez wierzchołka (`prefilter`)

Odszumianie jak w shuAnalysis i dwa najbardziej oddalone piksele w U, V, W. Bez szukania wierzchołka,
bez dopasowania linii, bez podziału na alfę i węgiel. Wyniki są łączone po `eventID` ze standardowym `tpcReco`.

## Uruchomienie (obraz ELITPC)

    cd ~/HIgS_analysis/shu_tools/prefilter
    ./run_prefilter.sh                              # run 20260820071526, chunk 1 (2042 zdarzenia), ok. 4 min
    ./run_prefilter.sh -r 20260824133303 -c 3 -j 4  # inny run i chunk (31 zdarzeń), 4 procesy
    ./run_prefilter.sh -n 100                       # tylko pierwsze 100 zdarzeń
    ./run_prefilter.sh -l                           # najmniejsze chunki z co najmniej 2000 zdarzeń (ok. 1 min)
    MIN=0 ./run_prefilter.sh -l                     # najmniejsze chunki w ogóle

Program kompiluje się sam przy pierwszym uruchomieniu. `tpcReco` nie jest liczone ponownie, gdy plik wyniku już
istnieje; `-R` wymusza powtórzenie (potrzebne po zmianie `-n`).

## Wszystkie runy i chunki razem

    ./run_all.sh      # wszystkie chunki z ~/HIgS_2026/E826_110, bez wykresów; ok. 7 h na 7 procesach
    ./merge_all.sh    # suma w jednym pliku i wykresy sumy; dopiero gdy wszystkie chunki są gotowe

`run_all.sh` pomija gotowe chunki, więc po przerwaniu wystarczy uruchomić go jeszcze raz.
Postęp: `shu_output/all_E826_110/run.log` (OK / FAIL dla każdego chunku; 77 chunków x 2 kroki).
Wynik w `shu_output/all_E826_110/`: `E826_110_all.root` (drzewa `prefilterTree`, `tpcrecoNoVertexTree`, `trackTree`,
`joined` z polami `run` i `chunk`), `histograms.root`, `histograms_lin.pdf`, `histograms_log.pdf`, `png/`, `summary.txt`.

Inne cięcia lub wybrane runy, bez ponownego liczenia: `./replot.sh -q ŁADUNEK -b BRZEG_MM -r RUN,RUN`.
Bez `tpcReco`, końce łączone z pomocą trzeciej płaszczyzny: `./prefilter_only.sh` (reguła w `third_plane.py`).
Pełny opis analizy: `~/HIgS_analysis/README_prefilter_8.26MeV.md`.

## Wyniki: `shu_output/runs_E826/<RUNID>/prefilter_C<chunk>/`

| Plik | Zawartość |
|---|---|
| `prefilter_C<chunk>.root` | `prefilterTree` oraz `tpcrecoNoVertexTree` |
| `tpcReco_standard_C<chunk>.root` | standardowe `tpcReco` (`trackTree`) |
| `joined.root` | drzewo `joined`: liczby z obu programów, jeden wpis na zdarzenie (`nv_*`, `tpc_*` = tpcReco) |
| `histograms.root` | wszystkie histogramy (TH1D, TH2D, TProfile) |
| `histograms_lin.pdf`, `png/lin/` | rysunki, liczba zdarzeń w skali liniowej |
| `histograms_log.pdf`, `png/log/` | te same rysunki w skali logarytmicznej |
| `summary.txt` | mediany i zgodność w przedziałach długości |

## Rysunki jak w prezentacji Shuanalysis985MeV_23.11.2026 (10-21)

Bez wierzchołka: zamiast alfy i jonu `endpoint 1` i `endpoint 2`, zamiast wierzchołka `middle` = środek odcinka między końcami.

| Rysunek | Slajdy | Zawartość |
|---|---|---|
| `10_cluster_charge` | 10-12 | ładunek klastra przed cięciem 300 000 ADC, odrzucone, po cięciu; 1D i względem maksimum |
| `13_XY_position` | 13, 14, 23 | XY końców i środka: bez cięć, po cięciu na ładunek, po cięciu na brzeg (oba końce >= 5 mm od brzegu) |
| `15_middle_position` | 15-19, 22 | nachylenie X-Y, średnie Y, Y z dopasowaniem super-Gaussa, X; wszystko dla środka toru |
| `20_position_XYZ` | 20 | X, Y, Z końców i środka; czerwona linia = próbka czasowa 25 |
| `21_deltaZ_length` | 21, zamiast 24 | ΔZ końców, długość, abs(cos θ) do wiązki względem długości |

- Środek toru **nie jest** wierzchołkiem: szerokość Y i nachylenie z rysunku 15 nie opisują wiązki.
- Numer końca nie oznacza cząstki: `endpoint 1` ma mniejszy czas (mniejsze Z).
- Cięcie 300 000 ADC pochodzi z prezentacji dla wyższej energii. Pominięte: slajdy 25-26 (stosunek Q, E_CM).

## Algorytm `prefilter` w tpcWebGUI i tpcReco

    ./webgui_start.sh                               # run 20260820071526, chunk 1, port 8086
    ./webgui_start.sh -r 20260824133303 -c 3 -p 8087
    ../05_webgui_stop.sh -p 8086

`--reconstruction.algorithm prefilter`; osobny build `~/HIgS_analysis/build_prefilter` ze źródeł
`~/HIgS_analysis/TPCReco_prefilter` (gałąź `prefilter_algorithm`, bez commita; zmiany: `tpcreco_prefilter_algorithm.patch`).
Tor to jeden odcinek od końca 1 do końca 2, typ nieokreślony; romb = środek toru. `tpcReco` z tego buildu zapisuje
końce w polach `xVtx...` (koniec 1) i `xAlphaEnd...` (koniec 2) drzewa `trackTree`: nazwy pól są wspólne dla
wszystkich algorytmów, to nie jest wierzchołek.

## `prefilterTree`

- `eventIndex`, `eventID`, `runId`, `skipped` (brak wyspy w co najmniej jednej płaszczyźnie)
- `selectedPair`, `distanceUV/UW/VW` [mm]: odległość czasów obu końców, lepsze z dwóch przyporządkowań;
  `distance.._otherPairing`: gorsze z nich (mała różnica = przyporządkowanie niepewne); `endsSwapped`
- `endpoint{1,2}{U,V,W}_{time,strip}`, `endpointDist2D_*`, `endpoint{1,2}_{x,y,z}` [mm]
- `endpointDist3D`, `avgEndpointDist` [mm]
- `thirdPlaneResidual` [mm] (dodatek): końce 3D zrzutowane na niewybraną płaszczyznę, średnia odległość od jej końców.
  Duża wartość = złe przyporządkowanie końców lub zły klaster
- `insideUVW` (dodatek): oba końce w obszarze czynnym (margines 5 mm)
- `clusterTotalCharge[U,V,W]`, `litPixels{U,V,W}`, `maxPixelCharge*`, `maxChargeTime`
- wektory, element na piksel: `pixelPlane` (0 = U, 1 = V, 2 = W), `pixelTime`, `pixelStrip`, `dx`, `dQ`, `dxdQ` = dx·dQ
- `sumDxDQ[_U,_V,_W]` = Σ dx·dQ [mm·ADC]; `sumDxDQ_norm*` = Σ dx·dQ / ładunek po filtracji [mm]

Brakująca wartość: -999.

## Sumy po pikselach zdarzenia (rysunki 03, 04, 04a, 04b)

- `dQdx` = Σ dQ·dx [ADC·mm], `dQdx2` = Σ dQ·dx² [ADC·mm²], `log10_dQexpdx` = log10 Σ dQ·exp(dx/1 mm)
  (logarytm, bo exp daje rozrzut wielu rzędów wielkości). `*_norm` = to samo podzielone przez Σ dQ.
- Na wykresach 2D oś Y sum bez logarytmu kończy się na 1,15 × 99. percentyl; reszta jest w binach overflow (liczba nad wykresem).
- Przy ponad 10 000 zdarzeń osie obejmują ok. 99,98% zdarzeń (sumy w 1D: 99,8%); reszta jest w binach under/overflow, a jej liczba
  jest podana na wykresie (`outside the axis`).
- Liczba binów: 135 w 1D, 68 x 68 w 2D (przy ponad 225 zdarzeniach).
- Osie 2D: długość = `endpointDist3D` [mm], energia = `clusterTotalCharge` [ADC], bez kalibracji na MeV.
- `sumDx2DQ`, `sumExpDxDQ` i ich `_norm` są liczone w `prefilter_compare.py` i zapisane w `joined.root`.

## Które wielkości tpcReco są bez wierzchołka

- `tpcrecoNoVertexTree` (`nv_*`): na pewno bez wierzchołka. Mapa ładunku surowa i z progiem, czysty klaster TPCReco
  oraz prosta 3D z **wyłączonym** dopasowaniem hipotezy dE/dx (`lineLength`, `lineCharge`, `lineMaxProjWidth`, ...).
- `trackTree` standardowego `tpcReco` (`tpc_*`): `length`, `charge`, `maxProjWidth` nie są pozycją wierzchołka, ale dla
  torów > 30 mm są liczone **po** dopasowaniu hipotezy dE/dx, więc pośrednio od niego zależą.
- Kierunki zapisane jako osie (|cos θ|, φ mod π), bo zwrot toru wymaga rozróżnienia alfy i węgla.
- `lineFitLoss`: TPCReco dodaje ok. 1000 za rzut bez trafień przy linii; takie zdarzenia nie wchodzą do histogramów
  tej wielkości (ich liczba jest w `summary.txt`).

## Uwagi techniczne

- Kod: `prefilter.cpp` używa funkcji `shu::processHistograms` i `shu::findMostSeparatedPixels` z biblioteki TPCReco.
  Skrypt nie zmienia źródeł TPCReco. Kompilacja z `-fno-access-control`, bo dopasowanie hipotezy można wyłączyć tylko
  polem prywatnym `TrackBuilder`.
- `PREFILTER_TPCRECO_LINE=0` pomija prostą TPCReco i jej klaster (szybciej, brak części porównań).

## Przeglądarka zdarzeń (WWW)

    ./web_start.sh                                  # run 20260820071526, chunk 1, port 8090
    ./web_start.sh -r 20260824133303 -c 3 -p 8091   # inne policzone wyniki, inny port
    ./web_start.sh -s -p 8090                       # zatrzymanie

Adres: jak dla tpcWebGUI, `.../user/<user>/proxy/8090/` (z ukośnikiem na końcu); `#<eventID>` na końcu otwiera zdarzenie.
Pokazuje gotowe wyniki prefiltru (klastry po odszumianiu), nie czyta GRAW. Po zmianie wyników trzeba ją uruchomić ponownie.
