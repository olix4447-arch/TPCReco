# Szum elektroniki i przesłuch w MC (ELITPC / E985) — narzędzia `noise/`

Moduł MC `TPCNoiseSimulator` (łatka `noise_module.patch`) dodaje do zdigitalizowanego zdarzenia MC
szum elektroniki GET i przesłuch zmierzone na danych. Skrypty w tym katalogu wyznaczają profil szumu
z plików `.graw`, porównują modele i robią wykresy walidacyjne. Kod, komentarze i wyjścia skryptów są
po angielsku.

## Instalacja (raz)

```bash
cd /home/jovyan/HIgS_analysis/TPCReco_develAK
git apply /ścieżka/noise_module.patch          # moduł MonteCarlo/Modules/TPCNoiseSimulator
cd build && make -j4 install
cd /home/jovyan/HIgS_analysis/shu_tools/noise
./noise_setup.sh                               # kompiluje noise_dump_graw i noise_dump_mc, sprawdza Pythona i moduł
```

## Krok 1: profil szumu z danych

```bash
./noise_profile.sh -c 0 -n 500 -P clean_plus -q
```

* `-c` chunk przebiegu `RUNID` (albo `-f "pliki.graw"`), `-n` liczba zdarzeń, `-e` co które zdarzenie,
* `-P` profil rekonstrukcji z `reco_profiles.conf`, z którego brane są komórki pedestału i sygnału
  (`--pedestal.*`). **Profil szumu robimy z tymi samymi komórkami, co rekonstrukcja.**
* `-q` statystyki szumu tylko ze zdarzeń bez żadnego impulsu (zalecane, gdy w przebiegu są puste
  wyzwolenia); przesłuch i tak jest dopasowywany na wszystkich zdarzeniach.

Wynik: `OUTDIR/RUNID/noise/noise_profile_<RUNID>_C0_clean_plus.{root,json}` (+ `.dump.root` z surowymi
ramkami). Skrypt najpierw sprawdza, że przetwarzanie w Pythonie daje dokładnie to samo co TPCReco
(`max |Python - TPCReco|` rzędu 1e-13 ADC).

Co jest w profilu: σ, średnia, skośność, kurtoza każdego kanału, PSD 0–12.5 MHz, widma wzajemne
składowych koherentnych AGET, macierz korelacji, test wzorca SCA (lastCell), współczynniki przesłuchu
z błędami (jackknife), parametry modelu A, biblioteka bloków szumu (model C), poziom pedestału
surowego (saturacja 12 bit).

## Krok 2: MC z szumem

```bash
./noise_mc.sh -c ../mc/montecarlo_E984_2prong_O16.json -p ../../Analys984MeV/runs_E985/20260812121341/noise/noise_profile_20260812121341_C0_clean_plus.root \
              -m overlay -P clean_plus -n 1000 -j 4 -s 1000
./noise_mc.sh -c ../mc/montecarlo_E984_3prong_C12.json -p ...profile.root -m overlay -P clean_plus -n 1000 -j 4 -s 5000
```

Modele (`-m`): `overlay` (C, zalecany), `spectral` (B), `parametric` (A). Przełączniki (`-o`):

| klucz | znaczenie |
|---|---|
| `EnableThermalNoise` | szum niezależny w każdym kanale (termiczny / śrutowy przedwzmacniacza i SCA) |
| `EnableFPNNoise` | składowa koherentna AGET (reszta po odjęciu FPN, common mode) |
| `EnableCrosstalk` | przesłuch od sygnału (paski krzyżujące się, ten sam AGET, reszta) |
| `EnableSaturation` | saturacja 12-bitowego ADC |
| `NoiseScale`, `CrosstalkScale` | skale (np. do testów systematyki) |
| `OverlayMode` | `block`, `asad` (domyślnie), `event` — skąd brać bloki biblioteki |

Pliki MC z szumem mają ~3 MB/zdarzenie (każdy pasek i każda komórka czasowa są wypełnione, jak w danych).
Rekonstrukcja bez zmian: `../mc/mc_reconstruct.sh -i "plik.root" -P standard,shu`.
Uwaga: opcje `--pedestal.*` tpcReco nie działają na plikach MC — pedestał zdarzenia nakłada moduł
(stąd `-P` przy `noise_mc.sh`).

## Krok 3: walidacja

```bash
./noise_validate.sh -d ...profile.dump.root -m "MC_bez_szumu.root" -M "MC_z_szumem_overlay.root" -P clean_plus
```

Wykresy (`validation.pdf`): rozkład amplitud poza sygnałem, σ kanału vs długość paska, PSD,
autokorelacja, macierz korelacji AsAd 0, przykładowe projekcje 2D, próg shu (mean+2.8σ), liczba binów nad
progiem, największa wyspa, liczba pikseli filtru standardowego (35/2/5 i 100/1/3), ładunek zdarzenia
(do strojenia `MeVToChargeScale`: w `validation.json` jest `suggested_MeVToChargeScale_factor`),
przesłuch na paskach krzyżujących się z paskami z sygnałem.

## Porównanie modeli (opcjonalnie)

```bash
./noise_benchmark.sh -d ...profile.dump.root -m "MC_2p_bez_szumu.root MC_3p_bez_szumu.root" -x "--min-ped 10 --max-ped 35"
```

Dwukrotna walidacja krzyżowa (profil z zdarzeń parzystych, test na nieparzystych i odwrotnie):
tabele w `benchmark.md`.

## Pliki

| plik | rola |
|---|---|
| `noise_dump_graw.cpp` | surowe ramki GRAW (68 kanałów z FPN, 512 komórek, lastCell) → ROOT |
| `noise_dump_mc.cpp` | PEventTPC z plików MC → ten sam układ kanałów (do porównań) |
| `noise_extract.py` | analiza: statystyki, widma, korelacje, przesłuch, biblioteka → profil ROOT/JSON |
| `noise_models.py` | referencyjna implementacja modeli A/B/C w Pythonie (ta sama co w C++) |
| `noisemetrics.py` | metryki szumu i emulacja progów shu / filtru standardowego |
| `noise_benchmark.py` | porównanie modeli z danymi |
| `noise_validate.py` | wykresy data vs MC bez szumu vs MC z szumem |
| `noise_*.sh` | skrypty uruchomieniowe (ustawienia z `../shu_settings.sh`) |
