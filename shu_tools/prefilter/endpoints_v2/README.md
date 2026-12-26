# endpoints_v2: prototyp nowych końców toru

Tylko test, nie wchodzi do analizy. Mapy i wyniki pośrednie są w katalogu tymczasowym podanym jako `S` w skryptach (zmień przed użyciem).

- `v2.py`: odjęcie wolnego ogona paska, próg na przesłuch, koniec toru = 12% krawędź ładunku wzdłuż lokalnej osi (zamiast najdalszego piksela)
- `cmp.py`, `dv.py`, `ev.py`: porównanie z prefilterem, tpcReco i shu na danych oraz z prawdą MC
- `tail.py`, `xt.py`: wolny ogon i ładunek poza torem w danych i w MC
