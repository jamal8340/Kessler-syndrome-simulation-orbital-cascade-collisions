# F9.9.5.3 — eksperymentalne domykanie masy

Narzędzie nie zmienia silnika ani domyślnego modelu. Dla katastroficznego
zderzenia porównuje 1, 2 i 4 duże fragmenty na rodzica (reprezentatywne Lc=1 m).
Masa 1 mm–10 cm jest oczekiwaną wartością analityczną, z rozkładami A/M z F9.9.5.1.
Liczba fragmentów 10 cm–1 m wynika z różnicy skumulowanych liczebności SBM;
przydział do rodziców jest proporcjonalny probabilistycznie do ich mas.

Jeżeli cały wylosowany zestaw średnich fragmentów przekracza pozostały budżet,
losowany jest ponownie (maksymalnie 32 razy domyślnie). Brak rozwiązania jest
raportowany, nie maskowany. To warunkuje rozkład i może wprowadzić bias.
Pozostałą masę rozdzielamy proporcjonalnie do wylosowanych mas dużych
fragmentów, co zmienia ich A/M. Raport mierzy tę zmianę w log10(A/M).
Zmiana powyżej 1 dex oznacza zmianę A/M o ponad czynnik 10, nie formalny
próg fizycznej dopuszczalności. Liczba dużych fragmentów nie jest kalibrowana.
Nie modelujemy materiału poniżej 1 mm, geometrii rodzica, prędkości ani orbit.
Kolizje niekatastroficzne i nieznane typy rodziców pozostają poza prototypem.
Nie należy wdrażać go produkcyjnie tylko na podstawie zamknięcia masy.

Źródło motywacji: P. Krisko, Proper Implementation of the 1998 NASA Breakup
Model, ODQN 15(4), 2011, s. 5. Nie jest to dokładna implementacja EVOLVE.
https://www.orbitaldebris.jsc.nasa.gov/newsletter/pdfs/odqnv15i4.pdf#page=5

```powershell
uv run python .\tools\prototype_mass_closure.py --seeds 500
uv run pytest -q tests/test_mass_closure_prototype.py
```
