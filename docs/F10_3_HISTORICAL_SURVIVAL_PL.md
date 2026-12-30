# F10.3: przeżywalność odłamków historycznych

Narzędzie diagnostyczne, bez zmian silnika. Wymaga F10.1 i F10.2. Uruchamia
istniejące scenariusze Iridium/Cosmos i Fengyun, porównuje legacy oraz parental
(z pozostałościami w obu), dodatkowo klasyfikację interceptora Fengyun jako SC
zamiast RB. Obie klasyfikacje są hipotezami. Używa produkcyjnego enable_drag i
advance_drag, bez wtórnych kolizji. Porównuje oddzielne populacje rodziców.

```powershell
uv run python .\tools\validate_historical_survival.py --seeds 100
uv run python .\tools\validate_historical_survival.py --seeds 20 --f107 70 --output results/f10_3_low_flux.json
uv run python .\tools\validate_historical_survival.py --seeds 20 --f107 200 --output results/f10_3_high_flux.json
uv run pytest -q tests/test_historical_survival.py
```

Domyślny punkt końcowy: 2026-11-12 00:00 UTC, bliski epokom dostarczonych TLE,
nie identyczny dla każdego obiektu. Nominalna statyczna atmosfera albo stałe
F10.7 to uproszczenie, nie odtworzenie historycznej pogody kosmicznej. TLE
są katalogiem wykrytych obiektów, a nie pełną populacją >=10 cm. Brak modelu
detekcji, wtórnych zderzeń i nowych źródeł. Geometria zdarzeń jest idealizowana.

Raport podaje początkową liczbę fragmentów, liczbę po drag, utraty, proporcję do
TLE oraz odległości KS i Wassersteina. Percentyle 5/95 opisują rozrzut po seedach,
nie przedział ufności. Nie stroimy parametrów do liczby TLE. Nie traktować
porównania liczby jako dokładnego błędu fizycznego ani testu zaliczeniowego.
Sprawdzamy bilans liczebności oraz niezmienniki fragmentacji. Wyniki raportu
zawierają metadane źródeł i hash kodu oraz TLE, nie surowe TLE.
