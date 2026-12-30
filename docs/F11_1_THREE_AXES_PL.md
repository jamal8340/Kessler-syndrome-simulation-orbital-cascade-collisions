# F11.1 — trzy osie walidacji

Narzędzie diagnostyczne, bez zmian produkcyjnego silnika. Wymaga F10.1 i F10.3,
zalecane F10.2. Rozdziela liczbę fragmentów, ewolucję populacji i zbieżność CUBE.

## Dane historyczne

NASA Orbital Debris Quarterly News 20(1–2), 2016, s. 6, tabela 1:
https://www.orbitaldebris.jsc.nasa.gov/quarterly-news/pdfs/odqnv20i1-2.pdf

Stan odłamków na orbicie 4.01.2016: Iridium 33 — 364, Cosmos 2251 — 1141,
Fengyun-1C — 2880. Stan z listopada 2026 pobierany z istniejących lokalnych
plików TLE. Stosunek liczebności katalogów nie jest dokładnym przeżyciem kohorty:
wykrywanie, katalogowanie i zakres epok różnią się. Użyto nominalnej atmosfery
lub stałego F10.7, nie rzeczywistej historii pogody kosmicznej. Brak wtórnych
kolizji. Próg 7,5 cm to analiza czułości, nie kalibracja detektora ani rekomendacja
zmiany progu produkcyjnego. Raport zapisuje także efektywny próg po ograniczeniu
liczby fragmentów. Dla małych progów koszt propagacji może znacznie wzrosnąć.

## CUBE

Pierwszy test: 100 jednorodnie losowych pozycji w obszarze 40 km, dwie grupy
50 obiektów o przeciwnych prędkościach. Zewnętrzny wzór oczekiwanej intensywności
`2500 * v_rel * pi * (2*r/1000)^2 * dt / 40^3`. Porównanie niezależne od rozmiaru
komórki. To test numeryczny intensywności, nie pełna walidacja fizyczna CUBE.

Drugi test: pełny katalog z lokalnego pliku, po wyłączeniu obiektów z początkowym
perygeum <=150 km. Próbki czasowe stratyfikowane, te same chwile dla 5/10/20 km;
wspólne względne losowe przesunięcie siatki. Populacja zamrożona (bez narodzin,
kolizji, awarii i historii oporu; propagacja z oryginalnymi elementami/ndot).
Raportowana średnia intensywność w przeliczeniu na rok nie jest prognozą liczby
kolizji ani wynikiem walidacji empirycznej. Raportuje się też nasycenie dla kroku
1 dnia. Unikanie 90% wyłącznie dla par kontrolowanych jest analizą czułości,
nie zweryfikowaną efektywnością manewrów. Odchylenie standardowe średniej próbek
jest opisowe (nie gwarantuje niezależności czasowej). Nie wybierać siatki na
podstawie oczekiwanej liczby kolizji; sprawdzić zbieżność i wpływ próbkowania.

## Uruchomienie

```powershell
uv run pytest -q tests/test_three_axes.py
uv run python .\tools\validate_three_axes.py --part historical --seeds 20 --output results/f11_1_historical.json
uv run python .\tools\validate_three_axes.py --part cube --samples 720 --output results/f11_1_cube.json
uv run pytest -q
```

Wymaga lokalnego pełnego katalogu (domyślnie data/local/full_catalogue/catalogue_full.json).
Następne kroki: rzeczywisty F10.7/Ap, niezależna weryfikacja częstości kolizji
w porównywalnej populacji, osobne kategorie zdarzeń i kalibracja unikania.
Nie należy publikować surowych danych katalogowych bez sprawdzenia licencji.
