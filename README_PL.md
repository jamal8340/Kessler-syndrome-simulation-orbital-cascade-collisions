# Kessler Syndrome Simulation – backend

Symulacja zderzeń obiektów na orbicie okołoziemskiej: jak dwa obiekty rozpadają się na fragmenty, co z nich zostaje, dokąd lecą odłamki i jak chmura odłamków rozprzestrzenia się w czasie. Wykorzystuje prawdziwy katalog ok. 18 500 śledzonych satelitów i odłamków (dane CelesTrak) oraz standardowy model rozpadu NASA.

To repozytorium to **backend**: cała fizyka działa tutaj. Wizualizacja 3D to projekt Unity `KesslerSimulation` (patrz jego `README_PL.md`), który łączy się z serwerem tego backendu. Bez Unity z backendu można korzystać z wiersza poleceń.

## Możliwości

- Pokazuje, gdzie znajduje się każdy obiekt z katalogu w dowolnej chwili, w przód i wstecz w czasie.
- Znajduje pary obiektów, które miną się blisko siebie.
- Zderza dowolne dwa obiekty; powstałe fragmenty stają się nowymi obiektami na własnych orbitach (dwie chmury odłamków, po jednej na rodzica); fragmenty, które od razu wpadłyby w atmosferę, są usuwane.
- Cofanie i odtwarzanie: przed zderzeniem pierwotne obiekty wracają; ponowne odtworzenie daje te same fragmenty.
- Odtwarza dwa prawdziwe zdarzenia: zderzenie Iridium 33 × Cosmos 2251 (2009) i test broni antysatelitarnej na Fengyun‑1C (2007), oraz porównuje symulowane odłamki z prawdziwymi.
- Liczy długie statystyczne kaskady zderzeń z oporem atmosfery oraz ich serie dla wielu seedów i parametrów (unikanie kolizji, awarie satelitów, aktywność Słońca, syntetyczne zderzenie) z tabelami wyników i wykresami.
- Udostępnia to wszystko na żywo wizualizacji w Unity.

## Wymagania i instalacja

- [uv](https://docs.astral.sh/uv/) – przy pierwszym `uv run` samo instaluje właściwą wersję Pythona (3.14) i wszystkie zależności.
- Dane potrzebne do działania są w repozytorium (`data/`).

```bash
uv sync          # opcjonalnie: instaluje wszystko z góry
```

Wszystkie poniższe polecenia uruchamia się w folderze tego repozytorium.

## Długoterminowy opór atmosferyczny (F1, eksperymentalny)

Opcjonalny model oporu uśrednionego po orbicie zachowuje historię orbit i momenty re-entry. Nie jest włączony w istniejącym serwerze live; przeznaczono go dla przyszłego trybu wsadowego kaskady. Uruchom dwa fragmenty referencyjne lub pełny katalog bez kolizji:

```bash
uv run python -m kessler_sim.drag_demo --years 50
uv run python -m kessler_sim.drag_demo --scenario catalogue --years 10
uv run python -m kessler_sim.drag_demo --scenario catalogue --years 10 --no-stationkeeping
uv run pytest tests/test_drag.py tests/test_stationkeeping.py -q
```

Domyślnie sterowane satelity (nieuszkodzone, aktywne, z napędem) idealnie kompensują opór (stała półoś wielka i mimośród); odłamki, śmieci, pozostałości po kolizjach i satelity bez napędu pozostają pasywne. Użyj `--no-stationkeeping` do porównania z pierwotnym modelem pasywnym. To założenie bezterminowego działania, a nie model rzeczywistych czasów misji.

Domyślna atmosfera to statyczna tabela dla umiarkowanej aktywności Słońca. Między minimum a maksimum aktywności gęstość na 500–800 km zmienia się 30–45 razy, dlatego w przebiegach wieloletnich dodaj `--solar-cycle nominal` (prognoza cyklu słonecznego NASA z atmosferą NRLMSIS 2.1; `low` / `high` dla przedziału niepewności) albo stałe `--f107 70…250`. Te same flagi działają w `kessler_sim.cascade` i `kessler_sim.drag_preview`:

```bash
uv run python -m kessler_sim.drag_demo --years 50 --solar-cycle nominal
```

Założenia, API Pythona i ograniczenia opisano w `docs/ATMOSPHERIC_DRAG.md`, a porównanie z SGP4, NRLMSIS 2.1 i obserwowanym hamowaniem orbit w `docs/ORBIT_VALIDATION.md`.

### Podgląd F1 w Unity

Zamiast zwykłego serwera uruchom osobny tryb odtwarzania:

```bash
uv run python -m kessler_sim.drag_preview --scenario reference --years 1
uv run python -m kessler_sim.drag_preview --scenario catalogue --years 10
uv run python -m kessler_sim.drag_preview --scenario catalogue --years 10 --no-stationkeeping
```

Każde polecenie to osobny przebieg; zatrzymaj poprzedni serwer przez Ctrl+C. Backend oblicza historię z góry, a Unity ją odtwarza. Przewijanie jest bezpieczne w obrębie horyzontu (do 50 lat). Tryb jest tylko do odczytu: nowe zderzenia i screening są wyłączone. `reference` pokazuje dwa odłamki na 400 i 800 km; istniejące scenariusze z kolizjami włączają opór od ostatniego zaplanowanego zderzenia. Zwykły serwer nadal używa dotychczasowej fizyki; oba serwery obsługują opcjonalną diagnostykę orbitalną.

W F1-QA.2 zaznacz obiekt w dowolnym serwerze na żywo, aby zobaczyć średnie elipsy, propagowany tor na 1/3/6 okresów orbitalnych i próbkowaną historię. Podgląd drag dodatkowo pokazuje długoterminową prognozę wysokości oraz punkt pod obiektem w chwili usunięcia przez model. Nie jest to prognoza upadku. Zobacz `docs/ATMOSPHERIC_DRAG.md`.

## Szybki start z Unity

```bash
uv run python -m kessler_sim.server --play --speed 600
```

Następnie otwórz projekt Unity i naciśnij Play (patrz `README_PL.md` w Unity). Gdy serwer jest gotowy, wypisuje `listening on ws://127.0.0.1:8765`; prowadzi jedną symulację wspólną dla wszystkich podłączonych. Zatrzymuje go Ctrl+C; aby zmienić scenariusz albo zacząć od nowa, uruchom go ponownie.

### Opcje serwera

| Opcja | Domyślnie | Znaczenie |
|---|---|---|
| `--scenario NAZWA` | `catalogue` | Który scenariusz wczytać (patrz niżej) |
| `--play` | wyłączone | Start z uruchomionym zegarem |
| `--speed S` | 60 | Sekundy symulacji na sekundę rzeczywistą |
| `--port P` | 8765 | Port, z którym łączy się Unity |
| `--host H` | 127.0.0.1 | Adres sieciowy, na którym serwer nasłuchuje |
| `--rate R` | 20 | Liczba aktualizacji pozycji na sekundę wysyłanych do Unity |

## Scenariusze

| Scenariusz | Co pokazuje |
|---|---|
| `catalogue` | Wszystkie 18 548 obiektów katalogu w chwili z zestawu danych (2026‑11‑12 22:50 UTC); bez zderzeń – pole do własnych zderzeń |
| `closest_approach_breakup` | Pełny katalog; najbliższa para przelatująca w ciągu pierwszych 10 minut zderza się (obecnie STARLINK‑6135 × SIGI, ok. 766 fragmentów) |
| `iridium_cosmos_2009` | Odtworzenie zderzenia Iridium 33 i Cosmos 2251 z 2009 r. (tylko te dwa satelity i ich odłamki); zderzenie w t = 600 s |
| `fengyun_1c_2007` | Odtworzenie testu broni antysatelitarnej z 2007 r.: pocisk przechwytujący wznosi się z Ziemi i niszczy satelitę meteorologicznego Fengyun‑1C; zderzenie w t = 600 s |

`uv run python -m kessler_sim.demo scenarios` wypisuje ich listę. Scenariusze historyczne używają wyidealizowanych orbit z prawdziwymi nachyleniami, wysokościami i geometrią zderzenia; patrz `docs/VALIDATION.md`.

## Korzystanie bez Unity

**Demo** – co wydarzyło się w scenariuszu i jak rozprzestrzenia się chmura odłamków:
```bash
uv run python -m kessler_sim.demo run iridium_cosmos_2009 --times 0,10m,1h,1d,30d --plot
uv run python -m kessler_sim.demo approaches --duration 10m --top 10     # bliskie przeloty w katalogu
```
`--plot` zapisuje wykres w `results/figures/cloud_<scenariusz>.png`.

**Klient testowy** – sprawdza działający serwer bez Unity (w drugim terminalu):
```bash
uv run python -m kessler_sim.client info     # co serwer wysyła po połączeniu
uv run python -m kessler_sim.client watch    # 5 s działania i liczba aktualizacji
uv run python -m kessler_sim.client demo     # najbliższy przelot -> zderzenie -> skok przed i po
```

**Walidacja** – porównuje symulowane odłamki obu zdarzeń historycznych z prawdziwymi odłamkami, które są dziś nadal na orbicie:
```bash
uv run python -m kessler_sim.validation                              # oba zdarzenia
uv run python -m kessler_sim.validation --scenario fengyun_1c_2007   # jedno z nich
```
Zapisuje wykresy w `results/figures/validation_*.png` i tabele w `results/validation_*.json` / `.md`. Wyniki i ich interpretacja są w `docs/VALIDATION.md`.

## Aktualizacja danych

Katalog to zdjęcie pobrane z CelesTrak (obecnie 2026‑11‑12). Aby użyć nowszych danych, wykonaj kolejno:

| Krok | Polecenie | Wynik |
|---|---|---|
| 1. Pobranie | `uv run python src/data_pipeline/TLE_data_download.py` | Aktywne satelity i cztery grupy odłamków w `data/raw/tle/` (wymaga internetu) |
| 2. Sprawdzenie | `uv run python src/data_pipeline/validate_tle.py` | Raport w `data/metadata/tle_validation_report.json` / `_details.csv` |
| 3. Przetworzenie | `uv run python src/data_pipeline/process_TLE_to_json.py --epoch 2026-11-12T22:50:04+00:00` | Wspólny zestaw danych `data/processed/satellites_state.json` z podsumowaniem; chwila zestawu danych (epoka) to podany czas albo bieżąca chwila, jeśli pominie się `--epoch` |
| 4. Zdjęcie dla Unity | `uv run python src/data_pipeline/export_to_unity.py` | Kopiuje zestaw danych do projektu Unity na potrzeby trybu offline (jeśli poprzedni plik się różni, trafia do kopii w `KesslerSimulation/DatasetBackups/`) |

Następnie uruchom serwer ponownie. Ponowne wykonanie kroku 3 z tym samym `--epoch` odtwarza dokładnie ten sam zestaw danych.

## Testy

```bash
uv run pytest        # ok. 280 testów, ok. 30 s
```
Jeden test jest oznaczony jako oczekiwana porażka: dokumentuje znane ograniczenie modelu rozpadu (rzadkie słabe zderzenia).

## Dokładność i ograniczenia

- Pozycje zgadzają się z modelem SGP4 z dokładnością ok. 10 km na niskiej orbicie przez kilka dni i ok. 12 km po 30 dniach powyżej 600 km (znacznie gorzej dla kilku bardzo wydłużonych orbit dalekiego kosmosu, które są poza zakresem projektu). Niższe orbity rozchodzą się szybciej przez opór atmosfery; długie przebiegi używają modelu oporu. Szczegóły w `docs/ORBIT_VALIDATION.md`.
- Opór: domyślna statyczna atmosfera odpowiada umiarkowanej aktywności Słońca; z `--solar-cycle nominal` (prognoza NASA, NRLMSIS 2.1) model odtwarza obserwowane hamowanie ISS i teleskopu Hubble'a z dokładnością 6 %. Szczegóły w `docs/ORBIT_VALIDATION.md`.
- W interaktywnym serwerze zderzenia zachodzą tylko na żądanie. Osobny moduł batch F2 losuje statystyczne zderzenia przy rzeczywistych rozmiarach; zapis pełnej historii kaskady do odtworzenia nie jest jeszcze zaimplementowany.
- Masy, rozmiary i stosunek powierzchni do masy (A/M) obiektów katalogu pochodzą z tabeli typów obiektów (generacje Starlinków, OneWeb, Kuiper, CubeSaty, stacje itd.), a dla odłamków z rozkładu rozmiarów modelu rozpadu i obserwowanego hamowania orbity każdego obiektu; ok. 3500 satelitów bez konkretnego typu ma ogólne oszacowanie. Katalog zawiera tylko aktywne satelity i cztery chmury odłamków: brak nieaktywnych satelitów, członów rakiet i pozostałych odłamków. Szczegóły w `docs/PHYSICAL_PARAMETERS.md`.
- W porównaniu z prawdziwymi odłamkami z 2009 i 2007 r.: płaszczyzny orbit się zgadzają, ale odrzuty fragmentów są za silne (chmury rozchodzą się szerzej niż w rzeczywistości), fragmenty nie podlegają oporowi atmosfery, a test na Fengyun‑1C daje za mało fragmentów. Szczegóły w `docs/VALIDATION.md`.

## Starsze narzędzia

Te skrypty z wcześniejszych etapów projektu nadal działają; dwa pierwsze zastępuje pakiet `kessler_sim` opisany wyżej:

| Skrypt | Status |
|---|---|
| `src/collision_detection/close_approach.py` (10-minutowe wyszukiwanie bliskich przelotów, zapisuje `data/processed/close_approaches.json`) | zastąpiony przez `kessler_sim.demo approaches` i panel bliskich przelotów w Unity |
| `src/collision_physics/run_breakups.py` (statystyki rozpadu dla bliskich przelotów) | zastąpiony przez zderzenia w `kessler_sim` (demo, serwer, Unity) |
| `src/orbital_mechanics/orbital_elements.py` (elementy orbitalne i wykres wysokość/nachylenie `results/figures/orbital_population_map.png`) | nie zastąpiony – nadal jedyny wykres przeglądowy całej populacji |

## Dalsza dokumentacja

| Dokument | Zawartość |
|---|---|
| `docs/SIMULATION_ENGINE.md` | Jak działa silnik symulacji, jego model i dokładność |
| `docs/VALIDATION.md` | Porównanie z prawdziwymi odłamkami zdarzeń z 2009 i 2007 r. |
| `docs/PHYSICAL_PARAMETERS.md` | Masy, rozmiary i A/M obiektów katalogu: typy obiektów, źródła, odłamki, kontrole |
| `docs/ORBIT_VALIDATION.md` | Propagacja orbit a SGP4, atmosfera a NRLMSIS 2.1, opcja aktywności Słońca, obserwowane hamowanie |
| `docs/EXPERIMENTS.md` | Serie przebiegów dla wielu seedów i parametrów (presety E1–E5), awarie satelitów, tabele wyników i wykresy |
| `../KesslerSimulation/README_PL.md` | Wizualizacja w Unity: sterowanie, panele, obserwacja zderzeń |
| `docs/UNITY_AUDIT_EN.md.old`, `docs/UNITY_AUDIT_PL.md.old` | Nieaktualne: przegląd starego prototypu Unity sprzed podłączenia do tego backendu |

Wersja angielska tego pliku to `README.md`.

### Eksperymentalne próbkowanie kolizji F2 (Cube Method)

```sh
uv run python -m kessler_sim.cascade --scenario catalogue --years 0.1 --seed 1 --output results/f2-smoke.json
```

Osobny moduł batch łączy opór atmosferyczny i probabilistyczne kolizje z rzeczywistymi promieniami. Domyślnie: kostki 10 km, jedna losowa próbka na dobę symulacji, losowo przesuwana siatka i jednodniowe wykluczenie świeżych odłamków tego samego zdarzenia. Postęp trafia na stderr; opcjonalny raport JSON zawiera statystyki, szereg czasowy i podsumowania statystycznych zdarzeń. `--help` opisuje opcje badania wrażliwości i miękkie limity populacji. Zobacz [metodę, parametry i ograniczenia](docs/CUBE_METHOD.md). Zapis kompletnego przebiegu do odtworzenia i jego wizualizacja w Unity to F3/F5 — jeszcze niezaimplementowane.

### Odtwarzanie kaskady (F3)

`uv run python -m kessler_sim.cascade --years 0.1 --seed 1 --replay --pause-at-events`
oblicza przebieg, a następnie udostępnia go w Unity. Dodaj `--initial-impact`,
aby rozpocząć od kontrolowanego hipotetycznego zderzenia. Zobacz
[opis odtwarzania kaskady](docs/CASCADE_REPLAY.md): parametry, generacje,
limity wydajności i ograniczenia modelu.

### Interaktywny wybór trybu

`uv run python -m kessler_sim.launcher` uruchamia menu kaskady, kolizji
początkowej, próby kontrolnej, oporu i istniejących scenariuszy. Zatrzymaj
poprzedni serwer; Ctrl+C podczas odtwarzania wraca do menu. Domyślna redukcja
ryzyka aktywnych par w CLI kaskady wynosi eksperymentalne 90%; parametr
`--active-pair-avoidance 0` odtwarza wcześniejsze ustawienia.

### Serie eksperymentów

`uv run python -m kessler_sim.ensemble --experiment e3 --seeds 1-10 --workers 4`
uruchamia serię symulacji kaskady (tu: awaryjność satelitów 0–100% rocznie, po 10
seedów, 10 lat) i zapisuje `results/experiments/<nazwa>/runs.csv` (wiersz na
przebieg), `summary.csv` (średnia i 95% przedział ufności dla każdego ustawienia) oraz
wykresy. `--vary NAZWA=W1,W2` buduje własną siatkę dowolnej opcji kaskady;
`--failure-rate` to roczne prawdopodobieństwo, że satelita traci kontrolę (koniec
utrzymywania orbity i unikania). Presety E1–E5, metryki i czas obliczeń:
[eksperymenty](docs/EXPERIMENTS.md).
