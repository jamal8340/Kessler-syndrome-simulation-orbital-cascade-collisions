# V3: konfiguracja i uruchomienie dziewięciu badań

## Konfiguracja (`--v3`, scenariusz `catalogue_full_v3.json`)

| Element | V1 | V2 (`--v2`) | V3 (`--v3`) |
|---|---|---|---|
| A/M nieznanego rodzica | jak dotąd | `parental_v2` | `parental_v2` |
| Limit prędkości odłamków | wspólny dla chmury | wspólny | **na fragment** |
| Atmosfera | nierotująca, Ap związane z F10.7 | jak V1 | **obracająca się, Ap z prognozy MSFC** |
| A/M katalogu z dopasowania spadku | z pliku | z pliku | **przeliczone przy wczytaniu** |
| Modele delta-v i A/M z kalibracji | wyłączone | wyłączone | wyłączone |

Przeliczenie A/M: `A/M × (da/dt starej atmosfery / da/dt nowej)` w epoce katalogu, tylko dla obiektów z `decay_fit` w `param_source`. Plik katalogu nie jest zmieniany. Mnożnik zależy od inklinacji: ok. 1,14 (0°), 1,08 (53°), 0,98 (98°). Ponownie nie stosuje się filtra zakresu z importu.

## Przygotowanie (PowerShell, katalog projektu)

```powershell
$env:PATH = "C:\msys64\mingw64\bin;$env:PATH"
uv sync --frozen
g++ -std=c++17 -O3 -ffp-contract=off -shared -static src/kessler_sim/fast_drag.cpp -o src/kessler_sim/_fast_drag.dll
uv run --frozen python -m pytest -q
```

## Próba na pełnym katalogu (najpierw to)

```powershell
uv run --frozen python -c "from kessler_sim import load_scenario; print(load_scenario('catalogue_full_v3').load_report.am_refit)"
uv run --frozen python -m kessler_sim.study --v3 --fast --cases closed impact --seeds 1 --years 1 --workers 1 --out results/nine_v3_smoke
```

Pierwsze polecenie wypisuje liczbę przeliczonych obiektów i mnożniki (min/mediana/max).

## Pełne badania V3 (17 wariantów × 10 ziaren × 100 lat)

```powershell
uv run --frozen python -m kessler_sim.study --v3 --fast --years 100 --seeds 1-10 --workers 2
uv run --frozen python tools/validate_nine.py --v3 --seeds 10 --fast
uv run --frozen python tools/validate_study.py --v3 --samples 720
uv run --frozen python tools/analyse_nine.py --v3 --seeds 10
```

Wyniki: `results/nine_v3/`. Przerwane obliczenia wznawia to samo polecenie. Suma czasów 170 przebiegów V1 to ok. 3,8 h; czas V3 na pełnym katalogu nie był mierzony.

## V2 (nie ma jeszcze pełnego zestawu)

```powershell
uv run --frozen python -m kessler_sim.study --v2 --fast --years 100 --seeds 1-10 --workers 2
uv run --frozen python tools/validate_nine.py --v2 --seeds 10 --fast
uv run --frozen python tools/validate_study.py --v2 --samples 720
uv run --frozen python tools/analyse_nine.py --v2 --seeds 10
```

## Wznawianie po przerwaniu

- `study`: powtórz to samo polecenie. Gotowe przebiegi w `runs/` są pomijane; przerwane liczą się od nowa.
- Do końca badań nie edytuj plików w `src/` ani katalogu i nie zmieniaj `--years` ani `--fast`, bo narzędzie odmówi wznowienia. Commit nie przeszkadza.
- `validate_nine.py` zapisuje wynik dopiero po całej części; po przerwaniu można powtórzyć samą część: `--part historical` albo `--part solar`.
- `validate_study.py` i `analyse_nine.py` powtarza się w całości.

## Kontrola, że V1 da się porównać

```powershell
uv run --frozen python -m kessler_sim.study --fast --cases closed impact --seeds 1 --years 1 --workers 1 --out results/nine_v1_check
uv run --frozen python tools/compare_versions.py results/nine results/nine_v1_check --out results/compare_v1_check --subset
(Import-Csv results/compare_v1_check/comparison.csv | ForEach-Object { [math]::Abs([double]$_.difference) } | Measure-Object -Maximum).Maximum
```

Oczekiwane `0`. Inna wartość oznacza, że obecny kod nie odtwarza `results/nine` i V1 trzeba policzyć od nowa do nowego katalogu.

## Porównanie

```powershell
uv run --frozen python tools/compare_versions.py results/nine results/nine_v2 results/nine_v3 --out results/compare_v3
```

`comparison.csv`: średnie i różnice parami (to samo badanie, ziarno i rok) z przedziałem t 95%. Pierwszy katalog jest odniesieniem. Narzędzie odmawia porównania, gdy badania użyły różnych plików katalogu. Bez V2 wystarczy pominąć `results/nine_v2`. Istniejące `results/nine` (V1) zostają bez zmian; nie dopisuj do nich przebiegów.

## Ograniczenia

- V3 nie jest zwalidowaną poprawą: progi kalibracji delta-v i A/M nie zostały spełnione, test Microsat-R nie był uruchomiony.
- Wnioski zależne od wyników (zdania o chmurach Iridium/Cosmos i teście TLE) raport liczy z danych danego wariantu; opisy założeń scenariuszy są wspólne dla V1–V3.
- Zmiana drag i A/M działa w `study`, `study_replay` i narzędziach dziewięciu badań. Inne programy włączające opór dla `catalogue_full_v3` muszą przekazać `sim.drag_options`.
