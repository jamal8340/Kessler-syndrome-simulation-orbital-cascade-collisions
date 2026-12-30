# Jak uruchomić badania i sprawdzić wyniki

Bazą jest gałąź `feature/full-orbital-catalogue`, commit `3ac6a63fb81d73b081876157851ad574cd5e69e1`. Zestaw zawiera kompletne pliki względem tej wersji. Nie trzeba instalować wcześniejszych paczek zmian. Projekt Unity pozostaje bez zmian.

## 1. Pierwsze otwarcie

Otwórz `results/check/WALIDACJA.html` w przeglądarce. Plik działa lokalnie. Ograniczenia i interpretację opisuje [raport](WALIDACJA_WIELOLETNIA_PL.md). Do samej kontroli liczb w tabelach wystarcza standardowy Python. Polecenie ponownie zapisze podsumowanie `verification.json`.

```bash
python tools/cohort_audit.py results/check
```

## 2. Instalacja u siebie

Przed kopiowaniem wykonaj `git status --short` oraz `git rev-parse HEAD`. Jeżeli masz późniejsze zmiany w tych samych plikach, porównaj je przed nadpisaniem. Wypakuj archiwum do osobnego katalogu i skopiuj jego zawartość do głównego katalogu backendu obok `pyproject.toml`, razem z ukrytym plikiem `.gitignore`. Użyj świeżej kopii projektu, jeśli chcesz zachować możliwość dokładnego odtworzenia dawnych sesji.

Wszystkie dalsze komendy uruchamia się z głównego katalogu backendu. Użyłem Pythona 3.14 oraz kompilatora C++17 pod Linuksem. W Windows można użyć WSL. Zależności są już w `uv.lock`.

```bash
uv sync --frozen
uv run --frozen python -m kessler_sim.fast_drag
uv run --frozen python -m pytest -q
git status --short
```

Biblioteka natywna jest potrzebna do szybkiego przeliczania orbit i testu częstotliwości. Nie dodawaj plików `.so`, `.dll` ani katalogu `data/local` do commita.

## 3. Dziewięć badań i dotychczasowe Unity

Do symulacji całego środowiska potrzebny jest lokalny `data/local/full_catalogue/catalogue_full.json`. Suma SHA-256 pliku użytego w teście wynosi `0afb4a088c8db9c2125c20585628f6375e42077bb94e7511de63091156a68904`. Paczka zmian nie zawiera danych obiektowych z tego katalogu.

Krótka próba obejmuje rok bez nowych startów oraz rok po wymuszonej kolizji.

```bash
uv run --frozen python -m kessler_sim.study --v2 --cases closed impact --seeds 1 --years 1 --workers 1 --fast --out results/nine_v2/smoke
uv run --frozen python -m kessler_sim.study_replay --v2 --case impact --seed 1 --years 1 --out results/nine_v2/smoke
```

Drugie polecenie uruchamia serwer. Połącz istniejącą aplikację z `ws://127.0.0.1:8765`. Odtwarzanie zachowuje historie orbit, dlatego przelicza dany przebieg bez przyspieszenia. Zatrzymaj serwer przez Ctrl+C. Zbiorcze punkty z innego wariantu kodu lub katalogu nie są dołączane.

Pełna seria dla dotychczasowych dziewięciu badań to kosztowne 170 przebiegów. Nie stanowi warunku otwarcia dostarczonych wyników. Dla tej serii domyślną lokalizacją z flagą `--v2` jest `results/nine_v2`.

```bash
uv run --frozen python -m kessler_sim.study --v2 --seeds 1-10 --years 100 --workers 2 --fast
```

Dołączone wyniki historyczne oraz testy próbkowania są osobnym doświadczeniem. Rozkład A/M dopasowany do wczesnych orbit GCAT działa w analizie historycznej. W modelu zderzeń `--v2` pozostają wbudowane rozkłady A/M. Zmiana A/M odłamka przy stałym rozmiarze zmieniłaby jego masę i prędkość wyrzutu, więc nie przenosimy dopasowania automatycznie.

Bez flagi zachowany jest dawny wariant obliczeń. Po zmianie kodu zmieniają się skróty źródeł. Dawne wygenerowane strony HTML nadal się otwierają, ale wznowienie dawnych surowych przebiegów lub dołączenie ich statystyk do odtwarzania wymaga starego kodu. Nie mieszaj plików z różnych wersji w jednym katalogu. Dla nowych prób bez flagi zawsze wybieraj nowy `--out`.

## 4. Powtórzenie walidacji od danych wejściowych

Poniższy zestaw zapisuje wyniki robocze pod `data/local/ponownie`, więc zachowuje dostarczone tabele. Potrzeba dostępu do publicznych katalogów oraz lokalnego katalogu pełnego tylko dla polecenia `check_cadence.py`. Zapisz kopie użytych danych i datę pobrania. Serwisy aktualizują zawartość plików, także historycznych. Sprawdź skróty w `cohorts.json`. Zmiana skrótu oznacza, że wyniki mogą się różnić.

```bash
mkdir -p data/local/ponownie
curl -fL https://celestrak.org/pub/satcat.csv -o data/local/satcat.csv
curl -fL https://planet4589.org/space/gcat/tsv/cat/satcat.tsv -o data/local/gcat.tsv
uv run --frozen python tools/cohort_orbits.py data/local/satcat.csv data/local/gcat.tsv data/local/check.npz
uv run --frozen python tools/cohort_score.py data/local/check.npz data/local/ponownie
uv run --frozen python tools/cohort_sensitivity.py data/local/check.npz data/local/ponownie
uv run --frozen python tools/cohort_transfer.py data/local/satcat.csv data/local/gcat.tsv data/local/ponownie
uv run --frozen python tools/check_breakup_v2.py data/local/ponownie/breakup.csv
uv run --frozen python tools/check_cadence.py --out data/local/ponownie/cadence.csv
uv run --frozen python tools/cohort_report.py data/local/ponownie
uv run --frozen python tools/cohort_audit.py data/local/ponownie
```

Jeśli nie masz pełnego katalogu, można wykonać sam test zaniku do kroku `cohort_transfer.py` włącznie i odczytać tabele CSV. Polecenie `check_cadence.py` wymaga nowej nazwy pliku, żeby nie nadpisać poprzedniego eksperymentu. Raport i kontrolę skonfigurowano dla dostarczonego układu prób. Przy zmianie liczby ziaren lub horyzontu zaktualizuj ich opis oraz oczekiwane liczności.

## 5. Co zawierają dane

| Plik w results/check | Znaczenie |
|---|---|
| historical_counts.csv | Stany grup od 2013, dopasowanie lub przeniesienie do 2020 |
| cohorts.json | Parametry efektywnego A/M, okresy, źródła i skróty danych |
| annual.csv, metrics.csv | Prognozy od stycznia 2020 i błędy z sześciu kolejnych lat |
| pooled.csv, sensitivity.csv | Błędy bez kompensacji między grupami i dodatkowe warianty kalibracji |
| synthetic.csv | Bezwzględne liczby syntetycznych odłamków w każdym losowaniu przed normalizacją |
| transfer.csv, transfer_metrics.csv | Osobny test dla Kosmosa 1408 |
| cadence.csv, cadence_summary.csv | 30 przebiegów i sparowane porównanie częstotliwości |
| breakup.csv | 360 prób z różnymi typami rodziców i limitami masy |
| verification.json | Porównanie z NASA, bilanse i podsumowanie grup prób |

Daty roczne oznaczają początek 1 stycznia UTC. CSV stosują przecinek do rozdzielania kolumn i kropkę jako znak dziesiętny.
