# F8.2 — opcjonalne uzupełnienie parametrów z GCAT

Źródło: McDowell, J., 2020, General Catalog of Artificial Space Objects (GCAT),
https://planet4589.org/space/gcat/ . Dokumentacja pól:
https://planet4589.org/space/gcat/web/cat/cols.html .
Dane z katalogu są szacunkami, nie indywidualnymi pomiarami masy w bieżącej epoce.

## Metoda

- Łączenie po numerze NORAD (`Satcat`), tylko główny rekord S o zgodnym JCAT.
  Konflikty typu, jednoznacznego COSPAR lub duplikaty są pomijane.
- Tylko `payload_unknown` i `rocket_body_unknown` mogą dostać nowe parametry.
  Znane modele F8.1, stacje, fragmenty i nieznane obiekty nie są zmieniane.
- Aktywne payloady: preferowana masa przy umieszczeniu na orbicie (górne
  przybliżenie); nieaktywne i rakiety: preferowana masa sucha. Brak preferowanego
  pola pozwala użyć drugiego pola; niespójne pary są odrzucane.
- Powierzchnia rzutu wyłącznie dla prostych brył bez wskazanych appendages:
  walec, kula, prostopadłościan o kwadratowym przekroju. Jeśli rozpiętość
  wskazuje wystające elementy, pozostaje poprzedni promień. Nie traktujemy
  rozpiętości jako średnicy kolizyjnej. Brak geometrii jest jawnie raportowany.
- Zostawiamy efektywne A/M z `decay_fit`; w pozostałych przypadkach A/M = A/m.
- Nie zmieniamy klasy, statusu, zdolności do manewrowania, epoki ani orbit.
  `object_type` pozostaje etykietą poprzedniej rodziny; `gcat_metadata`
  oraz `param_source` odróżniają poprawione masy. W szczególności licznik
  `assumed_propulsion_unknown_payload` nadal opisuje założenia F8.1.
- Raport zawiera pokrycie, braki, skróty SHA-256 źródeł oraz flagi szacunków.
  `rocket_bodies.fallback` liczy brak modelu rodziny, nie brak masy GCAT;
  aktualny brak masy GCAT opisuje `gcat_enrichment.remaining_default_rocket_mass`.

## Uruchomienie (PowerShell)

Zachowaj F8.1 snapshot pod osobną nazwą w `data/local/full_catalogue`.
Pobierz `satcat.tsv`, `satcat070k.tsv`, `satcat100k.tsv` (oraz opcjonalnie
`satcat270k.tsv`) z https://planet4589.org/space/gcat/tsv/cat/ .
Nie nadpisuj CSV CelesTrak o podobnej nazwie.

```powershell
uv run python src/data_pipeline/enrich_gcat.py --input data/local/full_catalogue/catalogue_full_f81.json --gcat "$HOME\Downloads\satcat.tsv" "$HOME\Downloads\satcat070k.tsv" "$HOME\Downloads\satcat100k.tsv" "$HOME\Downloads\satcat270k.tsv" --force
```

Domyślny output: `data/local/full_catalogue/catalogue_full.json`.
Nie commituj lokalnych danych. Do porównań zachowaj F8.1 i F8.2 wraz z raportami.
Testy syntetyczne: `uv run pytest tests/test_gcat_enrichment.py -q`.
