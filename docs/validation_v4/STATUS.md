# V4 — stan po pakiecie P1

31.12.2026, gałąź `feature/scientific-studies-v4`, baza `485bad0`. Bez commita i pusha. P2 i P3 nie rozpoczęte; kampanii zbieżności ani pełnych badań nie uruchamiano.

## Wykonane zmiany

| Punkt | Zmiana | Pliki |
|---|---|---|
| 4.1, B1 | `V4Case`, `cases_v4(k)` (10 ramion), `prepare_v4` z kontrolą zbudowanej konfiguracji, `run_job_v4`, `run_campaign`, rekordy z sumą kontrolną i wznawianiem | `src/kessler_sim/study_v4.py` |
| 4.1 | argumenty tylko nazwane w `prepare`/`simulate` (limity oporu, limit proxy przed wymuszeniem, obserwator, siatka roczna) | `study.py` |
| 4.1, L1 | `v4_manifest`: model i dane, plan, konfiguracja, analiza, środowisko; osobne rekordy czasu, pamięci i powrotów z C++ do Pythona | `study_provenance.py`, `fast_drag.py` |
| 4.2, B2 | zegar `ticks_per_year`: węzły liczone od początku roku, jawny indeks roku w ekspozycji, `on_year_end`, limity także w ostatnim kroku | `cascade.py`, `measurements.py` |
| 4.3, B3 | filtr zakresu A/M przed przeliczeniem, liczby zmienionych klasyfikacji | `tools/validate_v4.py` |
| 4.3, B3a | kohorta O ustalona przed predykcją, wspólni ocalali S, skróty list, identyfikatory tylko lokalnie | `tools/validate_v4.py` |
| B1 | tryb `--v4` korzysta z fabryki V4 i nowego zegara | `tools/check_cadence.py` |
| B4 (potwierdzony błąd) | `cascade` z wiersza poleceń stosuje teraz `drag_options` scenariusza; V3 bez `--solar-cycle` kończy się błędem zamiast liczyć z inną atmosferą | `cascade.py` |
| test historyczny | pola liczbowe z `atol=1e-10`, struktura, ID i czasy dokładnie | `tests/test_historical_orbits.py` |

`results/v4/` dodano do `.gitignore`. Fizyka, normalizacja CUBE/I-CUBE, C++ i Unity bez zmian.

## Testy

| Sprawdzenie | Wynik |
|---|---|
| Pełny `pytest -q` | 711 zaliczonych, 0 pominiętych |
| V1/V2/V3 przed i po zmianach (syntetyczny katalog, 36 przebiegów po 2 lata, Python i C++) | raporty bitowo identyczne poza czasem wykonania |
| B wobec V3, I5 wobec `impact_500` (seedy 1–2, 1 i 10 lat, Python i C++) | zgodne |
| 1 i 2 procesy, wznowienie po przerwaniu | identyczne wyniki |
| Zmiana bajtu wejścia lub biblioteki, uszkodzony rekord | wznowienie zablokowane |
| Zegar k = 6, 12, 24, 48, 52, 96, 365; H = 2 i 100 | dokładnie H·k kroków i H+1 migawek; suma wag roku 1 ± 1e-12 |
| Regresje B3 i B3a ze specyfikacji | zaliczone |

Testy używają syntetycznego katalogu i jawnie syntetycznych tablic atmosfery (`tools/v3_synthetic.py`).

## Wyniki na danych rzeczywistych (uruchomione przez użytkownika)

| Sprawdzenie | Wynik |
|---|---|
| preflight | 32 598 obiektów, 11 705 z dopasowanym A/M, model `51465f67c9bf`, C++ |
| `equivalence` (C++) | B = V3 dla seedów 1–2, po 1 i 10 lat (łącznie tylko 2 kolizje losowe) |
| łuk Iridium 33 | T = 108, O = 102, S = 102 |
| łuk Cosmos 2251 | T = 580, O = 566, S = 565 |

Źródła od preflightu nie zmieniły się (zgodne skróty).

### Łuk TLE → GP: znaczenie T, O, S i różnica jednego obiektu

- **T** — unikalne wpisy `DEB` (bez obiektu macierzystego) z wcześniejszego pliku TLE chmury.
- **O** — obiekty z T, które mają elementy na początku łuku i rekord GP z epoką po tym początku. Ustalane przed predykcją; Cosmos: 14 wykluczonych jako `not_in_gp`.
- **S** — obiekty z O, które na końcu łuku żyją we **wszystkich** profilach (V2, V3_repro, V4). Błędy modeli i metod odniesienia liczone są na tym samym S.

Obiekt różniący O i S **nie jest wykluczony z kohorty**. V3_repro i V4 przewidują jego wejście w atmosferę 48,30 doby po starcie, czyli około 2,5 h przed końcem łuku (48,40). V2 zostawia go na orbicie. Jego identyfikator jest w lokalnym `historical_arc_ids_local.json`.

- Ostatnia epoka GP (43,86 doby) jest wcześniejsza niż przewidywane wejście, więc obserwacja mu nie przeczy (`premature_reentry = 0`).
- Cel porównania to GP przeniesione przez SGP4 na koniec łuku: ubytek a o 79 km. V2 przewiduje 231 km, ekstrapolacja liniowa ok. 55 km. Modele mocno zawyżają zanik tego obiektu. Przyczyny (orbita, A/M) nie badano.
- Niezależne przeliczenie z wierszy lokalnych odtwarza O, S, skróty list i rozliczenie wszystkich ID we wszystkich profilach.
- Stary spadek błędu Cosmos 2251 w `FINAL.md` (950 → 702 m) to wyłącznie zmiana próby: 950 m to średnia z 566 obiektów z tym obiektem (błąd 152 km), 702 m to średnia z 565 bez niego.

| Błąd półosi na S [m] | Iridium MAE / mediana | Cosmos MAE / mediana |
|---|---|---|
| V2 | 913 / 302 | 683 / 193 |
| V3_repro = V4 | 940 / 314 | 702 / 202 |
| ekstrapolacja liniowa | 802 / 350 | 559 / 229 |
| stałe a | 1936 / 668 | 1251 / 448 |

Na wspólnej próbie V4 jest nieco gorsze od V2 w obu chmurach. Modele mają mniejszą medianę i większą średnią niż ekstrapolacja liniowa. Poprawka kolejności B3 nie zmieniła tu żadnej klasyfikacji A/M (0 z 668 obiektów).

**Ocena:** procedura łuku działa zgodnie z §4.3; błędu walidatora nie ma i kodu nie zmieniano. Regresję tego przypadku obejmuje istniejący `test_losing_the_worst_object_cannot_improve_the_comparison`. Łuk jest retrospektywny i nie jest walidacją prognostyczną. Cel to stan ekstrapolowany: odstęp od ostatniego GP ma medianę ponad 4 doby, maksymalnie 9,7.

Inne zdarzenia: łuk obejmuje tylko te dwie chmury; kod S jest ogólny, więc utrata obiektu w przyszłym łuku też nie zmieni prób między modelami. Zawężanie do własnych ocalałych zostało w starym `analyse_nine.arc_check` (raporty V1–V3, zamknięte).

**P1 można zamknąć.**

## Kryteria niespełnione lub zmienione

1. **Łuk dla pozostałych zdarzeń** (Fengyun-1C, Cosmos 1408) i kohorty historyczne należą do P3 i nie były sprawdzane.
2. **Czasy zdarzeń B i V3 porównywane z tolerancją 1e-5 s, liczby zmiennoprzecinkowe względnie 1e-9.** Nowy zegar liczy węzły bezpośrednio, stary je sumuje, więc wymaganie bitowej równości czasów jest sprzeczne z §4.2. ID, pary, liczniki i N porównywane dokładnie.
3. **Pokrycie zdarzeń w teście równoważności jest małe**, także na pełnym katalogu (2 kolizje losowe w 10 lat). Python na pełnym katalogu nie był porównywany.
4. **1 wobec 2 procesów** sprawdzono dla backendu Python.
5. **Manifest:** nie ma jeszcze `plan.json`, `analyse_v4.py` ani `review_v4.py` (P3). Hashe obserwowanych indeksów i SATCAT/GCAT dla historii też należą do P3; łuk zapisuje hashe katalogu, scenariusza, prognozy, tablicy Ap i TLE.
6. **Polecenie kompilacji** zapisywane jest opisowo; bibliotekę identyfikuje jej hash.
7. **Szczyt pamięci** to szczyt procesu roboczego, nie pojedynczego przebiegu.
8. **Ramię R** jest w rejestrze, ale uruchomienie zgłasza błąd: ADR należy do P2.

## Skutek dla zamkniętych wyników

Zmieniły się skróty plików źródłowych. Zapisanych przebiegów V1–V3 nie da się wznowić ani ponownie przeanalizować tym kodem (`analyse_nine` odrzuci niezgodne skróty). Wyniki w `results/` i `docs/validation_v3/` pozostają nietknięte; do ich ponownej analizy służy commit `485bad0`. Wyjątków w `compatible` nie dodano.

## Następny krok

P2 (warianty i bilanse) po decyzji użytkownika. Preflight, `equivalence` i `arc` są już wykonane.
