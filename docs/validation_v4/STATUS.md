# V4 — stan po pakiecie P2

01.01.2027, gałąź `feature/scientific-studies-v4`. P1 zapisane w `8052742`, P2 w `533a17b` (zacommitowane i wypchnięte). Poprawki po P2 (niżej) są niezacommitowane. P3 nie rozpoczęte; badań stuletnich nie uruchamiano.

## P2: wykonane zmiany

| § | Zmiana | Pliki |
|---|---|---|
| 5.1 | wspólna `pair_weights`, pasywny obserwator par (kula, CUBE, duże komórki), klasy 0/1/2 (ta sama, różne, nieznane), roczne sumy dla wszystkich i katastroficznych LEO, alternatywy `q_same`, kontrola faz na stanie V4 | `cascade.py`, `measurements.py`, `audit_cube_geometry.py`, `validate_v4.py phases` |
| 5.2 | zapis planu misji bez nowych losowań, przyczyny zakończeń, PMD/eligible i PMD/wymagalne, czas pasywny | `missions.py`, `measurements.py` |
| 5.3 | ADR: 5 najcięższych pasywnych korpusów rakiet w LEO rocznie (lata 1–20), rejestr; ramię R działa | `missions.py`, `study_v4.py` |
| 5.4 | etykiety `source_class/source_kind/mass_source`, dwaj uczestnicy w powłokach, produkty SBM według klasy rodzica, potomstwo w 20 lat, RMST20 chmury | `state.py`, `full_catalogue.py`, `breakup.py`, `cascade_preview.py`, `measurements.py` |
| test | krok `horizon20` (B, I5, I10, R po 20 lat, z powtórzeniem) | `validate_v4.py` |
| 5.5 | masy ocalałego i strat, bilans zdarzeń, populacji i masy żywej, sumy kontrolne kroku (§9.2), blokada `audit_v4` | `breakup.py`, `measurements.py`, `audit_study.py`, `validate_v4.py budget` |

Wszystkie nowe obserwacje są w `report['v4']`. `BreakupEvent.summary` i raporty V1–V3 się nie zmieniły. Nowych modeli fizycznych nie dodano.

## P2: testy

| Sprawdzenie | Wynik |
|---|---|
| Pełny `pytest -q` na świeżej kopii (bez `data/local`), z biblioteką C++ | 763 zaliczone, 0 niezaliczonych, 0 pominiętych (392 s) |
| To samo w drzewie roboczym | 763 zaliczone, 0 niezaliczonych, 0 pominiętych (412 s) |
| V1/V2/V3 wobec punktu odniesienia (36 raportów syntetycznych po 2 lata, Python i C++) | 36/36 identyczne |
| Determinizm (1 i 3 procesy, wznowienie), Python wobec C++ | zgodne |
| `git diff --check` | czysto |

Świeża kopia ujawniła dwa błędy testów, niewidoczne w drzewie roboczym:

- Wyścig w `tools/v3_synthetic.py`: procesy robocze nadpisywały wspólne syntetyczne tablice atmosfery i któryś mógł czytać pusty plik. Identyczny plik nie jest już nadpisywany (w commicie P2).
- Trzy starsze testy czytały prywatny katalog (`test_v4_arc.py`, `test_nine.py`, `test_v3_integration.py`). Teraz używają syntetycznego. Poprawka weszła do commita P2 (`533a17b`).

Bez biblioteki C++ testy natywne są pomijane. Na tym komputerze buduje ją polecenie z `docs/validation_v3/STATUS.md` (z `-static`, z `mingw64/bin` na początku `PATH`).

## P2: walidacja na rzeczywistym katalogu

Model `5844bd9d1582`, C++, k = 6, seed 1.

| Sprawdzenie | Wynik |
|---|---|
| preflight | 32 598 obiektów, 11 705 z dopasowanym A/M |
| `equivalence` (ramię B wobec V3, seedy 1–2, 1 i 10 lat) | 4/4 równe; łącznie 2 kolizje |
| 10 ramion po 2 lata, `budget` | 10/10 `pass` |
| `phases` | 12 wariantów, diagnostyka bez kryterium zaliczenia |
| B, I5, I10, R po 20 lat (`horizon20`, `results/v4/p2_long/`) | `pass`, powtórzenie identyczne (2 i 1 proces), manifesty kompletne i zgodne |

### `phases`

Zamrożony stan B na starcie (32 589 obiektów z perygeum > 150 km, 16 760 sterowanych), 96 chwil w 30 dni. Wynik to roczna intensywność Σλ dla CUBE. 12 = 2 fazy × boki 5/10/20 km × unikanie 0/0,9.

| bok, unikanie | fazy rzeczywiste (SE) | losowa M (SE) | różnica / SE różnicy |
|---|---|---|---|
| 5 km, 0 | 233,5 (36,5) | 214,4 (34,4) | 0,38 |
| 5 km, 0,9 | 23,9 (3,7) | 26,2 (4,5) | −0,37 |
| 10 km, 0 | 144,5 (9,8) | 133,3 (9,6) | 0,79 |
| 10 km, 0,9 | 15,87 (1,14) | 15,89 (1,36) | −0,01 |
| 20 km, 0 | 88,0 (2,8) | 90,3 (3,0) | −0,53 |
| 20 km, 0,9 | 10,46 (0,36) | 10,87 (0,41) | −0,73 |

Żadna różnica całkowitej intensywności nie przekracza 1 SE. Specyfikacja (§5.1) nie podaje progu; próg 3 zdarzeń na stulecie dotyczy ΔP i A − B. Narzędzie używa CUBE, unikania tylko par sterowanych (0/0,9) i nie używa kuli 20 km, q₁ ani q₂, więc liczb nie można przenosić na V4. Bez unikania 98–99,7% intensywności to pary sterowane. Składowe z obiektami pasywnymi różnią się między trybami (przy 5 km ok. 0,6 wobec 5,3), ale bez SE klas nie da się tego ocenić.

### Test 20-letni: ADR (ramię R)

20 lat programu, po 5 usunięć, razem 100 różnych obiektów, 0 brakujących miejsc, 0 bez masy, 0 o nieznanej klasie; pula 974 → 774. Ranking w każdym roku malejący po masie. Usunięta masa 593 180 kg (3,4% masy początkowej), zgodna z rejestrem masy. Rok 1 przed zabiegiem identyczny z B.

Źródła mas celów są mieszane (`param_source`): 46 z etykietą `gcat_mass`, reszta z modeli typu lub rodziny, w tym 20 `rocket_family_proxy`. **Wynik R jest warunkowy względem rankingu importera.**

### Test 20-letni: chmury (miara 2)

| | I5 (500 km) | I10 (1000 km) |
|---|---|---|
| zachowane produkty (z proxy) | 3582 | 4273 |
| suma lat życia do 20 lat | 8 213 | 73 103 |
| średnia RMST20 [lat] | 2,29 | 17,11 |
| utracone: atmosfera / kolizja | 3536 / 1 | 886 / 0 |

Liczby zachowanych są takie jak w próbie kontrolnej §5.5; suma lat życia zgadza się z niezależnym kodem kohort V1–V3.

To jeden seed: sprawdzenie mechanizmów, nie estymata efektu. W roku 20 R ma więcej obiektów LEO ≥ 10 cm niż B (11 756 wobec 9 828) i więcej kolizji (5 wobec 2). Przy jednym seedzie i rozjechanych ścieżkach losowych nie wynika z tego nic o skutku ADR.

## Poprawki po P2 (niezacommitowane)

| Problem | Poprawka |
|---|---|
| `audit_v4` nie widział powtórzonego `event_id` (słownik zwijał duplikaty) | osobno liczba rekordów i komplet identyfikatorów budżetów, zdarzeń i kolizji |
| NaN i Inf przechodziły progi, bo porównania z NaN dają fałsz | każda nieskończona lub NaN liczba w raporcie blokuje; reszty są wtedy puste |
| brak pola kończył audyt wyjątkiem; przebieg częściowy i skrócone serie mogły przejść | `blocked`: błędny lub niekompletny raport, `completed = False`, zła liczba migawek |
| brak kontroli zakresów | masy, energie, liczności i kroki o niedozwolonym znaku blokują |
| `coordination_flag` dawał `material=False` dla NaN i pustych danych | `ValueError`; próg 3 zdarzeń na stulecie bez zmian |

Pełny `pytest -q` w drzewie roboczym, z biblioteką C++: **776 zaliczonych, 0 niezaliczonych, 0 pominiętych** (551 s). Trajektorie, losowania i fizyka bez zmian.

Skutki: `measurements.py` wchodzi do skrótu modelu, więc identyfikator modelu inny niż `5844bd9d1582`, a wznawianie dotychczasowych kampanii V4 będzie zablokowane. Wyniki `budget` 10/10 i `horizon20` powyżej pochodzą z **poprzedniej, łagodniejszej** wersji audytu i nie zostały powtórzone nową.

### Tag konstelacji

`state.constellation_of` zna prefiksy STARLINK, ONEWEB, IRIDIUM i FLOCK; jest używany w `PairExposure` (klasy `2_same`/`2_different`/`2_unknown`). `audit_cube_geometry` dodaje KUIPER, GUOWANG i QIANFAN tylko we własnych etykietach diagnostycznych (`phases`). Specyfikacja (§5.1) wskazuje `state.constellation_of`, więc klasyfikacji nie zmieniono. Skutek: pary KUIPER, GUOWANG i QIANFAN trafiają do `2_unknown` i **test koordynacji ich nie obejmuje**. Rozszerzenie listy wymaga decyzji i nowej wersji wykazu prefiksów.

## P2: ograniczenia i kryteria niespełnione

1. Ocena koordynacji (§5.1: próg 3 zdarzeń na stulecie dla ΔP i A − B) nie jest możliwa: wymaga przebiegów stuletnich i wielu seedów (P3). Istnieje tylko `coordination_flag`.
2. Pola z §5.5 są w `report['v4']`, nie w `BreakupEvent.summary`; `J_sb` liczy `PairExposure`, nie rozszerzony `Exposure`. Interpretacja dla zgodności V1–V3.
3. Wyłączenia rodzeństwa i geometrii są roczne, bez podziału na zbiory i klasy.
4. Duże komórki CUBE sprawdzone tylko jednostkowo; obserwator par wymaga zegara V4.
5. Na danych rzeczywistych Python nie był porównywany z C++; zgodność backendów sprawdzona syntetycznie.
6. Nie przeglądano pojedynczych rekordów przebiegów; wyniki 20-letnie pochodzą z agregatów `horizon20.json`.

**Ocena: P2 można zamknąć** jako implementację i odbiór techniczny. Nie zamyka to żadnego pytania naukowego.

## Następny krok

Decyzja o commicie poprawek po P2 i o liście prefiksów; potem P3 po decyzji użytkownika.

---

# Pakiet P1 (zamknięty)

31.12.2026, baza `485bad0`, zapisany w `8052742`.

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

Wykonany: patrz sekcje P2 powyżej.
