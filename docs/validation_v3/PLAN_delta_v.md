# Plan eksperymentu: rozkład delta-v i jego zależność od A/M

Stan: **dokument historyczny.** Plan zatwierdzony i wykonany 31.12.2026; wyniki w [STATUS.md](STATUS.md). Żaden model nie przeszedł progów, test Microsat-R nie został uruchomiony.

## 1. Punkt wyjścia

- Kod: `log10 Δv[m/s] ~ N(0,9·χ + 2,9; 0,4)`, `χ = log10(A/M)`, kierunek izotropowy (zderzenia, NASA SBM, [Johnson i in. 2001](https://www.researchgate.net/publication/223571206_NASA's_new_breakup_model_of_evolve_40); współczynników nie sprawdzałem w oryginale).
- Rozrzut delta-v T/N: model ok. 70/70 m/s, katalog 24/29 (Iridium), 42/57 (Cosmos), 50/57 (Fengyun).
- Limit energii nie działa dla Iridium (energia kopnięć ok. 0,08% dostępnej, `sbm_energy_scale = 1`), więc nie tłumaczy różnicy.
- [Wang 2010](https://scienceandglobalsecurity.org/archive/sgs18tingwang.pdf): dla Iridium–Cosmos, Fengyun i Solwind obserwowana średnia prędkość jest prawie stała dla A/M 0,01–1, inaczej niż w SBM. Zatem te trzy zdarzenia **nie są niezależne** od wiedzy o hipotezie.
- [Cimmino i in. 2021](https://www.mdpi.com/2226-4310/8/7/185) stroją masy rodziców, nie delta-v. Dokumentu ORDEM 3.1 (według streszczenia wyszukiwarki zawiera skalowanie delta-v tych chmur) nie udało się pobrać.

## 2. Pozyskanie TLE ze Space-Track

### Krok po kroku

1. Wejdź na <https://www.space-track.org/auth/login> i wybierz „Create Account”.
2. Wypełnij formularz, przeczytaj i zaakceptuj umowę użytkownika (szczególnie zapis o przekazywaniu danych dalej). Użyj **nowego hasła**, nieużywanego gdzie indziej. Może być potrzebne potwierdzenie e-mailem lub oczekiwanie na aktywację; tego nie sprawdzałem.
3. Zaloguj się raz w przeglądarce, żeby potwierdzić, że konto działa. Potem się wyloguj.
4. W PowerShell, w katalogu projektu, pobierz **tylko próbkę**:

```powershell
powershell -ExecutionPolicy RemoteSigned -File tools/fetch_spacetrack.ps1 -Sample
uv run --frozen python tools/spacetrack_urls.py coverage docs/validation_v3/spacetrack results/lifetime/input/tle
uv run --frozen python tools/historical_orbits.py check results/lifetime/input/tle/parents_iridium_cosmos.tle
```

5. Sprawdź (albo wklej mi wynik, bez hasła): 2/2 rodziców; w `iridium_b01_y1` blisko 50/50 obiektów; ostatnie epoki sięgają końca roku lub spadku; rozmiar i czas. Daty nie mogą wychodzić poza żądany zakres.
6. Dopiero po tej kontroli reszta pierwszego roku (23 zapytania), a drugi rok (`-Year2`, 18 zapytań) tylko gdy spadek w pierwszym roku nie wystarczy do oszacowania A/M:

```powershell
powershell -ExecutionPolicy RemoteSigned -File tools/fetch_spacetrack.ps1
```

7. Nie commituj plików TLE (`results/lifetime/input/` jest ignorowany). Nie podawaj mi hasła.

Jeśli skrypt zawiedzie, można po zalogowaniu w przeglądarce otworzyć adres z `docs/validation_v3/spacetrack/queries.tsv` i zapisać wynik jako `results/lifetime/input/tle/<nazwa>.tle`.

### Przegląd skryptu

| Obszar | Stan | Ryzyko, które zostaje |
|---|---|---|
| Hasło | okno Windows, jedno wysłanie po HTTPS (TLS 1.2), bez zapisu i argumentów wiersza poleceń | przez chwilę jawne w pamięci; włączone rejestrowanie modułów PowerShell mogłoby je zapisać w dzienniku |
| Sesja | ciasteczko tylko w pamięci, wylogowanie także po błędzie | |
| Adresy | tylko `gp_history` na `www.space-track.org`, nazwy plików sprawdzane | |
| Limity | jedno naraz, 15 s przerwy (≤ 4/min, ≤ 240/h; limit 30 i 300), bez ponawiania, istniejące pliki pomijane | limit godzinny nie obejmuje innych Twoich zapytań |
| Rozmiar | rozmiar każdego pliku wypisywany; limit zapytania 200 s | **szacunek** pierwszego roku 70–200 MB, drugiego 50–150 MB (1–3 TLE na obiekt dziennie); próbka go zweryfikuje |
| Kompletność | `coverage` liczy obiekty, liczbę TLE i zakres epok | nie wykryje dziur w środku zakresu |
| Test | pliki `sealed_*` pobierane tylko z `-Sealed` i po utworzeniu `frozen_model.json`; osobny katalog; `coverage` ich nie otwiera | zabezpieczenie proceduralne, nie kryptograficzne |

Skrypt przetestowano **bez sieci, z atrapami** logowania i pobierania (2, 23, 18 i 4 zapytania; test zablokowany). Z prawdziwym serwisem nie był uruchamiany.

| Co | NORAD | Zakres EPOCH | Liczba obiektów |
|---|---|---|---|
| Iridium 33, Cosmos 2251 | 24946, 22675 | 2009-01-11 – 02-11 | 2 |
| Fengyun-1C | 25730 | 2006-12-12 – 2007-01-12 | 1 |
| Cosmos 1408 | 13552 | 2021-10-15 – 11-16 | 1 |
| Odłamki Iridium 33 | próbka w `queries.tsv` | 1 rok (+1 opcjonalnie) po zdarzeniu | 300 z 656 |
| Odłamki Cosmos 2251 | j.w. | 2 lata | 300 z 1714 |
| Odłamki Fengyun-1C | j.w. | 2 lata | 300 z 3532 |
| Odłamki Cosmos 1408 | j.w. | 1 rok | 200 z 1806 |
| **Test (nie pobierać teraz):** Microsat-R i odłamki | 43947 | 2019-02-25 – 2020-03-27 | 1 + 129 |

- Klasa `gp_history`, format `3le` (nazwa i dwie linie TLE; B* i epoka są w linii 1). Paczki po 50 obiektów i 1 roku.
- Próbka: losowa (ziarno 1), proporcjonalna względem kolejności katalogowej i faktu spadku. Obiekty, które spłonęły, zostają.
- [Zasady Space-Track](https://www.space-track.org/documentation): mniej niż 30 zapytań/min i 300/h, `gp_history` pobierać raz, jedno zapytanie naraz, limit 150 s po stronie bazy; dla dużych zakresów zalecają roczne paczki ZIP. Przy przekroczeniu czasu zmniejsz `BATCH`.
- Adres logowania i składnia zakresu `a--b` potwierdzone w kodzie [biblioteki spacetrack](https://github.com/python-astrodynamics/spacetrack), nie w oficjalnej dokumentacji (wymaga logowania).

## 3. Wspólna pozycja zderzenia

SOCRATES przewidywał dla tej pary mijankę 584 m (Kelso), a satelity się zderzyły. TLE mają więc błąd co najmniej tego rzędu. Procedura:

1. Stany obu rodziców z SGP4 w opublikowanej chwili `t*` (Iridium–Cosmos: 16:55:59,806 UTC). Osobno raport: chwila największego zbliżenia i odległość z TLE (`tools/historical_orbits.py check`).
2. Niepewność: kilka ostatnich TLE każdego rodzica (bez obejmujących manewr) propagowanych do `t*`; rozrzut w osiach R/T/N. To dolne oszacowanie.
3. Raportować wektor mijanki w km i w jednostkach tej niepewności.
4. **Orbit nie przesuwać.** Model docelowy pozostaje bez zmian: jeden punkt zderzenia. **Wyłącznie jako wariant diagnostyczny** chmura każdego rodzica startuje z jego własnej pozycji i prędkości w `t*`. Wymaga nowej opcji (`fragment_origin = per_parent`); dziś wszystko startuje z pozycji celu. Pęd i energia zależą tylko od prędkości; błąd momentu pędu z separacji raportować.
5. Czułość: 20 losowań stanów z niepewności, tylko generator; wynik jako przedział.
6. Wspólny punkt ważony kowariancjami tylko jako osobny wariant czułości, z podanym przesunięciem.
7. Po obu stronach porównania liczyć `elementy(fragment) − elementy(rodzic)` tym samym rodzajem elementów. Nie mieszać średnich SGP4 z oskulacyjnymi.

Dla ASAT interceptor z definicji jest w miejscu celu; jego masa i tor pozostają założeniami.

## 4. Warianty delta-v

Punkt obrotu `χ_ref` = mediana χ próbki, `μ_ref = 0,9·χ_ref + 2,9`.

| Wariant | μ(χ) dla zderzeń | Wolne parametry | Uzasadnienie | Ryzyko |
|---|---|---|---|---|
| R | 0,9χ + 2,9 (SBM) | 0 | odniesienie (V3) | |
| E | 0,2χ + 1,85 dla wszystkich | 0 | prawo SBM dla eksplozji; tylko diagnostyka | fizycznie nie ten typ zdarzenia |
| M | mieszanka: ułamek `f` masy z prawem eksplozji, reszta ze zderzeniowym | 1 (`f`) | część masy poza strefą kontaktu rozpada się łagodniej; oba prawa opublikowane | hipoteza, `f` nie jest mierzone niezależnie |
| S | `μ_ref + β(χ − χ_ref)`, 0 ≤ β ≤ 0,9 | 1 (`β`) | słabsze sprzężenie z A/M (Wang) | empiryczne |
| S+P | jak S, plus `Δ` do poziomu | 2 | | `Δ` to w praktyce mnożnik |

`σ = 0,4` i kierunki izotropowe bez zmian. `Δ` przyjmujemy tylko, gdy wartości z Iridium i Cosmos są zgodne w przedziałach ufności i przechodzi test; inaczej odrzucamy. Przed wszystkim sprawdzić zgodność implementacji z opisem SBM (Krisko 2011, ODQN 15(4); nie weryfikowałem dziś).

## 5. Protokół

### Czy słaba zależność od A/M może być artefaktem?

**W oryginalnych publikacjach nie udało się tego zweryfikować.** Praca Johnsona i in. (2001) i rewizja z 1998 r. nie były dostępne (ResearchGate 403, NTRS nieosiągalny). [Krisko 2011](https://orbitaldebris.jsc.nasa.gov/quarterly-news/pdfs/odqnv15i4.pdf) i dwie pobrane prace ESA o EVOLVE 4.0 nie zawierają w wyciągniętym tekście wyprowadzenia prawa delta-v. To luka: dostęp przez bibliotekę uczelni (DOI 10.1016/S0273-1177(01)00423-9) byłby wskazany.

Sprawdzenie własne (`tools/dv_selection_check.py`, chmury V3, znane prawo): nachylenie `log|Δv_T|` względem `log A/M`.

| Estymator | Iridium | Cosmos | Fengyun |
|---|---:|---:|---:|
| prawda w modelu, |Δv| | 0,73 | 0,71 | 0,70 |
| tylko fragmenty, które nie spłonęły | 0,71 | 0,68 | 0,63 |
| z orbity przy pierwszej dacie katalogu | 0,75 | 0,72 | 0,66 |
| j.w. z szumem A/M 0,3 dex | 0,54 | 0,51 | 0,49 |

- Odniesieniem nie jest 0,9: po limicie prędkości i centrowaniu model ma ok. 0,70–0,73.
- Selekcja przez spadek i sam estymator zmieniają nachylenie o kilka setnych.
- Błąd A/M spłaszcza je wyraźnie (o ok. 30% przy 0,3 dex). Wielkości tego błędu w danych jeszcze nie znamy.
- **Nie zbadano:** niewykrywania i późnego katalogowania fragmentów, błędnych przypisań TLE, sposobu wyznaczenia A/M u Wanga.

### Bramka, kalibracja, test

**Operator obserwacji (model i dane tak samo):** fragmenty ≥ 0,1 m, rozkład dat pierwszego TLE jak w danych, usunięte te, które wcześniej spłonęły. Estymator: `Δv_T ≈ Δa·v/(2a)`, `Δi` wprost.

**Bramka dla wariantów S:** górny koniec 95% przedziału nachylenia z danych leży poniżej dolnego końca przedziału z modelu R, liczonego tym samym estymatorem i z tym samym oszacowanym szumem A/M. Inaczej S odpada.

**Kalibracja** tylko na `Δa`, `Δi` i zależności od A/M dla Iridium 33 i Cosmos 2251 (próbka 300). Nie używać liczebności, czasu życia, Fengyun, Cosmos 1408, Microsat-R.

`W` = odległość Wassersteina / obserwowany IQR; `R_s` = szerokość 16–84% model/obserwacja. Stan modelu R (katalog GCAT) i szum samego próbkowania:

| | W Δa | R_s Δa | W Δi | R_s Δi |
|---|---:|---:|---:|---:|
| Iridium | 2,24 | 2,90 | 1,39 | 2,47 |
| Cosmos | 1,47 | 1,66 | 0,67 | 1,23 |
| Fengyun (diagnostyka) | 0,79 | 1,45 | 0,54 | 1,22 |
| szum, n=300 (95%) | ≤ 0,14–0,17 | 0,82–1,20 | ≤ 0,13–0,26 | j.w. |
| szum, n=100 (95%) | ≤ 0,23–0,27 | 0,72–1,32 | ≤ 0,23–0,43 | j.w. |

| Próg kalibracji (każda chmura) | Uzasadnienie |
|---|---|
| K1: `W` dla `Δa` i `Δi` mniejsze o ≥ 25% i o więcej niż 0,16 niż w R | 0,16 to typowy szum n=300; 25% odcina zmiany kosmetyczne |
| K2: `R_s` dla `Δa` i `Δi` w 0,75–1,33 | trochę szerzej niż szum (0,82–1,20), żeby dopuścić błąd modelu |
| K3: `W` dla `e` nie rośnie o więcej niż max(10%, szum) | poprawa jednej wielkości nie może psuć innej |
| K4: 95% przedziały parametru z Iridium i z Cosmosa się przecinają | jedno prawo, nie dwa dopasowania |
| K5: bilanse masy, pędu i energii bez naruszeń | |

| Próg testu Microsat-R (jedno uruchomienie) | Uzasadnienie |
|---|---|
| T1: poprawa `W` dla `Δa` i `Δi` względem R ma 95% przedział (bootstrap parami) powyżej zera | przy małej próbce nie żądamy stałego procentu |
| T2: `R_s` w 0,67–1,50 | szum n=100 to 0,72–1,32 |
| T3: jak K3 | |
| mniej niż 50 obiektów z użytecznym wczesnym TLE | wynik „nierozstrzygnięty” |

**Liczebność bezwzględna (osobne kryterium, bez normowania).** `N` = liczba w modelu po operatorze obserwacji / liczba w katalogu.

| Próg | Uzasadnienie |
|---|---|
| N1: liczebność adekwatna, gdy 0,75 ≤ `N` ≤ 1,33 w każdej chmurze kalibracyjnej i w teście | **wybór projektowy**, nie z literatury |
| N2: wariant delta-v nie może zwiększyć `abs(ln N)` o więcej niż 0,05 | nie może pogarszać niedoboru |

Stan dziś: Iridium 0,82 (spełnia), Cosmos 0,56 i Fengyun 0,28 (nie spełniają). Werdykty są więc dwa:

- **„delta-v przyjęte (eksperymentalnie)”**: K1–K5, T1–T3, N2;
- **„model fizycznie wiarygodny”**: dodatkowo N1. Samo delta-v tego nie osiągnie.

Po nieudanym teście nie stroimy ponownie. Przed pobraniem `sealed_*` zapisuję `frozen_model.json` (parametry, progi, hash kodu).

Ograniczenia testu: niska orbita (silna cenzura), ok. 100 obiektów, uderzenie kinetyczne. Progi ustalono po obejrzeniu danych kalibracyjnych, ale przed obejrzeniem testowych.

## 6. Trzy osobne grupy wyników

Bez jednej zbiorczej liczby i bez strojenia pod WAPE.

1. **Kształt rozkładów orbit:** KS i Wasserstein dla perygeum, apogeum, e, i, `Δa`, `Δi`.
2. **Liczebność bezwzględna:** fragmenty modelu i katalogu bez normowania. Dziś w 1. roku: Iridium 406/493, Cosmos 652/1164, Fengyun 643/2323. Ten eksperyment nie ma prawa zmieniać liczby generowanych fragmentów.
3. **Czas życia:** osobno liczba bezwzględna na orbicie w czasie i ułamek przeżywający `S(t)` własnej populacji początkowej. Dotychczasową miarę zakotwiczoną w 2020 zostawić tylko dla ciągłości, z opisem, że ukrywa niedobór fragmentów.

## 7. Etapy

| Etap | Treść | Kto |
|---|---|---|
| 0 | Próbka, kontrola, potem pierwszy rok (bez `sealed_*`) | Ty |
| 1 | Geometria rodziców i niepewność; ekstrakcja `Δ`, test odzysku | ja |
| 2 | Bramka: pomiar β | ja, potem Twoja decyzja |
| 3 | Diagnostyczna opcja `per_parent` i warianty delta-v, domyślnie wyłączone, z testami | ja |
| 4 | Kalibracja (sam generator, krótkie przebiegi), zamrożenie | ja |
| 5 | Pobranie `sealed_*`, jeden test | Ty i ja |
| 6 | Czas życia jako diagnostyka, STATUS.md | ja |

V2, V3 i dotychczasowe wyniki pozostają; nowe warianty dostaną osobne nazwy i katalog `results/lifetime/dv/`. Atmosfera i rozkłady A/M bez zmian. Bez wieloletnich badań.
