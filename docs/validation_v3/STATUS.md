# Walidacja V3: czas życia odłamków — status (31.12.2026)

Etapy: odtworzenie V2, diagnostyka oporu, diagnostyka generatora, V3 (limit prędkości), orbity rodziców, obrót atmosfery i Ap, kalibracja delta-v i A/M na TLE.

Gałąź `feature/physics-validation-v3`, baza `405e0cb`. Domyślna fizyka (V1/V2) i Unity bez zmian; V3 (limit prędkości) jest opcjonalny.

## Kompilacja akceleratora na Windows

W PowerShell, z katalogu projektu (MSYS2 MinGW-w64, g++ 16.2.0):

```powershell
$env:PATH = "C:\msys64\mingw64\bin;$env:PATH"
g++ -std=c++17 -O3 -ffp-contract=off -shared -static src/kessler_sim/fast_drag.cpp -o src/kessler_sim/_fast_drag.dll
```

`python -m kessler_sim.fast_drag` na tym komputerze nie działa: z Git Bash kompilator kończy się błędem bez komunikatu (prawdopodobnie konflikt DLL w PATH), a DLL bez `-static` się nie ładuje. `fast_drag.py` nie był zmieniany.

## Dane wejściowe

Pobrane 30.12.2026 14:40 UTC do `results/lifetime/input/` (ignorowany przez Git). Szczegóły w `results/lifetime/inputs.json`.

| Plik | Źródło | SHA-256 | Wobec V2 |
|---|---|---|---|
| satcat.csv | https://celestrak.org/pub/satcat.csv | `f793a0377c13435f47329900aab1a39a990ff071b2371abe7e0e22c614e86467` | identyczny |
| gcat.tsv | https://planet4589.org/space/gcat/tsv/cat/satcat.tsv | `0198096810d3a201d5e50d8ee1e6ad60007f4a9d1dcd449dd0c3db6822d166eb` | identyczny |
| f107_obs.csv | `data/raw/solar/` (w repozytorium) | `085db4a1769198a5a4d985e6c6191ab735f96b7c3e95de4ad07e9b26e6d76a31` | identyczny |

## Odtworzenie V2

Wyniki w `results/lifetime/repro/`, porównane z `results/check/`:

- `synthetic.csv` identyczny.
- `annual`, `metrics`, `historical_counts`, `sensitivity`, `transfer*`: różnice najwyżej ok. 4·10⁻⁶ (optymalizator).
- Nie powtarzałem testu próbkowania kolizji ani 360 prób fragmentacji: nie dotyczą czasu życia.

## Diagnostyka

Skrypt `tools/lifetime_diagnostics.py`, tabele w `results/lifetime/diagnostics/`. Wszędzie znane (historyczne) F10.7. Liczby to obiekty na orbicie 1.01.2026.

### Wrażliwość (rzeczywiste orbity GCAT, A/M bez ponownego dopasowania)

| Wariant | Iridium 33 | Cosmos 2251 | Fengyun-1C | Suma 3 chmur | Cosmos 1408 |
|---|---:|---:|---:|---:|---:|
| **Katalog** | **106** | **585** | **2220** | **2911** | **3** |
| bazowy | 208 | 686 | 2017 | 2910 | 52 |
| gęstość ×0,5 | 220 | 727 | 2125 | 3073 | 74 |
| gęstość ×2 | 196 | 647 | 1908 | 2752 | 35 |
| perygeum i apogeum −25 km | 203 | 673 | 1981 | 2857 | 42 |
| perygeum i apogeum +25 km | 212 | 702 | 2051 | 2965 | 62 |
| próg wejścia 180 lub 200 km (zamiast 150) | 208 | 686 | 2017 | 2910 | 52 |
| μ log₁₀(A/M) −0,3 | 220 | 726 | 2123 | 3069 | 73 |
| μ log₁₀(A/M) +0,3 | 195 | 645 | 1908 | 2749 | 36 |
| σ ×0,5 | 124 | 388 | 1396 | 1909 | 2 |
| σ ×1,5 | 235 | 786 | 2232 | 3254 | 136 |

Po ponownym dopasowaniu A/M wpływ gęstości ×0,5–×2 znika (suma 2911–2921, Cosmos 1408: 51–52). Z samych liczebności kohort **nie da się rozdzielić gęstości od A/M**. Zmiana Cd daje dokładnie ten sam wynik co równoważna zmiana gęstości.

### Numeryka (co czwarty obiekt)

Krok 30 dni i 5 km wobec 5 dni i 0,5 km: największa różnica 0,4%. To nie jest źródło błędu.

### Błąd według początkowego perygeum (obiekty żywe w 2020)

| Chmura, perygeum | Żywe 2020 | Katalog 2026 | Model 2026 |
|---|---:|---:|---:|
| Cosmos 1408, < 600 km (start 2022) | 698 | 3 | 52 |
| Cosmos 2251, < 600 km | 67 | 16 | 42 |
| Fengyun, < 600 km | 213 | 107 | 140 |
| Cosmos 2251, 600–700 | 236 | 113 | 156 |
| Iridium, 700–800 | 293 | 106 | 206 |
| Fengyun, 700–800 | 726 | 557 | 533 |
| Fengyun, 800–900 | 1387 | 1305 | 1070 |

Nisko model usuwa za mało, a dla Fengyun na 800–900 km za dużo. Jedna stała poprawka gęstości nie naprawi obu.

### Rzeczywiste orbity a syntetyczne odłamki (test 2×2)

| Orbity początkowe | A/M | Iridium | Cosmos 2251 | Fengyun | Suma |
|---|---|---:|---:|---:|---:|
| **Katalog** | | **106** | **585** | **2220** | **2911** |
| rzeczywiste | dopasowane | 207 | 687 | 2035 | 2929 |
| rzeczywiste | NASA SBM | 192 | 610 | 2188 | 2989 |
| syntetyczne | dopasowane | 217 | 733 | 2085 | 3035 |
| syntetyczne | NASA SBM (jak silnik V2) | 233 | 806 | 2360 | 3399 |

Dodatkowo Cosmos 1408 z niekalibrowanym A/M SBM (typ SC, Lc 0,1–2 m): **21 obiektów** wobec 3 w katalogu i 52 przy A/M dopasowanym (WAPE stanów 41% wobec 101%).

## Ranking prawdopodobnych przyczyn

| # | Przyczyna | Siła dowodu i wielkość |
|---:|---|---|
| 1 | Syntetyczne orbity początkowe i ich sprzężenie z A/M (generator rozpadu) | Mocny dla silnika: przy tym samym A/M SBM suma 3399 wobec 2989 na rzeczywistych orbitach. Apogea p90 ok. 1420–1470 km wobec 950–1005 km dla chmur Iridium i Cosmos |
| 2 | Aktywność słoneczna w prognozie | Mocny (z tabel V2): powtórzony cykl zamiast znanego F10.7 daje +418 obiektów (orbity GCAT). Nie jest to błąd oporu |
| 3 | Kształt rozkładu A/M, zwłaszcza szerokość; wspólny dopasowany rozkład | Średni do mocnego: największa dźwignia; żadna σ nie pasuje do wszystkich chmur; SBM wypada lepiej dla Cosmos 2251, Fengyun i Cosmos 1408 |
| 4 | Zależność błędu od wysokości (profil atmosfery, A/M zależne od rozmiaru lub materiału) | Słaby do średniego: wzorzec widoczny, przyczyny nie da się rozdzielić |
| 5 | Poziom gęstości lub Cd | Ograniczony: ×0,5–×2 to ok. ±6% sumy; nie tłumaczy Iridium ani Cosmos 1408 |
| 6 | Błąd orbit początkowych ±25 km | Mały: ok. ±2% sumy |
| — | Krok integracji, próg wejścia w atmosferę | Pomijalne |

Iridium 33 jest przeszacowane prawie we wszystkich wariantach. Hipoteza (niesprawdzona): inny skład materiałowy, więcej lekkich odłamków.

## Generator fragmentacji i orbit początkowych (31.12.2026)

Skrypt `tools/breakup_diagnostics.py`, tabele w `results/lifetime/breakup/`, 5 ziaren, jeden wątek. Silnik bez zmian: warianty `cf_*` podmieniają funkcje tylko w procesie diagnostycznym.

### Jak porównywano

- Rzeczywiste: wszystkie `* DEB` (NORAD ≤ 39000) z orbitą GCAT z pierwszego roku po zdarzeniu, **łącznie z tymi, które zeszły przed 2013**. Mediana opóźnienia orbity: 48–70 dni.
- Syntetyczne: przeniesione z chwili rozpadu do losowanych dat `ODate` rzeczywistych odłamków, z historycznym F10.7.
- Warianty: `legacy` (domyślny w badaniach), V1 (`parental` z pozostałościami), V2.

### Selekcja i wykrywalność

| Chmura | Skatalogowane | Orbita w 1. roku | z tego zeszły przed 2013 | Syntetyczne V2 na ziarno (przy `ODate`) |
|---|---:|---:|---:|---:|
| Iridium 33 | 597 | 493 | 111 | 402 |
| Cosmos 2251 | 1602 | 1164 | 205 | 651 |
| Fengyun-1C | 3377 | 2323 | 247 | 677 |

Pominięcie odłamków, które zeszły przed 2013, podnosi medianę perygeum o 4–30 km. Katalogowane później mają rozrzut półosi tylko nieco większy (o 5–37%), a w obu zbiorach rozrzut słabo zależy od rozmiaru. To nie tłumaczy różnicy 2–3 razy. Odłamków nigdy nieskatalogowanych nie da się ocenić.

### Orbity przy porównywalnych datach (katalog / V2)

| Chmura | Perygeum p50 [km] | Apogeum p90 [km] | Rozrzut a [km] | Rozrzut i [°] | Apogeum > 1000 km |
|---|---|---|---|---|---|
| Iridium 33 | 766 / 746 | 947 / 1469 | 46 / 132 | 0,065 / 0,16 | 5% / 26% |
| Cosmos 2251 | 694 / 740 | 988 / 1476 | 81 / 134 | 0,055 / 0,068 | 10% / 26% |
| Fengyun-1C | 782 / 818 | 1213 / 1283 | 97 / 90 | 0,38 / 0,31 | 30% / 24% |

Rozrzut to połowa przedziału p16–p84. Test Kołmogorowa-Smirnowa dla V2 daje D = 0,10–0,34 (dla nachylenia Fengyun 0,51, głównie przez przesunięcie: orbita w scenariuszu ma i = 98,6°, GCAT 98,85°). Półoś, mimośród i pełne percentyle są w `orbits.csv`.

**Wysokie perygeum:** generator nie ma systematycznego nadmiaru. Przy kołowej orbicie rodzica żaden odłamek nie może mieć perygeum powyżej punktu rozpadu. Mediana jest niższa dla Iridium, a wyższa dla Cosmos i Fengyun. Nadmiar dotyczy wysokich apogeów dla Iridium i Cosmos.

### Delta-v (rozrzut jednej składowej, m/s)

Z rozrzutu półosi (styczna) i nachylenia (normalna), tym samym estymatorem dla obu stron. Dla syntetycznych odtwarza rozrzut zadany w generatorze.

| Chmura | Katalog T / N | V1 T / N | V2 T / N | Czyste SBM T / N |
|---|---|---|---|---|
| Iridium 33 | 24 / 29 | 75 / 65 | 69 / 71 | 70 / 73 |
| Cosmos 2251 | 42 / 57 | 75 / 73 | 70 / 69 | 68 / 67 |
| Fengyun-1C | 50 / 57 | 50 / 49 | 46 / 47 | 71 / 70 |

Kierunki są izotropowe (mediany R, T, N bliskie zera), dla składowej radialnej nie ma niezależnej obserwacji. Składowa normalna Iridium i Cosmos zależy silnie od idealizowanej geometrii (cos u = 0,29 i −0,13).

### A/M, rozmiar, masa, delta-v, orbita (V2)

Korelacje Spearmana: A/M z delta-v ok. 0,68, z masą −0,76, z rozmiarem −0,05; rozmiar z delta-v −0,03. Górny kwartyl A/M ma medianę odrzutu ok. 140–210 m/s i apogeum p90 1800–2500 km. To cecha prawa SBM.

### Ograniczenia energii, pęd, limit, pozostałości

| Mechanizm | Wielkość |
|---|---|
| Budżet energii (ściąganie środków chmur) | przesunięcie 1–4 m/s, pomijalne |
| Korekcja pędu | pomijalna, poza udziałem w limicie dla Fengyun |
| Zastępcze pozostałości | bez wpływu na test zaniku |
| Limit prędkości, Iridium i Cosmos w V2 | nieaktywny |
| **Limit prędkości, Fengyun w V1 i V2** | **wszystkie odrzuty obu chmur skalowane przez 0,56–0,77** |

Naprawione w wariancie V3 (niżej). Ostatni wiersz to artefakt kodu (`_cloud_velocities`, gałąź bisekcji): jeden wylosowany odrzut 10–37 km/s przy limicie 10,5 km/s zmniejsza wszystkie pozostałe. Przypadkowo zbliża to Fengyun do katalogu.

Przy narodzinach odpada w V2 ok. 530 odłamków na zdarzenie Fengyun i 116 dla Iridium–Cosmos.

### Wpływ na czas życia (stan 2026, suma 3 chmur, katalog 2911)

| Wariant | Obiekty |
|---|---:|
| legacy / V1 / V2 | 3446 / 3428 / 3387 |
| V2 bez budżetu energii / bez centrowania / czyste SBM | 3402 / 3439 / 3465 |
| V2, odrzuty ×0,75 / ×0,5 | 3340 / 3272 |
| V2, A/M potasowane między orbitami | 3107 |
| V2, odrzuty ×0,5 i potasowane A/M | 3014 |
| rzeczywiste orbity, A/M SBM (test 2×2, 3 ziarna) | 2989 |

Ostatnich dwóch liczb nie traktować jako kalibracji: efekty nie są addytywne, a potasowanie nie jest modelem fizycznym.

### Ranking przyczyn w generatorze

| # | Przyczyna | Wielkość | Pewność |
|---:|---|---|---|
| 1 | Sprzężenie A/M z delta-v: wolne (niskie A/M) odłamki dostają najmniejsze odrzuty i zostają wysoko | −280 obiektów po rozłączeniu | Efekt zmierzony; czy prawo SBM jest tu błędne, nie wiadomo (brak A/M rzeczywistych odłamków) |
| 2 | Zbyt szeroki delta-v dla Iridium (2–3×) i Cosmos (1,2–1,7×) | −115 przy ×0,5 | Średnia do dużej |
| 3 | Idealizacja orbit rodziców (kołowe, inne i dla Fengyun) | nie zmierzona | Pewne, że istnieje |
| 4 | Selekcja i opóźnienie katalogowania | 4–30 km w perygeum | Ograniczone |
| 5 | Wspólne skalowanie przez limit (tylko Fengyun) | ok. +50–80 po usunięciu (oszacowanie pośrednie), czyli dalej od katalogu | Pewne (błąd kodu) |
| — | Budżet energii (+15), pozostałości (0), centrowanie pędu (nie do oddzielenia od limitu) | małe | Pomijalne |

Osobno: generator daje za mało obiektów (Fengyun ok. 3–5 razy). Test zaniku to ukrywa, bo normalizuje do stanu z 2020.

### Propozycje poprawek (niewdrożone)

1. **Limit prędkości dla pojedynczego fragmentu** zamiast wspólnego skalowania, z zachowaniem pędu chmury. Uzasadnienie: limit dotyczy prędkości fragmentu, więc jeden wyjątek nie powinien spowalniać pozostałych. Test: wstrzyknięty skrajny odrzut nie zmienia mediany reszty. Poprawka oddali Fengyun od katalogu; mimo to należy ją zrobić, osobno od kalibracji.
2. **Prawdziwe orbity rodziców w scenariuszach historycznych** (mimośród, nachylenie z GCAT). Zmiana danych walidacji, nie fizyki.
3. **Pomiar A/M rzeczywistych odłamków z tempa spadku** (historia TLE) i porównanie z ich początkowym delta-v. Rozstrzyga punkt 1 rankingu.
4. **Opcjonalne parametry czułości**: skala delta-v i nachylenie względem A/M (domyślnie SBM: 1 i 0,9). Uzasadnienie: jedno prawo statystyczne dla wszystkich zderzeń, a obserwowany rozrzut różni się między chmurami (24–57 m/s wobec ok. 70). Kalibrować na jednym zdarzeniu, sprawdzać na innym, nie dopasowywać do liczebności z 2026.

## V3: limit prędkości dla pojedynczego fragmentu (31.12.2026)

### Zmiana

| Element | Opis |
|---|---|
| Włączenie | `BreakupConfig(velocity_cap="per_fragment")`, klucz `velocity_cap` w scenariuszu, `study --v3` (scenariusz `catalogue_full_v3`, wyniki w `results/nine_v3`) |
| Domyślnie | `"common"`: dotychczasowy kod V1 i V2 |
| V3 | V2 plus limit per fragment |
| Algorytm | `fragmentation.limit_kicks`: najmniejsza (ważona masą) zmiana odrzutów, po której każdy fragment mieści się w limicie, a pęd chmury jest zerowy |
| Gdzie działa | przy losowaniu odrzutów (także zderzenia niekatastroficzne) i po odbudowie dwóch chmur |
| Bez zmian | budżet energii nadal skaluje **wszystkie** odrzuty (ograniczenie fizyczne); awaryjne skalowanie, gdy sam środek chmury przekracza limit; A/M, atmosfera, orbity rodziców |

Projekcja nie zwiększa energii kinetycznej. Gdy nic nie przekracza limitu, odrzuty są zwracane bez zmian. Nie ma żadnego parametru dobranego pod Fengyun.

**Odtwarzalność:** 135 przypadków `legacy`/V1/V2 (scenariusze, wtórne kolizje, surowy model) daje identyczne skróty przed i po zmianie. Skróty plików źródłowych jednak się zmieniły, więc surowych przebiegów zapisanych starym kodem (`results/nine_v2`) nie da się wznowić ani dołączyć do odtwarzania nowym kodem.

### Porównanie, te same ziarna 1–5

Tabele w `results/lifetime/v3/`. Iridium i Cosmos w V3 są identyczne z V2, bo limit 15 km/s tam nie działa. Różni się tylko Fengyun:

| Fengyun-1C | Katalog | V1 | V2 | V3 |
|---|---:|---:|---:|---:|
| Skala wspólna z limitu | | 0,56–0,77 | 0,56–0,67 | 1 |
| Fragmenty ograniczone po odbudowie chmur (na zdarzenie) | | — | — | 4,6 |
| Mediana / p90 delta-v [m/s] | | 64 / 286 | 59 / 255 | 92 / 390 |
| Rozrzut T / N z orbit [m/s] | 50 / 57 | 50 / 49 | 46 / 47 | 72 / 69 |
| Perygeum p10 / p50 [km] | 507 / 782 | 599 / 825 | 603 / 818 | 547 / 806 |
| Apogeum p50 / p90 [km] | 937 / 1213 | 889 / 1330 | 882 / 1283 | 906 / 1606 |
| Rozrzut a [km] / i [°] | 97 / 0,38 | 97 / 0,33 | 90 / 0,31 | 140 / 0,46 |
| Apogeum > 1000 km | 30% | 25% | 24% | 33% |
| KS: perygeum / apogeum / a / e / i | | 0,18 / 0,22 / 0,10 / 0,23 / 0,51 | 0,16 / 0,25 / 0,10 / 0,23 / 0,51 | 0,09 / 0,16 / 0,11 / 0,11 / 0,43 |
| Fragmenty na orbicie po rozpadzie | | 688 | 693 | 665 |
| Weszły w atmosferę przy narodzinach (całe zdarzenie) | | 536 | 531 | 558 |
| Stan 2026 (katalog 2220) | 2220 | 2390 | 2356 | 2405 |
| WAPE stanów | | 3,22% | 2,81% | 3,55% |

Suma trzech chmur w 2026 (katalog 2911): V1 3428, V2 3387, V3 3436. WAPE: 6,61% / 6,28% / 6,81%.

**Ocena:** zgodność czasu życia się pogorszyła, a rozrzut a, i oraz delta-v Fengyun jest teraz za duży, tak jak dla Iridium i Cosmos. Jednocześnie test KS poprawił się dla perygeum, apogeum, mimośrodu i nachylenia. V2 zbliżał się do części statystyk dzięki błędowi. Nie kompensowałem tego.

### Bilanse (maksimum z 5 ziaren, V3)

Masa: błąd ≤ 4,5·10⁻¹³ kg. Pęd: ≤ 1,3·10⁻¹² kg·km/s. Energia po zderzeniu / dostępna ≤ 1. Naruszeń limitu: 0.

### Testy

`tests/test_velocity_cap.py`: jeden skrajny odrzut (V2 zwalnia resztę, V3 nie), nierówne i dominujące masy, wiele odrzutów ponad limit, typy rodziców, wtórne kolizje (10, 4,5 i 0,5 km/s), opcje badania. Pełny zestaw: **608 passed**.

Nie uruchomiłem próby `study --v3` na pełnym katalogu (dane w `data/local`, których ta sesja nie czyta):

```powershell
uv run --frozen python -m kessler_sim.study --v3 --cases closed impact --seeds 1 --years 1 --workers 1 --fast --out results/nine_v3/smoke
```

Porównanie powtarza się poleceniem `breakup_diagnostics.py ... results/lifetime/v3 --variants v1 v2 v3`.

## Orbity rodziców w scenariuszach historycznych (31.12.2026)

### Dostępność danych

| Obiekt | Użyte: perygeum × apogeum [km], i | Źródło | Jak blisko zdarzenia |
|---|---|---|---|
| Iridium 33 | 774 × 780, 86,39° | GCAT | orbita z 1997, 12 lat przed |
| Cosmos 2251 | 781 × 806, 74,04° | GCAT | orbita z 1993, 16 lat przed |
| Fengyun-1C | 845 × 865, 98,6° | [NASA ODQN 11(2)](https://orbitaldebris.jsc.nasa.gov/quarterly-news/pdfs/odqnv11i2.pdf) | „przed testem”, zaokrąglone |
| Cosmos 1408 | 465 × 490, 82,6° | [NASA ODQN 26(1)](https://orbitaldebris.jsc.nasa.gov/quarterly-news/pdfs/odqnv26i1.pdf) | „przed testem”, zaokrąglone |

**Historycznych TLE nie pozyskano.** Sprawdzone strony CelesTrak i publikacje ich nie zawierają, a archiwum Space-Track wymaga konta. GCAT nie podaje węzła, argumentu perygeum ani anomalii. **Położenia rodziców i geometrii zderzenia nie da się więc zweryfikować**: są skonstruowane.

### Konstrukcja i przybliżenia (`tools/historical_orbits.py`)

- Szerokość, długość i gałąź (wstępująca/zstępująca) punktu spotkania jak w starych scenariuszach.
- Anomalia prawdziwa w chwili zdarzenia nieznana: domyślnie 90°, czułość 0/180/270°.
- Orbit nie dopasowywano do siebie. Iridium i Cosmos dzieli 7–26 km w punkcie zderzenia.
- **Kod rozpadu umieszcza wszystkie fragmenty w pozycji cięższego rodzica (Cosmos)**, więc chmura Iridium jest sztucznie przesunięta o tę odległość.
- ASAT: interceptor nie jest skatalogowanym satelitą. Fengyun: jak dotąd 600 kg, przeniesiony w nową pozycję celu. Cosmos 1408: interceptor 20 kg, tor stromy (założenie), promień celu 1,6 m z długości GCAT, szerokość rozpadu nieznana (4 warianty), czas 02:50 UTC z GCAT („0250?”).
- Masy i promienie w Iridium, Cosmos i Fengyun bez zmian, żeby mierzyć tylko orbity (ODQN podaje dla Fengyun 960 kg, scenariusz ma 880 kg).

Nowe scenariusze: `iridium_cosmos_2009_gcat`, `fengyun_1c_2007_odqn`, `cosmos_1408_2021_odqn`. Stare bez zmian.

Geometria: prędkość względna 11,577 km/s (stary 11,583), kąt przecięcia 101,8° (Kelso opisuje „prawie pod kątem prostym”); Fengyun 8,073 km/s (stary 8,074).

### Rozdzielony wpływ orbit i limitu (ziarna 1–5)

Obiekty na orbicie w 2026:

| Wariant | Iridium | Cosmos | Fengyun | Suma | WAPE |
|---|---:|---:|---:|---:|---:|
| Katalog | 106 | 585 | 2220 | 2911 | |
| V2 | 235 | 796 | 2356 | 3387 | 6,28% |
| V2 + limit V3 | 235 | 796 | 2405 | 3436 | 6,81% |
| V2 + orbity | 244 | 807 | 2345 | 3396 | 6,44% |
| V3 (orbity i limit) | 244 | 807 | 2396 | 3447 | 6,85% |

Limit: +49 do +51 obiektów. Orbity: +9 do +11. Faza 0–270° zmienia sumę w zakresie 3437–3458. **Żadna poprawka nie zbliża czasu życia do katalogu.**

Orbity przy porównywalnych datach (katalog / V2 / V3 z orbitami):

| Wielkość | Iridium | Cosmos | Fengyun |
|---|---|---|---|
| Perygeum p50 [km] | 766 / 747 / 771 | 694 / 740 / 751 | 782 / 818 / 801 |
| Apogeum p90 [km] | 947 / 1469 / 1515 | 988 / 1476 / 1496 | 1213 / 1283 / 1606 |
| Mimośród p50 | 0,0047 / 0,0121 / 0,0129 | 0,0106 / 0,0124 / 0,0124 | 0,0147 / 0,0087 / 0,0132 |
| Nachylenie p50 [°] | 86,38 / 86,40 / 86,39 | 74,03 / 74,04 / 74,04 | 98,97 / 98,62 / 98,64 |
| Rozrzut delta-v T/N [m/s] | 24/29 → 70/71 | 42/57 → 70/70 | 50/57 → 72/69 |
| KS perygeum (V2 → V3 z orbitami) | 0,21 → 0,41 | 0,23 → 0,34 | 0,16 → 0,12 |
| KS apogeum | 0,22 → 0,30 | 0,23 → 0,40 | 0,25 → 0,16 |
| Fragmenty V2 → V3 z orbitami (katalog, 1. rok) | 402 → 406 (493) | 651 → 652 (1164) | 677 → 643 (2323) |

Dla Iridium i Cosmos rozkłady wysokości się pogorszyły. Dla Fengyun poprawa pochodzi z limitu, nie z orbit; nachylenie różni się nadal o ok. 0,3° od mediany katalogu. Bilanse bez naruszeń (masa ≤ 4,5·10⁻¹³ kg, pęd ≤ 1,3·10⁻¹² kg·km/s).

### Cosmos 1408: prognoza bez dopasowania

Stan liczony od 698 obiektów w 2022; zakres z 4 szerokości rozpadu:

| Rok | 2022 | 2023 | 2024 | 2025 | 2026 |
|---|---:|---:|---:|---:|---:|
| Katalog | 698 | 157 | 29 | 7 | 3 |
| Generator V3 | 698 | 256–269 | 86–95 | 29–33 | 18–21 |

| Orbity w 1. roku | Katalog | V3 |
|---|---:|---:|
| Perygeum / apogeum p50 [km] | 443 / 527 | 447–454 / 527–542 |
| Apogeum p90 [km] | 829 | 1226–1264 |
| Rozrzut a [km] | 79 | 130–134 |
| Rozrzut i [°] (zależy od nieznanej szerokości) | 0,17 | 0,22–0,38 |

V2 daje praktycznie to samo (limit prawie nie działa). Ponownie widać zbyt szerokie delta-v. Te liczby **nie posłużyły do żadnego wyboru parametrów**, ale Cosmos 1408 był już oglądany wcześniej i nie jest ślepym testem.

Tabele: `results/lifetime/orbits/`.

### Jak zweryfikować geometrię, gdy będą TLE

Pobierz ze Space-Track TLE sprzed zdarzenia (NORAD 24946 i 22675; 25730; 13552) do jednego pliku i uruchom:

```powershell
uv run --frozen python tools/historical_orbits.py check sciezka.tle --event iridium_cosmos_2009
```

Narzędzie propaguje SGP4 do chwili zdarzenia i podaje wysokość, najbliższe zbliżenie i prędkość względną.

### Próba integracyjna `study --v3` (do wykonania przez Ciebie)

Nieuruchomiona: pełny katalog leży w `data/local`, którego reguły tej sesji nie pozwalają czytać. W PowerShell, po zbudowaniu akceleratora jak wyżej:

```powershell
$env:PATH = "C:\msys64\mingw64\bin;$env:PATH"
uv run --frozen python -m kessler_sim.study --v3 --cases closed impact --seeds 1 --years 1 --workers 1 --fast --out results/nine_v3/smoke
```

## Ograniczenia diagnostyki oporu

- Test 2×2 nie jest addytywny. Orbity rzeczywiste pochodzą z dat GCAT (mogą być lata po rozpadzie i obejmują tylko skatalogowane obiekty), syntetyczne z chwili rozpadu. Podmiana A/M rozrywa sprzężenie z delta-v. Użyto 3 ziaren.
- Porównanie z SBM wykonano po obejrzeniu wyników. Cosmos 1408 nie jest ślepym testem.
- Dobra suma trzech chmur wynika częściowo z kompensacji błędów.
- Nie badano: Ap i burz geomagnetycznych, rotacji atmosfery, ciśnienia promieniowania, zmiennego Cd i orientacji.

## Testy (stan bieżący)

Pełny zestaw: **621 passed**. 135 przypadków `legacy`/V1/V2 identycznych jak przed V3.

## Model A/M z TLE i liczebność (31.12.2026)

`am_laws` w scenariuszu (klasa rodzica `am_class`; `shift`, `width`, `size_slope` względem mieszanki NASA): **eksperymentalne, nieprzyjęte**. Kalibracja: `tools/calibrate_am.py`, tabele `results/lifetime/am/`. Kryteria A1–A3 zapisane w skrypcie przed uruchomieniem. Pierwszy przebieg miał błędną definicję cenzurowania i został odrzucony.

- Klasy z kształtu GCAT: „panel” (Iridium, Fengyun), „cylinder” (Cosmos 2251, 1408). Dopasowania: panel `shift +0,6`; cylinder `−0,15`, `width 0,8`; wspólne `−0,1`, `0,9`.
- Klasy: kalibracja dobra (`W` A/M 0,70→0,14 i 0,25→0,09), ale **transfer na Fengyun zawodzi** (mediana 0,36 wobec 0,12). Kształt nie przewiduje A/M.
- Wspólne prawo: poprawia Cosmos i 1408, pogarsza Iridium (0,70→0,81).
- Zależności od wielkości (z RCS) nie da się wyznaczyć: przedziały obejmują zero.
- Wyższe A/M przy sprzężeniu SBM `0,9·χ` rozsadza delta-v, choć w danych chmura o wyższym A/M (Iridium) ma mniejszy rozrzut prędkości.
- **Zostaje A/M z NASA SBM.** Nic nie zamrożono, Microsat-R nie pobrano. Błąd pędu ≤ 1e-8; bilanse masy i energii w `tests/test_am_law.py`.

Liczebność: ograniczenie masy usuwa ≈0 fragmentów (1224 z 1224), próg 0,1 m obejmuje ok. 90% katalogu (rozmiar z RCS). Fragmenty ≥0,2 m: Iridium+Cosmos 563 w katalogu wobec 370 z SBM, Fengyun 580 wobec 186–374; ≥0,1 m: 2066 wobec 1211 i 3099 wobec 1223. **Nie znaleziono błędu implementacji** dającego niedobór; to ograniczenie prawa SBM dla tych zdarzeń. Poprawiona tylko masa Fengyun w scenariuszu z TLE (880→958 kg, GCAT). Udział interceptora (600 kg) w fragmentach spada od razu; przydział proporcjonalny do mas pozostaje hipotezą modelu.

## Kalibracja na historycznych TLE (31.12.2026)

Narzędzia: `tools/tle_analysis.py`, `tools/calibrate_dv.py`. Tabele: `results/lifetime/dv/tle/`. **Model nie został przyjęty; nic nie zamrożono, Microsat-R nie pobrano.**

- Próbka: obiekty z TLE w 1. roku: Iridium 231/300, Cosmos 207/300, Fengyun 197/300, Cosmos 1408 197/200. Brakujące skatalogowano później; nie są traktowane jako spalone.
- Geometria Iridium–Cosmos z TLE: mijanka 0,71 km w opublikowanej chwili (1σ wzdłuż toru 0,4–0,8 km), TCA −0,01 s, 11,647 km/s, 102,5°.
- Efektywne A/M (Cd = 2,2), mediana: Iridium 0,29, Cosmos 0,080, Fengyun 0,12, Cosmos 1408 0,053; SBM w modelu 0,11–0,13 dla wszystkich.
- Obrót + Ap: A/M wyższe o 2–18%, jakość dopasowania bez zmian.
- Nachylenie `log|Δv_T|`–`log A/M`: 0,21 / 0,14 / 0,21 (Iridium, Cosmos, Fengyun), 1408: 0,61; SBM tym samym estymatorem 0,61 / 0,71. Poprawka na szum A/M zmienia je o ≤ 0,02.
- Prognoza z A/M dopasowanym na 1. roku, 2026 (żyje: przewidziane / SATCAT): Iridium 48/37, Cosmos 82/77, Fengyun 125/128, 1408 1/1. Dotyczy obiektów żyjących po roku i z wyznaczalnym A/M.

Kalibracja: M (`explosion_fraction = 0,9`) spełnia K1, K3, K4, N2, nie spełnia K2 (zbyt wąski `Δi` Cosmosa: 0,72; `Δa` Iridium 1,46). SP ma najmniejszy błąd, ale nie spełnia K2 i K4. Progów nie zmieniano.

Następny problem: A/M w SBM nie zależy od obiektu (Iridium 0,29 wobec 0,11), a to ono steruje czasem życia.

## Implementacja: obrót atmosfery, Ap, prawo delta-v (31.12.2026)

Wszystko opcjonalne i domyślnie wyłączone. 641 testów przeszło; 135 przypadków legacy/V1/V2 bez zmian.

- `DragConfig(corotation=True, ap="series" | liczba)`: Python i C++ (`advance_ext`). Zmianę nachylenia od obrotu pominięto.
- Dane: `data/raw/solar/ap_obs.csv` (CelesTrak SW-All.csv, SHA-256 `17e595b40b3ae6c2…`), `msis_density_f107_ap.csv` (NRLMSIS 2.1).
- `dv_law` w scenariuszu (`slope`, `level_shift`, `explosion_fraction`): **niezwalidowane**.
- Czas życia, chmury V3, 2026 (katalog 2911): bez zmian 3436, obrót 3434, Ap 3458, oba 3454. Na orbitach GCAT: 3011 / 3012 / 3049 / 3045. Efekt ≤ 1,3%.
- Dopasowane A/M obiektów pełnego katalogu liczone jest bez obrotu i Ap; w badaniach na pełnym katalogu tych opcji nie włączać bez ponownego dopasowania. `study.py` nie ma jeszcze takich flag.

Kalibracja tymczasowa na GCAT (`tools/calibrate_dv.py`), `W` Δa / Δi: SBM 2,03/1,37 (Iridium), 1,46/0,71 (Cosmos); prawo eksplozji 0,49/0,16 i 0,52/0,38. **Żaden wariant nie spełnia K2**, nic nie zamrożono. W rodzinie SP optimum leży na brzegu siatki (`Δ = −0,4`).

Kalibrację na TLE opisuje sekcja wyżej.

## Zamknięcie etapu kalibracji

Etap zamknięty: modele delta-v i A/M pozostają opcjonalne i nieprzyjęte, domyślna fizyka to NASA SBM. Test Microsat-R nie został uruchomiony. Tabele w `results/lifetime/` i dane Space-Track są tylko lokalne (nie ma ich w repozytorium).

## Integracja V3 z dziewięcioma badaniami (31.12.2026)

`--v3` to teraz: limit na fragment, obracająca się atmosfera, Ap, A/M katalogu przeliczone do tej atmosfery. Polecenia i tabela różnic: [V3_RUN.md](V3_RUN.md). Sprawdzone na syntetycznym katalogu i syntetycznych TLE: pełny łańcuch (34 przebiegi po 100 lat i wszystkie narzędzia), zapis i wznawianie, bilanse, Python = C++. 655 testów, 135 przypadków V1/V2 bez zmian. **Na prywatnym katalogu niczego nie uruchomiono.**

## Powtórzenie

```powershell
$env:PATH = "C:\msys64\mingw64\bin;$env:PATH"
$run = "import sys,runpy; sys.path.insert(0,'tools'); s=sys.argv.pop(1); sys.argv[0]=s; runpy.run_path(s, run_name='__main__')"
$in = "results/lifetime/input"
uv run --frozen python -I -c $run tools/cohort_orbits.py $in/satcat.csv $in/gcat.tsv results/lifetime/cache/check.npz
uv run --frozen python -I -c $run tools/cohort_score.py results/lifetime/cache/check.npz results/lifetime/repro
uv run --frozen python -I -c $run tools/cohort_sensitivity.py results/lifetime/cache/check.npz results/lifetime/repro
uv run --frozen python -I -c $run tools/cohort_transfer.py $in/satcat.csv $in/gcat.tsv results/lifetime/repro
uv run --frozen python -I -c $run tools/breakup_diagnostics.py $in/satcat.csv $in/gcat.tsv results/lifetime/cache/breakup results/lifetime/breakup
$b = "$in/satcat.csv","$in/gcat.tsv","results/lifetime/cache/breakup"
uv run --frozen python -I -c $run tools/breakup_diagnostics.py @b results/lifetime/orbits --variants v2 v3 v2_orbit v3_orbit v3_orbit_nu0 v3_orbit_nu180 v3_orbit_nu270
uv run --frozen python -I -c $run tools/breakup_diagnostics.py @b results/lifetime/orbits --cosmos1408
uv run --frozen python -I -c $run tools/lifetime_diagnostics.py $in/satcat.csv $in/gcat.tsv results/lifetime/cache/check.npz results/lifetime/diagnostics --workers 12
```

Skrypt diagnostyczny wznawia pracę z `results/lifetime/cache/`. Pamięć podręczna nie sprawdza wersji kodu ani danych: po ich zmianie usuń pliki `diag_*.npz` oraz tabele w `diagnostics/`.
