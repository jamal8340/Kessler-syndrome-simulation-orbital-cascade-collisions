# Dziewięć badań środowiska orbitalnego

W każdym z 17 wariantów wykonano 10 przebiegów po 100 lat. Porównania pokazują skutki zmiany założeń. Rekonstrukcja dwóch historycznych chmur ujawnia błąd tempa zaniku, dlatego dokładna liczba przyszłych zderzeń pozostaje niepewna.

## Jak czytać wyniki

Wszystkie serie stulecia zaczynają się 600 s po epoce katalogu z 30 grudnia 2026 r. o 21:34:34 UTC. Wykorzystano 32 598 unikalnych obiektów GP. Wyniki porównujemy parami dla tych samych ziaren od 1 do 10. Znak ± oznacza odchylenie standardowe między przebiegami. W nawiasach kwadratowych podano orientacyjne 95% przedziały t dla średnich różnic w parach. Nie uwzględniają błędu modelu ani wielu porównań. Kolizje i odłamki liczymy narastająco na wszystkich orbitach. Pomijamy wymuszone zdarzenia w liczbie zderzeń. W tabelach populacji LEO liczymy obiekty o średnicy zastępczej ≥10 cm i średniej wysokości do 2000 km. G2+ to zdarzenia z udziałem produktu wcześniejszej kolizji, G3+ wymaga kolejnej generacji. Korekta klasyfikacji rodziców RB/SC: ponownie obliczono warianty z wymuszoną kolizją oraz izolowaną chmurę. Warianty bez wymuszonej kolizji zachowano z poprzedniej wersji, ponieważ nie wykonują zmienionej funkcji. Oryginalne skróty i tryby obliczeń znajdują się w source_groups w manifest.json. Użyto obu implementacji (Python i C++); zgodność sprawdzono w krótkim teście, lecz nie gwarantuje ona identyczności stuletnich realizacji.

## 1. Populacja bez nowych startów

**Jak zmienia się liczba obiektów na orbicie w ciągu stulecia?**

Na początku model obejmuje 27 546 obiektów ≥10 cm na LEO. Po 100 latach pozostaje średnio 13 920. Między 25. a 100. rokiem wzrost występuje w 7 z 10 prób. Średnia zmiana w tym okresie wynosi 1 615 obiektów.

![Populacja bez nowych startów](figures/01.svg)

| Rok | LEO ≥10 cm | Wszystkie orbity | Zderzenia | G2+ | Nowe odłamki | Wejścia w atmosferę | Usunięcia po misji |
|---|---|---|---|---|---|---|---|
| 10 | 12 320 ± 1 333 | 17 351 | 5,1 ± 3,0 | 0,3 | 3 628 | 4 968 | 13 890 |
| 25 | 12 305 ± 1 702 | 17 364 | 9,3 ± 4,5 | 0,7 | 6 152 | 7 473 | 13 890 |
| 50 | 12 941 ± 2 506 | 17 846 | 14,9 ± 4,6 | 2,2 | 10 094 | 10 923 | 13 890 |
| 100 | 13 920 ± 3 009 | 18 966 | 27,3 ± 8,0 | 7,5 | 17 147 | 16 837 | 13 890 |

Ubytek w pierwszych latach zależy od założenia o zakończeniu misji i skuteczności usuwania. Kryterium dwóch dekad wzrostu z katastroficznymi zderzeniami potomnymi spełnia 2 z 10 prób. To pomocnicze kryterium. Nie pozwala stwierdzić, że kaskada jest samopodtrzymująca.

## 2. Jedna duża kolizja

**Czy znaczenie jednego zdarzenia zależy od wysokości?**

Do katalogu dodano dwa ciała o masach 9 t i 1 t. Zderzają się przy 10 km/s. Po 100 latach z pierwotnej chmury na 800 km pozostaje średnio 690 odłamków. Z tą chmurą wiąże się średnio 1,4 dalszych zderzeń.

![Jedna duża kolizja](figures/02.svg)

| Wysokość | Odłamki na starcie | Czas do 100 lat [lata] | Zderzenia losowe | Potomne z chmury | Δ LEO 10 lat | Δ 25 lat | Δ 50 lat | Δ 100 lat |
|---|---|---|---|---|---|---|---|---|
| 500 km | 3 722 ± 78 | 2,4 ± 0,2 | 30,4 ± 7,1 | 0,9 | 217 | 183 | 497 | 941 |
| 800 km | 4 165 ± 60 | 38,7 ± 1,6 | 24,4 ± 5,1 | 1,4 | 1 819 | 1 846 | 1 090 | −828 |
| 1000 km | 4 324 ± 49 | 71,4 ± 1,1 | 30,0 ± 7,0 | 2,7 | 2 876 | 3 335 | 3 105 | 2 718 |

Δ oznacza różnicę w liczbie obiektów ≥10 cm na LEO względem odniesienia, łącznie z dalszymi skutkami zderzeń. Na 800 km różnica po stuleciu wynosi −828 [−2 918 do 1 261]. Przedział obejmuje zero, więc kierunek różnicy jest niepewny. Czas życia to średnia z min(czas do zniknięcia, 100 lat). Punkty na wykresie łączą kolejne pomiary.

## 3. Rekonstrukcja Iridium 33 i Cosmos 2251

**Czy model odtwarza obie chmury z 10 lutego 2009 roku?**

Równanie liczebności NASA SBM dla 1460 kg daje 1 211 odłamków ≥10 cm. Po ograniczeniu masy i odrzuceniu niedozwolonych orbit symulator śledzi średnio 1 093,3 ± 9,8. Zestawienie NASA ze stycznia 2016 obejmuje 2296 skatalogowanych do tego czasu odłamków, z czego 1505 pozostawało na orbicie.

![Rekonstrukcja Iridium 33 i Cosmos 2251](figures/03.svg)

| Chmura | Model na starcie | I 2013 | I 2016 | XI 2026 | 2026 / 2016 | Mediana h [km] | D KS dla h |
|---|---|---|---|---|---|---|---|
| Iridium 33 | 419 | 479 / 350 | 364 / 317 | 108 / 242 | 29,7% / 76,0% | 726,6 / 775,6 | 0,41 |
| Cosmos 2251 | 674 | 1342 / 582 | 1141 / 529 | 580 / 411 | 50,8% / 77,7% | 734,7 / 788,6 | 0,30 |

W parach podano katalog / model. Wiersze TLE dotyczą wyłącznie DEB. Po uwzględnieniu obu identyfikatorów macierzystych byłoby 109 i 581 wpisów. W obu chmurach liczba obiektów w modelu spada zbyt wolno. Niedoszacowanie liczby odłamków Cosmos i przeszacowanie liczby odłamków Iridium częściowo się znoszą. Współczynnik D KS mierzy maksymalną różnicę dystrybuant wysokości średnich w 2026 roku. Zero oznacza identyczne rozkłady. Zmiany wykrywalności ograniczają porównanie.

## 4. Unikanie zderzeń

**Jak zmiana skuteczności manewrów wpływa na długoterminową ewolucję?**

Bez unikania przypada średnio 301,9 zderzeń, z czego 279,8 w pierwszej dekadzie. Przy redukcji o 99,9% w obu typach par średnia za stulecie to 22,2.

![Unikanie zderzeń](figures/04.svg)

| Redukcja | Zderzenia | Pierwsze 10 lat | G2+ | G3+ | Nowe odłamki | LEO ≥10 cm po 100 latach |
|---|---|---|---|---|---|---|
| 0% | 301,9 ± 32,4 | 279,8 | 131,9 ± 20,7 | 22,3 | 165 691 | 14 729 ± 4 926 |
| 50% | 149,3 ± 14,2 | 126,7 | 46,1 ± 7,4 | 5,0 | 92 534 | 13 740 ± 4 148 |
| 90% | 44,0 ± 9,0 | 22,5 | 8,2 ± 3,9 | 0,5 | 32 959 | 14 438 ± 2 597 |
| 99% | 29,6 ± 9,6 | 5,0 | 9,3 ± 6,2 | 1,6 | 18 253 | 14 114 ± 3 678 |
| 99,9% | 22,2 ± 5,5 | 2,8 | 5,5 ± 2,1 | 0,4 | 13 910 | 12 856 ± 2 852 |

W teście na zamrożonym katalogu 92,1% surowej intensywności I-CUBE przypada na pary sterowalnych obiektów z tej samej rozpoznanej konstelacji. Bez unikania przeliczenie prawdopodobieństw dla 6 próbek rocznie daje 67,9 zdarzeń na rok, a z wagami dobowymi 79,4. Model nie odtwarza koordynacji faz przez operatora. Wysokie wartości przy braku unikania są wynikiem scenariusza skrajnego. Odniesienie ma dwie różne redukcje, 90% i 99,9%, więc nie jest punktem tej serii.

## 5. Globalna utrata kontroli

**Czym różni się utrata unikania od całkowitej awarii?**

Awaria wyłącza unikanie, utrzymywanie orbity i planowe usuwanie u wszystkich 16 760 sterowalnych satelitów obecnych po odrzuceniu niskich perygeów. Zmiana liczby zderzeń względem odniesienia to 33,7 [23,1 do 44,3]. Przedział dla tej pary wariantów leży po jednej stronie zera. Nie obejmuje niepewności modelu.

![Globalna utrata kontroli](figures/05.svg)

| Wariant | Zderzenia | Δ LEO od startu | G2+ do 100 lat | Czekanie G2+ [lata] | Czekanie G3+ [lata] | Usunięcia po misji |
|---|---|---|---|---|---|---|
| Odniesienie | 27,3 ± 8,0 | −13 626 | 10/10 | 32,1 ± 25,6 | 80,2 ± 24,1 | 13 890 |
| Bez unikania | 301,9 ± 32,4 | −12 817 | 10/10 | 0,3 ± 0,1 | 1,0 ± 0,3 | 13 528 |
| Awaria globalna | 61,0 ± 13,1 | −5 207 | 10/10 | 11,3 ± 8,6 | 75,3 ± 24,3 | 0 |
| Awarie 5% rocznie | 26,9 ± 8,3 | −13 910 | 10/10 | 26,8 ± 16,4 | 84,9 ± 26,5 | 12 072 |

Po utracie kontroli satelity na niskich orbitach mogą szybciej wejść w atmosferę. Wariant stopniowy zwiększa roczne prawdopodobieństwo awarii z 1% do 5% dla sterowalnych satelitów LEO w trakcie misji. Czekanie to średni czas do pierwszej kolizji danej lub dalszej generacji, ograniczony do stulecia. Próba bez zdarzenia wnosi 100 lat ekspozycji. Rozkład na wysokościach podano w shells_summary.csv.

## 6. Aktywność Słońca

**Jak zmienia się czas przebywania odłamków na orbicie?**

Średni czas życia mierzony przez maksymalnie 100 lat spada z 57,8 ± 1,6 roku przy niskiej aktywności do 19,4 ± 1,0 roku przy wysokiej. Przy silniejszym ogrzewaniu górna atmosfera rozszerza się, co zwiększa opór na danej wysokości.

![Aktywność Słońca](figures/06.svg)

| Aktywność | Czas chmury [lata] | Pozostało z chmury | Wejścia w atmosferę | Zderzenia | LEO po 25 l. | Po 50 l. | Po 100 l. |
|---|---|---|---|---|---|---|---|
| Niska | 57,8 ± 1,6 | 1 550 | 12 990 | 31,8 ± 7,5 | 14 568 | 16 655 | 18 837 |
| Nominalna | 38,7 ± 1,6 | 690 | 16 837 | 27,3 ± 8,0 | 12 305 | 12 941 | 13 920 |
| Wysoka | 19,4 ± 1,0 | 169 | 18 438 | 16,9 ± 4,3 | 10 352 | 8 571 | 7 945 |

Wykres i dwie pierwsze miary dotyczą osobnej chmury bez dalszych zderzeń, identycznej w trzech wariantach dla danego ziarna. Pozostałe kolumny dotyczą pełnego katalogu bez wymuszonej kolizji. Krzywe NASA MSFC P5, P50 i P95 po 2041 roku powtarzają ostatni cykl. Nie wyznaczają przedziału prognozy stulecia.

## 7. Wysokość i częstość kolizji

**Czy największa populacja oznacza największą częstość zdarzeń na jednostkę ekspozycji?**

Najwięcej obiektów przebywa średnio w paśmie 700–900 km. Najwyższa częstość po uwzględnieniu ekspozycji wynosi 3,20 zdarzenia na 100 tys. obiektolat w paśmie 300–500 km. Dla różnicy częstości między 300–500 a 700–900 km orientacyjny przedział 95% wynosi od −1,01 do 1,99. Ranking tych dwóch pasm nie jest rozstrzygnięty.

![Wysokość i częstość kolizji](figures/07.svg)

| Pasmo [km] | Obiekty średnio | Na 10⁹ km³ | Obiektolata łącznie | Zderzenia łącznie | Na 100 tys. | Czas do 20 l. |
|---|---|---|---|---|---|---|
| 300–500 | 593 | 5,15 | 593 268 | 19 | 3,20 | 3,8 |
| 500–700 | 1 693 | 13,86 | 1 692 526 | 20 | 1,18 | 6,8 |
| 700–900 | 4 673 | 36,15 | 4 672 728 | 130 | 2,78 | 14,6 |
| 900–1100 | 3 071 | 22,49 | 3 070 870 | 72 | 2,34 | 17,5 |
| 1100–1300 | 1 393 | 9,67 | 1 393 095 | 5 | 0,36 | 18,4 |
| 1300–2000 | 2 482 | 4,38 | 2 482 136 | 27 | 1,09 | 18,4 |

Przedziały na wykresie wyznaczono metodą bootstrap, losując ze zwracaniem całe przebiegi. Każde zdarzenie liczymy raz. Mianownik szacujemy z chwilowych pozycji wszystkich śledzonych obiektów w losowych próbkach czasu. Wskaźnik opisuje pasmo, a ryzyko konkretnego satelity zależy też od jego orbity, rozmiaru i sterowalności. Czas do 20 lat to średni czas życia odłamków utworzonych w paśmie w pierwszych 80 latach, przy 20 latach obserwacji każdej chmury. Znak — oznacza brak pełnej kohorty.

## 8. Porównanie CUBE i I-CUBE

**Jak wybór sąsiedztwa zmienia oszacowanie liczby zderzeń?**

Różnica CUBE minus I-CUBE 20 km wynosi −7,2 [−14,3 do −0,1] zderzeń w stuleciu. Przedział dla tej pary wariantów leży po jednej stronie zera. Nie obejmuje niepewności modelu.

![Porównanie CUBE i I-CUBE](figures/08.svg)

| Metoda | Zderzenia | Min–maks | Nowe odłamki | LEO po 100 latach | G2+ | Katastroficzne na LEO / rok |
|---|---|---|---|---|---|---|
| I-CUBE 20 km | 27,3 ± 8,0 | 12–43 | 17 147 | 13 920 ± 3 009 | 7,5 | 0,163 |
| CUBE 32,24 km | 20,1 ± 5,7 | 8–27 | 11 332 | 11 269 ± 2 053 | 4,2 | 0,109 |
| I-CUBE 15 km | 25,4 ± 6,9 | 14–35 | 15 100 | 13 251 ± 2 479 | 7,5 | 0,148 |

Porównano sześcian i kulę o tej samej objętości oraz mniejszą kulę. Na zamrożonym katalogu I-CUBE 20 km daje 0,336 oczekiwanych katastroficznych kolizji LEO rocznie przy 6 próbkach i 0,341 przy przeliczeniu dobowym. To kontrola wagi czasowej na tych samych stanach, bez zmian populacji. Żadna z dwóch metod nie odtwarza rzeczywistej koniunkcji.

## 9. Rozbudowa megakonstelacji

**Co dzieje się po dekadzie intensywnych startów?**

Przy 3000 nowych satelitów rocznie przez 10 lat model daje średnio 8,0 zderzeń w pierwszej dekadzie. Różnica po 100 latach względem wariantu bez startów wynosi 9,3 [1,2 do 17,4] zderzeń. Przedział dla tej pary wariantów leży po jednej stronie zera. Nie obejmuje niepewności modelu.

![Rozbudowa megakonstelacji](figures/09.svg)

| Nowe satelity | Wprowadzone | LEO po 10 latach | Po 25 latach | Po 100 latach | Zderzenia | Nowe odłamki | G2+ |
|---|---|---|---|---|---|---|---|
| Brak | 0 | 12 320 | 12 305 | 13 920 | 27,3 ± 8,0 | 17 147 | 7,5 |
| 1500 rocznie | 15 000 | 22 587 | 12 366 | 13 716 | 29,9 ± 9,0 | 18 120 | 8,5 |
| 3000 rocznie | 30 000 | 33 145 | 13 529 | 15 171 | 36,6 ± 10,6 | 22 396 | 10,9 |

Nowe obiekty są losowane z katalogu sterowalnych satelitów LEO. Losowe położenia węzłów i fazy pomijają skoordynowane płaszczyzny, separację i prawdziwe harmonogramy. Wynik dotyczy hipotetycznego wzrostu populacji.

## Kontrola wyników

Sprawdzono bilans liczby obiektów w 17 170 zapisach rocznych. Przeanalizowano 9 077 zdarzeń losowych i 30 wymuszonych. Liczba zdarzeń z podniesionym progiem fragmentacji wynosi 0. Odrzucone losowania z powodu wykorzystania jednego obiektu w dwóch zdarzeniach w tej samej próbce to 12. Liczba par z intensywnością co najmniej 1 w kroku wynosi 1. Użyto ograniczonego prawdopodobieństwa Poissona. Porównanie rocznego przebiegu w Pythonie i z akceleratorem dla ziarna 1 dało ten sam zbiór 30 831 obiektów na końcu. Największa różnica czasów wejścia w atmosferę wyniosła 5,4 µs. Zgodność implementacji i zachowanie bilansów nie usuwają błędu względem obserwacji. W dodatkowym teście badania 3 porównano półoś wielką po 48,4 dniach dla 668 odłamków widocznych w obu katalogach. Model oporu z parametrami oszacowanymi z wcześniejszych TLE miał mniejszy błąd od liniowej ekstrapolacji zmiany półosi dla 585 obiektów. Dla IRIDIUM 33 mediana błędu bezwzględnego wyniosła 302 m w modelu i 350 m przy ekstrapolacji, a średnia odpowiednio 913 i 802 m. Dla COSMOS 2251 mediana błędu bezwzględnego wyniosła 194 m w modelu i 229 m przy ekstrapolacji, a średnia odpowiednio 950 i 601 m. Duże odchylenia części orbit pogarszają średnią. Test dotyczy obiektów nadal katalogowanych, nie samego procesu fragmentacji.

## Źródła

- [NASA ODQN 17(1), s. 5 · styczeń 2013](https://www.orbitaldebris.jsc.nasa.gov/quarterly-news/pdfs/odqnv17i1.pdf)
- [NASA ODQN 20(1–2), s. 6 · dane ze stycznia 2016](https://www.orbitaldebris.jsc.nasa.gov/quarterly-news/pdfs/odqnv20i1-2.pdf)
- [CelesTrak · historyczna aktywność słoneczna](https://celestrak.org/SpaceData/SW-All.csv)
- [NASA MSFC · scenariusze F10.7](https://www.nasa.gov/solar-cycle-progression-and-forecast/)
