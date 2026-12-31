# V3 — zamknięcie: porównanie V1, V2 i V3

Data zestawienia: 31.12.2026. Fizyka bez zmian; żadnej symulacji nie powtórzono, katalogów `results/` nie nadpisano.

## Wnioski w skrócie

- **Stabilne (ten sam znak i przedział 95% poza zerem w V1, V2 i V3):** unikanie zderzeń silnie ogranicza ich liczbę; globalna utrata kontroli zwiększa liczbę zderzeń i populację LEO; aktywność Słońca zmienia populację i czas życia chmury; 3000 nowych satelitów rocznie zwiększa liczbę zderzeń.
- **V2 wobec V1:** mniej obiektów i zderzeń w scenariuszu odniesienia po 100 latach.
- **V3 wobec V2:** wyraźnie dłuższy czas życia nowej chmury (800 km: +2,5 roku). Dla wyniku stulecia w scenariuszu odniesienia różnicy nie widać ponad szum.
- **V3 nie poprawia ogólnie zgodności z obserwacjami.** Chmura Cosmos 2251 jest nieco bliżej, Iridium 33 dalej; obu błąd pozostaje duży.

## Kompletność i zgodność

| Kontrola | Wynik |
|---|---|
| Przebiegi w manifeście, `metrics.csv`, `runs.csv` | po 170 (17 wariantów × seedy 1–10 × 100 lat), bez braków i duplikatów |
| `audit.json` | 170 przebiegów, 17 170 zapisów rocznych w każdej wersji; bilanse masy, pędu i energii w tolerancji |
| Dane pomocnicze | 160×5 par z odniesieniem, 20 historycznych i 30 słonecznych wierszy w każdej wersji |
| Katalog | ten sam skrót `0afb4a088c8d…`, te same pliki GP i SATCAT |
| Konfiguracja wariantów | identyczna w trzech manifestach |
| Odtworzenie V1 obecnym kodem | próba `closed` i `impact`, seed 1, 1 rok: 18 porównań, różnica 0 |

Plików `runs/` nie otwierano (blokada w ustawieniach sesji). Ich integralność potwierdza zapisany wcześniej `audit.json` (lista 170 plików ze skrótami), a nie ponowne przeliczenie.

V1 powstało w dwóch częściach: 140 przebiegów w C++, 30 przebiegów `impact*` w Pythonie (różne skróty `study.py` i `cascade_preview.py`). V2 i V3 są w całości w C++.

### Poprawka porównania

`tools/compare_versions.py` porównywał tylko przecięcie kluczy, a zduplikowany wiersz po cichu nadpisywał poprzedni. Teraz duplikat, brak roku dla przebiegu z manifestu lub różne zbiory kluczy przerywają porównanie. Świadome porównanie częściowe wymaga `--subset` i wypisuje liczbę pominiętych kluczy.

## Jak czytać tabele

10 seedów; różnice sparowane po seedzie; w nawiasach 95% przedział t. **Pogrubienie:** przedział nie obejmuje zera. Bez korekty na wielokrotne porównania (w plikach jest ponad 2000 kontrastów, więc część „istotnych” to przypadek). Przedziały nie obejmują błędu modelu. Ten sam seed nie daje tej samej historii zdarzeń po zmianie fizyki, więc parowanie tylko częściowo redukuje szum.

V2 = rodzice `parental_v2`, limit zastępczych pozostałości i ich śledzenie. V3 = V2 + limit prędkości na fragment, obrót atmosfery, Ap i ponowne dopasowanie A/M. Różnica V3−V2 łączy te cztery zmiany.

## Dziewięć badań

### 1. Populacja bez nowych startów

| Miara | V1 | V2 | V3 | V2−V1 | V3−V2 | V3−V1 |
|---|---|---|---|---|---|---|
| LEO ≥10 cm po 100 latach | 13 920 | 11 003 | 11 514 | **−2 917** [−4 657; −1 177] | 511 [−1 895; 2 917] | −2 406 [−5 368; 555] |
| Zderzenia w 100 lat | 27 | 21 | 22 | **−6** [−13; −0] | 2 [−3; 6] | −5 [−12; 2] |
| Zmiana LEO, lata 25–100 | 1 615 | −636 | 543 | **−2 251** [−4 394; −108] | 1 178 [−397; 2 754] | −1 072 [−3 496; 1 351] |
| Udział prób ze wzrostem 25–100 | 0,70 | 0,40 | 0,60 | −0,30 [−0,65; 0,05] | 0,20 [−0,25; 0,65] | −0,10 [−0,63; 0,43] |
| Zdarzenia G2+ | 7,5 | 5,2 | 5,9 | −2,3 [−6,3; 1,7] | 0,7 [−1,5; 2,9] | −1,6 [−5,1; 1,9] |
| Nowe odłamki | 17 147 | 12 751 | 12 604 | **−4 396** [−8 543; −250] | −146 [−6 098; 5 805] | −4 543 [−9 755; 669] |

Wzrost między 25. a 100. rokiem występuje tylko w części prób każdej wersji. Trwałej kaskady wyniki nie rozstrzygają.

### 2. Jedna duża kolizja

| Miara | V1 | V2 | V3 | V2−V1 | V3−V2 | V3−V1 |
|---|---|---|---|---|---|---|
| 500 km: odłamki na starcie | 3 722 | 3 701 | 3 644 | −21 [−79; 38] | **−57** [−61; −54] | **−78** [−139; −17] |
| 500 km: czas życia chmury [lata] | 2,45 | 2,50 | 2,82 | 0,05 [−0,16; 0,26] | **0,32** [0,29; 0,36] | **0,37** [0,15; 0,60] |
| 500 km: pozostałe po 100 latach | 3 | 3 | 6 | 0 [−2; 2] | **2** [1; 4] | **3** [0; 5] |
| 800 km: odłamki na starcie | 4 165 | 4 161 | 4 110 | −4 [−49; 40] | **−52** [−57; −46] | **−56** [−102; −9] |
| 800 km: czas życia chmury [lata] | 38,70 | 38,49 | 41,02 | −0,21 [−2,33; 1,90] | **2,54** [2,38; 2,69] | **2,32** [0,09; 4,55] |
| 800 km: pozostałe po 100 latach | 690 | 688 | 780 | −2 [−66; 63] | **92** [82; 102] | **90** [20; 160] |
| 1000 km: odłamki na starcie | 4 324 | 4 322 | 4 277 | −2 [−36; 33] | **−46** [−54; −38] | **−47** [−83; −12] |
| 1000 km: czas życia chmury [lata] | 71,38 | 71,01 | 72,25 | −0,37 [−1,93; 1,19] | **1,24** [1,12; 1,35] | 0,87 [−0,70; 2,44] |
| 1000 km: pozostałe po 100 latach | 2 421 | 2 410 | 2 490 | −12 [−112; 89] | **80** [70; 90] | 69 [−32; 170] |

Efekt względem scenariusza bez kolizji:

| Efekt wariantu | V1 | V2 | V3 |
|---|---|---|---|
| 500 km: Δ LEO po 100 latach | 941 [−2 043; 3 925] | 1 400 [−942; 3 742] | 2 424 [−324; 5 172] |
| 800 km: Δ LEO po 100 latach | −828 [−2 918; 1 261] | **2 774** [875; 4 673] | 1 031 [−1 234; 3 296] |
| 1000 km: Δ LEO po 100 latach | 2 718 [−281; 5 718] | **2 858** [1 327; 4 389] | **4 006** [1 342; 6 669] |
| 500 km: Δ zderzeń | 3,1 [−3,7; 9,9] | 1,5 [−3,8; 6,8] | **5,5** [0,1; 10,9] |
| 800 km: Δ zderzeń | −2,9 [−7,9; 2,1] | 5,3 [−0,8; 11,4] | 1,8 [−4,9; 8,5] |
| 1000 km: Δ zderzeń | 2,7 [−4,3; 9,7] | **4,8** [0,5; 9,1] | **8,0** [1,8; 14,2] |

Stabilny jest ranking czasu życia chmury (500 < 800 < 1000 km). Wpływ jednej kolizji na całą populację po stuleciu nie jest stabilny, zwłaszcza na 500 i 800 km.

### 3. Iridium 33 i Cosmos 2251

| Chmura | Data | Katalog | V1 | V2 | V3 | V3−V2 |
|---|---|---|---|---|---|---|
| Iridium 33 | I 2013 | 479 | 350 | 362 | 364 | **2** [0; 3] |
| Iridium 33 | I 2016 | 364 | 317 | 329 | 333 | **5** [3; 7] |
| Iridium 33 | XI 2026 | 108 | 242 | 255 | 263 | **8** [6; 10] |
| Cosmos 2251 | I 2013 | 1 342 | 582 | 575 | 579 | **4** [2; 6] |
| Cosmos 2251 | I 2016 | 1 141 | 529 | 523 | 531 | **8** [4; 13] |
| Cosmos 2251 | XI 2026 | 580 | 411 | 404 | 418 | **14** [12; 16] |

W 2026 r. suma błędów bezwzględnych obu chmur (ze średnich z tabeli) wynosi ok. 303 (V1), 323 (V2) i 317 (V3). Suma obiektów w V3 jest blisko katalogu tylko dzięki kompensacji błędów o przeciwnych znakach. Rozkład wysokości (D KS) praktycznie się nie zmienia.

Łuk TLE → GP (48,4 dnia), błędy w metrach:

| Wersja | Chmura | N | Mediana błędu | Średni błąd | Średni błąd ekstrapolacji | Lepsze od ekstrapolacji |
|---|---|---|---|---|---|---|
| V1 | Iridium 33 | 102 | 302 | 913 | 802 | 90 |
| V1 | Cosmos 2251 | 566 | 194 | 950 | 601 | 495 |
| V2 | Iridium 33 | 102 | 302 | 913 | 802 | 90 |
| V2 | Cosmos 2251 | 566 | 194 | 950 | 601 | 495 |
| V3 | Iridium 33 | 102 | 314 | 940 | 802 | 88 |
| V3 | Cosmos 2251 | 565 | 202 | 702 | 559 | 494 |

**Spadek średniego błędu Cosmos 2251 w V3 nie jest poprawą.** V3 przewiduje wejście jednego obiektu w atmosferę i usuwa go z próby (565 zamiast 566); zmienia się też średni błąd ekstrapolacji, która od modelu nie zależy. Mediany i liczba obiektów lepszych od ekstrapolacji są w V3 nieco gorsze. Zdanie w `results/nine_v3/WYNIKI.md` z tymi średnimi należy czytać z tym zastrzeżeniem.

### 4. Unikanie zderzeń

| Efekt wariantu | V1 | V2 | V3 |
|---|---|---|---|
| redukcja 0%: Δ zderzeń | **274,6** [252,4; 296,8] | **289,6** [262,8; 316,4] | **270,4** [252,1; 288,7] |
| redukcja 50%: Δ zderzeń | **122,0** [112,1; 131,9] | **112,4** [101,0; 123,8] | **119,7** [106,3; 133,1] |
| redukcja 90%: Δ zderzeń | **16,7** [12,2; 21,2] | **21,8** [14,0; 29,6] | **22,7** [18,1; 27,3] |
| redukcja 99%: Δ zderzeń | 2,3 [−3,9; 8,5] | 5,0 [−2,4; 12,4] | **3,7** [0,7; 6,7] |
| redukcja 99,9%: Δ zderzeń | −5,1 [−11,9; 1,7] | 0,8 [−1,0; 2,6] | −0,4 [−4,6; 3,8] |

Odniesienie ma 90% i 99,9% (zależnie od pary). Kierunek i rząd wielkości efektu dla 0–90% są stabilne; warianty 99% i 99,9% są słabo odróżnialne od odniesienia.

### 5. Globalna utrata kontroli

| Efekt wariantu | V1 | V2 | V3 |
|---|---|---|---|
| awaria globalna: Δ zderzeń | **33,7** [23,1; 44,3] | **42,6** [32,9; 52,3] | **40,4** [34,6; 46,2] |
| awaria globalna: Δ LEO | **8 419** [4 906; 11 932] | **9 560** [5 901; 13 219] | **10 017** [7 190; 12 844] |
| awarie 5% rocznie: Δ zderzeń | −0,4 [−6,4; 5,6] | 2,3 [−2,3; 6,9] | 3,5 [−3,7; 10,7] |
| awarie 5% rocznie: Δ LEO | −285 [−2 377; 1 808] | 884 [−880; 2 648] | 989 [−1 572; 3 549] |

Skutek globalnej awarii jest stabilny. Dla awarii 5% rocznie różnicy nie wykryto w żadnej wersji (co nie dowodzi jej braku).

### 6. Aktywność Słońca

| Efekt wariantu | V1 | V2 | V3 |
|---|---|---|---|
| niska: Δ czasu życia chmury [lata] | **19,10** [18,85; 19,36] | **19,02** [18,79; 19,26] | **19,47** [19,28; 19,65] |
| wysoka: Δ czasu życia chmury [lata] | **−19,36** [−19,93; −18,79] | **−19,13** [−19,91; −18,36] | **−20,14** [−20,96; −19,32] |
| niska: Δ LEO | **4 917** [1 974; 7 860] | **7 048** [4 098; 9 998] | **6 599** [3 466; 9 732] |
| wysoka: Δ LEO | **−5 975** [−8 596; −3 354] | **−3 430** [−5 114; −1 745] | **−4 477** [−6 123; −2 831] |
| niska: Δ zderzeń | 4,5 [−4,0; 13,0] | **13,7** [6,5; 20,9] | **12,5** [5,7; 19,3] |
| wysoka: Δ zderzeń | **−10,4** [−16,2; −4,6] | −3,2 [−6,7; 0,3] | **−8,8** [−12,8; −4,8] |

Ta sama chmura między wersjami:

| Miara | V1 | V2 | V3 | V2−V1 | V3−V2 | V3−V1 |
|---|---|---|---|---|---|---|
| niska: czas życia [lata] | 57,8 | 57,5 | 60,5 | −0,3 [−2,4; 1,8] | **3,0** [2,9; 3,0] | **2,7** [0,5; 4,8] |
| niska: pozostało po 100 latach | 1 550 | 1 540 | 1 702 | −10 [−126; 105] | **162** [151; 173] | **152** [32; 272] |
| nominalna: czas życia [lata] | 38,7 | 38,5 | 41,0 | −0,2 [−2,3; 1,9] | **2,5** [2,4; 2,7] | **2,3** [0,1; 4,6] |
| nominalna: pozostało po 100 latach | 690 | 689 | 780 | −1 [−66; 63] | **91** [82; 101] | **90** [20; 160] |
| wysoka: czas życia [lata] | 19,4 | 19,4 | 20,9 | 0,0 [−1,1; 1,1] | **1,5** [1,4; 1,6] | **1,5** [0,4; 2,7] |
| wysoka: pozostało po 100 latach | 169 | 174 | 204 | 5 [−16; 26] | **30** [26; 34] | **35** [13; 58] |

Tu wersje różnią się najwyraźniej: V3 wydłuża życie chmury przy każdej aktywności.

### 7. Wysokość i częstość kolizji

Zdarzenia na 100 tys. obiektolat (średnia z częstości poszczególnych seedów, więc różni się nieco od wartości łącznych w raportach):

| Miara | V1 | V2 | V3 | V2−V1 | V3−V2 | V3−V1 |
|---|---|---|---|---|---|---|
| 300-500 km | 3,17 | 2,38 | 1,52 | −0,80 [−2,38; 0,79] | −0,86 [−2,77; 1,06] | −1,66 [−3,85; 0,54] |
| 500-700 km | 1,15 | 1,74 | 1,23 | 0,59 [−0,25; 1,43] | −0,52 [−1,50; 0,47] | 0,07 [−0,65; 0,80] |
| 700-900 km | 2,71 | 2,07 | 2,42 | **−0,64** [−1,06; −0,22] | 0,35 [−0,10; 0,80] | −0,29 [−0,77; 0,19] |
| 900-1100 km | 2,17 | 1,83 | 2,32 | −0,35 [−1,28; 0,59] | 0,49 [−0,22; 1,20] | 0,14 [−1,01; 1,30] |
| 1100-1300 km | 0,34 | 0,22 | 0,70 | −0,12 [−0,47; 0,24] | **0,48** [0,09; 0,88] | 0,37 [−0,08; 0,81] |
| 1300-2000 km | 1,00 | 1,19 | 0,80 | 0,19 [−0,48; 0,86] | −0,38 [−0,88; 0,11] | −0,19 [−0,85; 0,47] |

Najliczniejsze pasmo to 700–900 km. Ranking częstości zmienia się między wersjami przy małej liczbie zdarzeń i nie jest wnioskiem stabilnym.

### 8. CUBE i I-CUBE

| Efekt wariantu | V1 | V2 | V3 |
|---|---|---|---|
| CUBE − I-CUBE 20 km: Δ zderzeń | **−7,2** [−14,3; −0,1] | 4,2 [−0,6; 9,0] | −0,3 [−5,5; 4,9] |
| I-CUBE 15 − 20 km: Δ zderzeń | −1,9 [−6,1; 2,3] | 6,2 [−1,1; 13,5] | −2,4 [−8,9; 4,1] |
| CUBE: Δ LEO | **−2 651** [−5 178; −125] | **1 858** [76; 3 640] | −67 [−2 430; 2 296] |
| I-CUBE 15 km: Δ LEO | −670 [−1 910; 571] | 2 872 [−261; 6 006] | 567 [−2 304; 3 438] |

Nie ma stabilnej różnicy między metodami. W V1 CUBE dawał mniej zderzeń, w V2 i V3 różnicy nie widać. Brak różnicy nie oznacza równoważności ani poprawności którejkolwiek metody.

### 9. Megakonstelacje

| Efekt wariantu | V1 | V2 | V3 |
|---|---|---|---|
| 1500 rocznie: Δ zderzeń | 2,6 [−3,9; 9,1] | **7,2** [0,8; 13,6] | 2,7 [−3,3; 8,7] |
| 3000 rocznie: Δ zderzeń | **9,3** [1,2; 17,4] | **12,8** [7,6; 18,0] | **14,9** [7,2; 22,6] |
| 1500 rocznie: Δ LEO | −204 [−2 103; 1 694] | **2 671** [329; 5 013] | 853 [−1 737; 3 442] |
| 3000 rocznie: Δ LEO | 1 250 [−2 040; 4 540] | **3 855** [1 111; 6 599] | **3 992** [1 353; 6 632] |

Dla 3000 rocznie wzrost liczby zderzeń jest stabilny; dla 1500 rocznie nie.

## Ograniczenia

- Brak niezależnej walidacji V3 na nowym zdarzeniu (Microsat-R nie został pobrany). Iridium/Cosmos służyły wcześniej do diagnostyki, więc nie są ślepym testem.
- Skalibrowane prawa delta-v i A/M zostały odrzucone i są wyłączone.
- 10 seedów na wariant: małe efekty populacyjne giną w rozrzucie.
- Długoterminowa prognoza Słońca powtarza ostatni cykl; koordynacja konstelacji, eksplozje i odłamki poniżej 10 cm są pominięte.
- Zgodność Python/C++ sprawdzono na krótkich przebiegach, nie dla 100 lat.

## Pliki

| Plik (`docs/validation_v3/`) | Zawartość |
|---|---|
| `final_seed_metrics.csv` | 510 wierszy: wersja, badania, wariant, seed, metryki stulecia |
| `final_seed_diagnostics.csv` | metryki seedów dla chmur historycznych, chmury słonecznej i pasm wysokości |
| `final_version_differences.csv` | sparowane V2−V1, V3−V2, V3−V1 z przedziałami |
| `final_case_effects.csv` | efekty wariantów względem odniesienia w każdej wersji |

Odtworzenie (przerywa przy brakującym lub zduplikowanym przebiegu):

```powershell
uv run --frozen python tools/final_summary.py
```
