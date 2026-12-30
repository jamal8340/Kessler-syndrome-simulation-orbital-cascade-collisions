# Czy symulacja Kesslera odtwarza wieloletnie statystyki?

**Częściowo.** Najlepszy dowód dotyczy zaniku konkretnych grup odłamków o znanych wczesnych orbitach. Sam silnik, który odtwarza odłamki od chwili zderzenia, nadal przeszacowuje liczbę pozostającą na orbicie. Dla trzech badanych chmur po sześciu latach jego wariant v2 dał **3696 zamiast 2911** obiektów przy powtórzeniu poprzedniego cyklu słonecznego. Prosty trend z siedmiu lat dał 3278. Nie ma podstaw do przypisywania silnikowi dokładności kilku procent dla przyszłości całego LEO.

**Co można obronić już teraz?** W zamkniętej grupie po zniszczeniu Fengyun‑1C, której nie użyto do wspólnego dopasowania, wariant z orbitami GCAT przewidział 2284 obiekty na początek 2026 wobec 2220 w katalogu. Średni błąd bezwzględny rocznych stanów wyniósł 37 obiektów wobec 95 dla trendu. Dla Iridium 33 ten sam wariant dał 241 wobec 106, a trend 139. Skuteczność zależy od grupy.

## Sześć lat bez corocznego poprawiania wyniku

Początek testu przypada na 1 stycznia 2020. Z 4006 znanych obiektów do początku 2026 ubyło 1095. Stan znamy w obu datach z rekonstrukcji katalogowej. Po dacie startowej do modelu nie wprowadzamy nowych pomiarów liczebności. Wszystkie wyniki są warunkowe względem znanej liczby początkowej.

| Metoda | Stan na 1.01.2026 | Błąd stanów WAPE | Błąd rocznych ubytków WAPE |
|---|---:|---:|---:|
| Brak zmian | 4006 | 13,29% | 100,00% |
| Przedłużenie trendu z 3 lat | 3814 | 10,28% | 84,60% |
| Przedłużenie trendu z 7 lat | 3278 | 5,30% | 65,61% |
| Zderzenie 3ac6a63, powtórzony cykl | 3705 | 9,69% | 72,54% |
| Zderzenie v2, powtórzony cykl | 3696 | 9,55% | 71,73% |
| Orbity GCAT i wspólne A/M, powtórzony cykl | 3328 | 5,16% | 50,63% |
| Zderzenie 3ac6a63, znane Słońce | 3419 | 6,61% | 46,38% |
| Zderzenie v2, znane Słońce | 3392 | 6,29% | 43,94% |
| Orbity GCAT i wspólne A/M, znane Słońce | 2910 | 5,22% | 37,76% |

WAPE w tej tabeli najpierw bierze wartość bezwzględną błędu osobno dla każdej chmury i roku. Obejmuje 18 porównań z wagą wynikającą z liczebności. Duża chmura Fengyun ma duży udział w wyniku. 5,16% i 5,30% to bliskie rezultaty, bez dowodu trwałej przewagi. Błąd rocznych ubytków pozostaje znacznie większy. Warianty ze znanym Słońcem są rekonstrukcjami po fakcie.

### Dlaczego wynik 2910 wobec 2911 jest mylący

| Grupa | Stan 2020 | Katalog 2026 | Zderzenie v2, cykl | Orbity GCAT, cykl | Orbity GCAT, znane Słońce | Błąd przy znanym Słońcu |
|---|---:|---:|---:|---:|---:|---:|
| Iridium 33 | 295 | 106 | 265 | 241 | 207,5 | +101,5 |
| Kosmos 2251 | 992 | 585 | 890 | 803 | 686,0 | +101,0 |
| Fengyun‑1C | 2719 | 2220 | 2541 | 2284 | 2016,7 | −203,3 |

Dodatnie i ujemne błędy prawie się kasują. Jeżeli interesuje nas wyłącznie suma trzech chmur, błąd WAPE stanów ze znanym Słońcem wynosi 0,69%, a ubytków 9,62%. Po rozdzieleniu chmur jest to 5,22% i 37,76%. Różnica pokazuje, dlaczego na podstawie jednej łącznej liczby nie można ocenić poprawności fizycznej. Przy powtarzaniu poprzedniego cyklu model GCAT przewiduje na końcu o 417 obiektów za dużo, czyli o 14,3% względem rzeczywistego stanu końcowego.

### Co pokazało inne zdarzenie na niższej orbicie

| Początek roku | Kosmos 1408 w katalogu | Orbity GCAT, cykl | Orbity GCAT, znane Słońce |
|---|---:|---:|---:|
| 2022 | 698 | 698 | 698 |
| 2023 | 157 | 179 | 179 |
| 2024 | 29 | 120 | 99 |
| 2025 | 7 | 92 | 64 |
| 2026 | 3 | 71 | 52 |

W pierwszym roku model z powtórzonym cyklem przewidział ubytek około 519 z 541 rzeczywistych zejść. Uchwycił szybki początek zaniku. Później pozostawił za dużo długowiecznych odłamków. WAPE rocznych ubytków wyniosło 16,35%, zaś stanów aż 135,44%. Nawet znajomość późniejszej aktywności Słońca nie usuwa tego błędu.

### Czy udało się ustalić właściwe A/M?

Wspólny rozkład miał μ = −0,211 i σ = 1,200 na osi log₁₀(A/M). Optymalizacja doszła do górnej granicy rozrzutu. Wartość 10^μ ≈ 0,615 m²/kg jest parametrem położenia rozkładu przed obcięciem i warunkowaniem, a nie zmierzonym A/M pozostałych obiektów. Już w styczniu 2020 dopasowanie od 2013 dawało około 338 wobec 295 obiektów dla Iridium i 898 wobec 992 dla Kosmosa 2251. Na potrzeby późniejszego testu punkt startowy ponownie ustalono z katalogu.

Po zobaczeniu wyniku przeprowadziłem dodatkową analizę wrażliwości. Zmiana górnej granicy σ na 0,7 lub 1,6 dała odpowiednio 4,37% i 5,44% błędu stanów przy powtórzonym cyklu. Przy dopasowaniu osobno dla wszystkich trzech grup wynik wyniósł 6,09%. W tej ostatniej próbie również Fengyun korzysta z własnej historii. To warianty rozpoznawcze. Nie wybierałem najlepszego po fakcie do głównej tabeli. Dane nie uzasadniają narzucenia jednego nowego A/M wszystkim odłamkom w dziewięciu badaniach.


## Dlaczego można porównywać te liczby

Z [CelesTrak SATCAT](https://celestrak.org/pub/satcat.csv) wybrałem wpisy o dokładnych nazwach `IRIDIUM 33 DEB`, `COSMOS 2251 DEB` i `FENGYUN 1C DEB`. Użyłem identyfikatorów NORAD do 39 000, obecnych w rekonstrukcji na 1 stycznia 2013. W [GCAT Jonathana McDowella](https://planet4589.org/space/gcat/tsv/cat/satcat.tsv) wymagałem daty orbity `ODate` sprzed 2013 roku. Było 4859 dopasowań, z czego cztery miały późniejsze orbity. Granica numerów ogranicza wpływ późniejszych dopisań. Numer sam w sobie nie jest datą odkrycia.

Roczny stan obejmuje obiekt, jeśli `DECAY_DATE` jest puste lub przypada najwcześniej danego 1 stycznia. Daty są dzienne, więc zejście tego dnia traktuję jako późniejsze niż początek dnia. Brak daty uznaję za pozostawanie na orbicie. Katalog współczesny może zawierać korekty, które nie były znane w dacie symulacji. To rekonstrukcja retrospektywna. Wyniki wcześniejszego raportu były znane przed analizą, a parametrów nie dopasowywałem do liczebności po styczniu 2020.

**Kontrola ze źródłem opublikowanym w danym okresie.** NASA podawała liczby wszystkich wówczas skatalogowanych odłamków pozostających na orbicie. Nasza grupa jest zamknięta. W kolejnych latach różnicę powiększają m.in. nowe identyfikacje. Publikacje NASA i SATCAT w dużej mierze opisują ten sam system obserwacji. Porównanie sprawdza rekonstrukcję grupy, nie trafność modelu.

| Grupa | NASA 2013 | Stała grupa 2013 | NASA 2016 | Stała grupa 2016 |
|---|---:|---:|---:|---:|
| Iridium 33 | 479 | 477 | 364 | 330 |
| Kosmos 2251 | 1342 | 1333 | 1141 | 1049 |
| Fengyun‑1C | 3076 | 3045 | 2880 | 2789 |

Źródła to [NASA ODQN 17(1), s. 5](https://www.orbitaldebris.jsc.nasa.gov/quarterly-news/pdfs/odqnv17i1.pdf) i [NASA ODQN 20(1–2), s. 6](https://www.orbitaldebris.jsc.nasa.gov/quarterly-news/pdfs/odqnv20i1-2.pdf). Wartości miesięczne zestawiam z 1 stycznia.

## Co dokładnie sprawdziłem

1. **Zderzenie odtworzone w silniku.** Wygenerowałem chmury w obu wersjach na tych samych scenariuszach historycznych i dziesięciu ziarnach. W Iridium–Cosmos oba obiekty traktujemy jako satelity. W Fengyun typ RB dla drugiego obiektu jest uproszczeniem, a zliczane są odłamki satelity. Próg charakterystycznego rozmiaru wynosi 10 cm. Po rozpadzie działa opór bez wtórnych kolizji. Dla każdego ziarna liczę udział pozostały względem 1 stycznia 2020 i mnożę przez znany stan tego dnia. Uśredniam dziesięć krzywych. Ten przywilej usuwa błąd początkowej liczby z testu zaniku. Samo odtworzenie liczby odłamków pozostaje osobnym problemem. Katalog nie gwarantuje kompletności przy 10 cm.
2. **Wczesna orbita z katalogu.** Z perygeum i apogeum GCAT przy promieniu odniesienia 6378,135 km liczę półoś i mimośród. Startuję w dacie `ODate` dla każdego obiektu. Nie korzystam z końcowej orbity wpisanej w SATCAT. W tym modelu oporu do obliczenia czasu zejścia wystarczają półoś, mimośród i efektywne A/M. Wynik uwzględnia też błędy założonej gęstości atmosfery, uproszczonego kształtu i orientacji odłamków.
3. **Dopasowanie.** Siatka zawiera 41 równomiernie rozmieszczonych wartości log₁₀(A/M) od −4 do 1 w jednostkach m²/kg. Dopasowuję średnią i odchylenie standardowe rozkładu normalnego na tej osi do udziałów pozostałych od stycznia 2013 do stycznia 2020 dla Iridium i Kosmosa 2251, z równą wagą obu chmur. Minimalizuję sumę kwadratów odchyleń od stanu podzielonego przez początkową liczebność. Obie chmury pochodzą z jednego zderzenia. Model nie wyznacza osobnych mas fizycznych. Dla każdego obiektu odrzucam wartości A/M, które powodowałyby zejście przed początkiem ocenianego okresu, i normalizuję pozostałe wagi do jedności. Suma prawdopodobieństw przeżycia daje oczekiwaną liczbę obiektów.
4. **Ocena.** Znamy skład grup w styczniu 2020. Przez sześć kolejnych lat nie podmieniamy wyniku na rzeczywisty stan. Proste porównania utrzymują liczbę początkową albo przedłużają średni ubytek z 3 i 7 lat, z dolną granicą zero. Oprócz Fengyun sprawdzam późniejszą chmurę Kosmosa 1408 po zdarzeniu z 15 listopada 2021. Jej orbita przed zniszczeniem wynosiła około 490 × 465 km według NASA ODQN 26(1), marzec 2022, s. 1. Tu wybieram `COSMOS 1408 DEB`, NORAD do 50 500, orbitę sprzed 2022 i stan na 1 stycznia 2022. Nie dopasowuję parametrów ponownie. Nie ma wieloletniego trendu tej chmury przed 2022.
5. **Atmosfera.** W obydwu doświadczeniach historycznych działa ten sam integrator `fast_drag.cpp` z tabelą średnich gęstości NRLMSIS 2.1, Cd = 2,2, progiem perygeum 150 km nad średnim promieniem Ziemi i maksymalnym krokiem 30 dni. Atmosfera nie obraca się. Lokalna pogoda geomagnetyczna jest przybliżona. Wariant „cykl” powtarza wcześniejszy przebieg F10.7 z przesunięciem o 11 lat juliańskich od pierwszego dnia, którego 81-dniowe okno sięga roku 2020. Wariant „znane Słońce” używa także późniejszych historycznych wartości [F10.7 CelesTrak](https://celestrak.org/SpaceData/SW-All.csv) z pliku projektu. To miara warunkowa, niedostępna z wyprzedzeniem. Sam model atmosfery pochodzi ze współczesnej wersji projektu.

**Miary.** MAE jest średnim błędem bezwzględnym w liczbie obiektów. WAPE dzieli sumę bezwzględnych błędów przez sumę obserwowanych wielkości. Dla ubytków w mianowniku jest rzeczywisty łączny spadek liczby obiektów. Dla stanu jest to suma stanów z kolejnych dat po starcie. Ubytek w tym teście znaczy zejście z orbity w zamkniętej grupie. Nie obejmuje nowych startów ani operacji na aktywnych satelitach. Sześć kolejnych stanów tej samej grupy jest silnie zależnych. Nie wolno ich traktować jako sześciu niezależnych replikacji.

## Co zmienia wariant v2

W katastroficznych zderzeniach wybór rodzica następuje przed losowaniem A/M, proporcjonalnie do mas. Każdy rodzic ma osobny budżet. Dla materiału nieznanego zachowano starszy rozkład A/M tylko po tej stronie. Znany typ drugiego obiektu nadal ma własny rozkład. Fragment nie może być większy niż średnica przypisanego rodzica. Jeżeli rodzic jest mniejszy niż próg, jego udział pozostaje nieśledzony. Zasada dotyczy także następnych pokoleń. Przy zderzeniach niekatastroficznych pozostaje wcześniejsze uproszczenie wyrzutu z celu.

W 360 próbach porównałem obiekty 9000 i 1000 kg na wysokości 800 km przy prędkości względnej 10 km/s. Użyłem 30 ziaren, trzech par typów, dawnego modelu oraz v2 z limitami 100%, 50% i 25%. Dla dwóch nieznanych typów średni udział mniejszego rodzica w liczbie pozostających na orbicie fragmentów bez zastępczych pozostałości spadł z **33,83% do 10,01%**. To sprawdzian założenia o udziale masowym 10%. W innych materiałach rozkład A/M, ograniczenia masy i odrzucanie orbit zmieniają końcowe proporcje.

W wariancie RB/SC średnia łączna masa dwóch zastępczych pozostałości w v2 wyniosła 4752 kg bez dodatkowego ograniczenia, 4476 kg z limitem połowy masy każdego rodzica oraz 2432 kg z limitem jednej czwartej. W ostatnim wariancie poza śledzeniem pozostawało średnio 3332 kg z 10 000 kg. Model rozdziela masę między obiekt zastępczy i rezerwuar poruszający się z taką samą prędkością. Zachowuje bilans, ale przeniesienie masy poza śledzenie usuwa jej przyszły przekrój kolizyjny. **Wartość 50% jest jawnym założeniem testowym.** Nie ma pomiaru potwierdzającego, że właśnie taki fragment powstanie.

Maksymalny błąd masy wyniósł 9,78 × 10⁻¹² kg, a pędu 2,37 × 10⁻¹¹ kg·km/s. Żadna próba nie przekroczyła dostępnej energii kinetycznej w układzie środka masy ani ograniczenia prędkości. Nie jest to dowód poprawnego widma mas ani rzeczywistego podziału energii na deformację i ciepło.

## Częstotliwość próbkowania kolizji

Pełny katalog zawierał na początku próby 32 589 żywych obiektów. Użyłem scenariusza zamkniętego bez nowych startów i bez wymuszonej kolizji, z dotychczasową polityką końca misji, unikaniem i awariami. Przez pięć lat działały opór, ewolucja populacji, kolizje i wtórne fragmentacje w wariancie v2. Porównałem 10 tych samych ziaren przy 6, 12 i 52 próbkach rocznie, z promieniem I-CUBE 20 km. Dla 52 próbek arytmetyka zmiennoprzecinkowa domknęła horyzont dodatkowym szczątkowym krokiem. Zapisano go w surowej tabeli.

| Próbek rocznie | Średnia Σp | Odchylenie standardowe Σp | Średnio wylosowanych kolizji | Różnica Σp wobec 52 i 95% przedział |
|---:|---:|---:|---:|---:|
| 6 | 2,359 | 0,393 | 2,4 | −0,006 [−0,286 do 0,274] |
| 12 | 2,427 | 0,262 | 2,7 | +0,062 [−0,185 do 0,309] |
| 52 | 2,365 | 0,188 | 2,5 | odniesienie |

Σp sumuje prawdopodobieństwa par przed rozstrzyganiem konfliktów. Przedział 95% dotyczy średniej różnicy Σp w parach ziaren, z rozkładu t i 9 stopniami swobody. Przebiegi z tym samym ziarnem mają wspólną politykę i harmonogram, ale losują różne chwile obserwacji, a po kolizjach ich populacje się rozchodzą. Jest to test czułości metody na krok. Nie mamy w nim obserwacji rzeczywistych kolizji.

Przy sześciu próbkach odchylenie standardowe było 2,10 razy większe niż przy 52. Średnie Σp różniły się o 0,26%, ale przedział dla różnicy obejmuje około ±12% wartości odniesienia. Zbieżność do 5% pozostaje niepotwierdzona. Do szybkiego przeglądu można zostawić sześć próbek. Przy małych różnicach między wariantami należy powtórzyć porównanie częściej i z większą liczbą ziaren. Na podstawie tych danych nie da się ustalić błędu próbkowania dla całego stulecia ani rozstrzygnąć, czy 52 próbki wystarczą.

## Jak korzystać z projektu

- Do pytań o liczbę obiektów po kilku latach podawaj grupę, datę początkową, scenariusz Słońca i błąd względem historii. Pokazuj osobno obiekty pozostające na orbicie i roczne ubytki.
- Do oceny zmian polityki porównuj warianty na wspólnych ziarnach. Oddziel scenariusze startów i końca misji od wpływu fragmentacji.
- Walidacja zaniku nie uprawnia do podania daty początku kaskady ani prawdopodobieństwa konkretnej kolizji. Wieloletnie liczby z dziewięciu badań pozostają warunkowymi wynikami scenariuszy. W tej serii nie powtarzałem 170 przebiegów po 100 lat.
- Następny mocny sprawdzian to zamrożenie prognozy i katalogu wejściowego przed nowym okresem, a po jego zakończeniu porównanie tych samych identyfikatorów z niezależnym stanem końcowym. Dla całego LEO potrzeba ponadto historycznych startów, końców misji, manewrów i zdarzeń rozpadu.

[Instrukcja uruchomienia i lista plików](URUCHOMIENIE_V2_PL.md) · [Wykresy i tabele](../results/check/WALIDACJA.html)

## Kontrola wykonania

Testy kodu objęły 574 przypadki. W pełnym przebiegu podczas równoległych obliczeń 573 przeszły. Test przesyłania klatek podczas wyszukiwania zbliżeń przekroczył 30 sekund, również przy ponowieniu testów serwera w trakcie obliczeń. Osobne uruchomienie tego testu zakończyło się pomyślnie po 23,73 s bez zmiany limitu. Czas odpowiedzi pod obciążeniem pozostaje ograniczeniem. Sprawdziłem również dwa roczne przebiegi CLI z flagą v2, odczyt metadanych po stronie backendu i zgodność 39 zestawów miar z tabelami rocznymi. Nie uruchamiałem edytora ani klienta Unity.
