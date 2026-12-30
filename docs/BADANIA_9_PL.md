# Dziewięć badań syndromu Kesslera

Celem jest porównanie ewolucji środowiska orbitalnego w określonych warunkach i sprawdzenie modelu na obserwacjach. Rozrzut między losowaniami opisuje tylko część niepewności. Model nie wyznacza prawdopodobieństwa konkretnej koniunkcji ani terminu wystąpienia syndromu Kesslera.

## Korzystanie z projektu

Wyniki są gotowe do przejrzenia bez uruchamiania obliczeń. W dostarczonym folderze wyników otwórz plik `BADANIA.html`, a do porównania dwóch wariantów `index.html`. Oba są samodzielnymi raportami offline. Dziewięć ilustracji w `figures/` można powiększać i wstawiać do publikacji. Wykresy w przeglądarce są narzędziem analizy, a dotychczasowa aplikacja Unity pozostaje klientem 3D.

Wszystkie polecenia wykonuj w katalogu backendu z `pyproject.toml` i `uv.lock`. Zainstaluj [uv](https://docs.astral.sh/uv/) i umieść swój prywatny plik `catalogue_full.json` w `data/local/full_catalogue/`. Powtórzenie tych samych eksperymentów wymaga dokładnie tej wersji katalogu.

```bash
uv sync --frozen
uv run --frozen python -m pytest -q
uv run --frozen python -m kessler_sim.study --cases closed blackout --seeds 1-2 --years 1 --out results/proba
uv run --frozen python -m kessler_sim.study_replay --case impact --years 1 --seed 1
```

Po ostatnim poleceniu zaczekaj na komunikat `Ready for Unity`. Otwórz swój projekt `KesslerSimulation` w Unity 6000.6.7f1 i uruchom scenę `Assets/Scenes/SampleScene.unity`. Klient F1 używa `ws://127.0.0.1:8765`. Po włączeniu odtwarzania pierwsza kolizja następuje w sekundzie 600. Wznów po pauzie, wybierz fragment i cofnij czas. Serwer wyłącz klawiszami Ctrl+C. Zmień `impact` np. na `blackout`, aby obejrzeć inny wariant. Nowe tryby wybiera się przy uruchamianiu Pythona. Nie trzeba zmieniać sceny, kodu C#, tekstur, interfejsu ani projektu Unity.

Odtwarzanie przelicza jeden przebieg z pełną historią w Pythonie, bez akceleratora. Użyj krótkiego horyzontu z uwagi na pamięć. Długie serie są liczone osobno. Tryb podglądu nie dodaje paneli ani nowych poleceń do Unity. Własne, interaktywne zderzenia uruchamiaj dotychczasowym serwerem, poza trybem odtwarzania. Na GitHubie porównano wersję `cf8acf170b558a95345c47e7115c9d2e022fa3bc`. Test klienta obejmował niezmienione klasy BackendClient i CatalogueModel, inicjalizację, klatki binarne, widoczność rodziców i odłamków, pytanie o orbitę i przewijanie. Test poza edytorem nie sprawdza renderowania, sterowania myszą ani wydajności GPU.

## Pełna procedura

Sprawdzony wariant przyspieszony wykorzystuje g++ (C++17) w Linuksie. Na Windows można użyć WSL. Kompilację wykonaj przed startem pracowników. Tryb standardowy nie wymaga kompilatora. Wtedy pomiń kompilację i oba przełączniki `--fast`. Test `validate_study.py` porównujący implementacje wymaga skompilowanej biblioteki. Do dostarczonego raportu pełnego trzeba wykonać wszystkie polecenia łącznie z tym testem. Dane krótszych serii do wglądu i pliki CSV powstają już w samym `study`.

```bash
uv run --frozen python -m kessler_sim.fast_drag
uv run --frozen python -m pytest -q
uv run --frozen python -m kessler_sim.study --years 100 --seeds 1-10 --workers 2 --fast --out results/nine
uv run --frozen python tools/validate_nine.py --seeds 10 --fast --out results/nine
uv run --frozen python tools/validate_study.py --samples 720 --output results/nine/benchmark.json
uv run --frozen python tools/analyse_nine.py --seeds 10 --out results/nine
```

Obliczenia mają wysoki koszt. Po przerwaniu powtórz polecenie z identycznymi parametrami. Każdy ukończony przebieg trafia atomowo do `runs/`. Jeżeli zmieniasz kod, wejścia lub parametry, uruchom wszystkie kroki w nowym folderze wyników. Narzędzie odmawia łączenia niezgodnych wersji. Do odtworzenia samej analizy ostatnią komendą wystarczą kompletne pliki `runs/*.json.gz`, dane katalogu, kod, `historical*.csv`, `historical.json`, `solar_cloud.*` i `benchmark.json`. Aby przebudować same wykresy na podstawie gotowych tabel, użyj `uv run --frozen python tools/report_nine.py results/nine`.

Zapisane sumy SHA-256 obejmują bajty plików. Zmiana końców wierszy np. przez Git dla Windows zmienia sumy. W celu dokładnego odtworzenia zachowaj źródła z pakietu. Na innej platformie lub przy innej bibliotece matematycznej identyczne ziarna nie gwarantują długookresowej zgodności co do zdarzenia. Weryfikuj rozkłady, nie tylko pojedyncze przebiegi.

## Zakres badań

| Nr | Pytanie | Porównanie | Miara główna |
|---|---|---|---|
| 1 | Czy populacja maleje przez całe stulecie? | `closed` | LEO ≥10 cm i zmiana w latach 25–100 |
| 2 | Jakie są skutki pojedynczej kolizji? | `closed`, `impact_500`, `impact`, `impact_1000` | Populacja po 10, 25, 50, 100 latach, czas życia i genealogia chmury |
| 3 | Jak dobrze odtwarzamy zderzenie z 2009 r.? | Iridium 33 i Cosmos 2251, osobne dane NASA i TLE | Liczebność, zanik i rozkład wysokości |
| 4 | Jak zmienia się intensywność przy unikaniu? | `no_avoidance`, `avoid_50`, `avoid_90`, `avoid_99`, `avoid_999` | Liczba zdarzeń i potomków, pierwsze 10 lat i stulecie |
| 5 | Czym różnią się skutki awarii? | `closed`, `no_avoidance`, `blackout`, `failures` | Zdarzenia, przyrost, czas do G2+ i G3+, pasma wysokości |
| 6 | Jak aktywność słoneczna wpływa na oczyszczanie orbit? | `low_sun`, `closed`, `high_sun` oraz izolowana chmura na 800 km | Czas życia, wejścia w atmosferę i populacja |
| 7 | Które wysokości mają najwięcej zdarzeń na jednostkę ekspozycji? | `closed` w sześciu pasmach LEO | Zdarzenia na 100 tys. obiektolat, gęstość, czas życia |
| 8 | Jak działa wybór metody numerycznej? | `closed`, `cube`, `radius_15` | Różnica w parach, rozrzut, porównanie na identycznych stanach |
| 9 | Jak działa dekada zwiększonego ruchu? | `closed`, `launches`, `growth` | 0, 1500 lub 3000 satelitów rocznie, zderzenia i częstość w pasmach |

Badania współdzielą warianty odniesienia. Numer realizacji 1–10 inicjuje oddzielne strumienie dla czasu próbkowania, przesunięcia siatki, losowania zdarzeń, rozpadu, awarii, wieku, usunięć i nowych misji. Ziarna są sparowane. Po zmianie zbioru kandydatów losowania mogą dotyczyć innych par. Analiza podaje średnią, odchylenie standardowe z mianownikiem n−1 i zakres. Dla par wariantów oblicza osobne różnice dla tych samych ziaren i przedział t-Studenta ze standardowym błędem SD/√n. To porównania eksploracyjne, bez poprawki na wielokrotne testowanie. Brak rozstrzygnięcia przy n=10 nie dowodzi równoważności. Nie traktuj tysięcy odłamków jako tysięcy niezależnych powtórzeń.

## Dane i epoka

Wspólna epoka wejściowa wynosi 2026-12-30 21:34:34,072608 UTC, JD 2461405,39900547. Pochodzi z przekazanego przetworzonego katalogu. Zawiera 32 598 niepowtarzających się identyfikatorów. 9 obiektów odpada na progu perygeum 150 km. Pozostaje 32 589 obiektów na wszystkich orbitach, w tym 27 546 na LEO ze średnicą zastępczą co najmniej 10 cm. Czas zerowy raportu to 600 s po epoce, bez przesunięcia między wariantami. Elementy źródłowe GP mają własne daty w dopuszczonym oknie do 10 dni i zostały sprowadzone przy imporcie do wspólnej epoki. Nie jest to pomiar całego nieba wykonany w jednej sekundzie.

Źródła określa dostarczony opis importu. GP w formacie OMM pochodzi z [Space-Track](https://www.space-track.org/documentation), statusy z [SATCAT](https://celestrak.org/satcat/status.php), część mas i geometrii z [GCAT](https://planet4589.org/space/gcat) J. McDowella. Zestawienie i sumy wejść są zapisane w `catalogue_full.summary.json`. Oryginalnych GP i SATCAT w przesłanej paczce nie ma. Można zweryfikować spójność pliku po przetworzeniu, bez niezależnej kontroli każdego wiersza źródłowego. Pomiary 2026 do historycznej walidacji pochodzą z oddzielnych grup TLE dostarczonych w projekcie. Nie służą do inicjalizacji symulacji stulecia.

Nie udostępniaj publicznie prywatnego katalogu ani plików `runs/`, które zawierają identyfikatory i dane jednostkowe. Katalog `data/local/` i domyślne `results/nine/runs/` są wyłączone w `.gitignore`. Dla innych lokalizacji wyników zadbaj o takie samo wyłączenie. Pliki źródłowe i raporty zbiorcze można przeglądać oddzielnie. Raporty zbiorcze nie zawierają par identyfikatorów katalogu GP.

## Fizyka i polityka misji

- Statystyka populacji LEO stosuje h = a − 6371 km, h ≤ 2000 km. Próg 10 cm dla katalogu dotyczy 2r z modelu zastępczego, a dla nowo generowanych odłamków długości charakterystycznej SBM. Rozmiary istniejących obiektów są oszacowaniami. Do fizyki zderzeń i bilansu pasm wchodzą wszystkie śledzone obiekty. Na początku jest 28 407 obiektów LEO wszystkich rozmiarów.
- Użyto obecnego modelu kolizji katastroficznej z progiem 40 J/g, opcji `am_model=parental` i pozostałości konstrukcyjnych. W badaniach podniesiono techniczny limit z 5000 do 60 000 produktów jednego zdarzenia. Zmiana zabezpiecza przed podnoszeniem fizycznego progu dla rozpadów ciężkich obiektów. Oryginalne ustawienia innych scenariuszy pozostają bez zmian. Audyt wymaga 10 cm w każdym zdarzeniu. Fragmenty niezwiązane lub o zbyt niskim perygeum są odrzucane przy rozpadzie. Powstałe i nadal śledzone odłamki to różne liczby.
- Opór zintegrowano po orbicie w 48 punktach, z tablicami NRLMSIS 2.1 zależnymi od wysokości i F10.7. Wartość Cd wynosi 2,2. Ekstrapolację krótkoterminowej pochodnej ruchu średniego wyłączono, by uniknąć dublowania oporu. Warianty Słońca wykorzystują [NASA MSFC](https://www.nasa.gov/solar-cycle-progression-and-forecast/) P5, P50 i P95, a po 2041 r. powtarzają cykl. Nie opisują całości przyszłej pogody kosmicznej.
- Pozostała służba sterowalnych satelitów na LEO ma rozkład jednostajny 0–7 lat, awarie niezależne z rocznym prawdopodobieństwem 1% lub 5% i wykładniczym czasem oczekiwania. Po awarii ustają manewry i utrzymywanie orbity. Dla 90% sprawnych po zakończeniu misji zakłada się natychmiastowe usunięcie, reszta jest pasywna. To uproszczenie może zawyżyć początkowe tempo ubytku. W innych orbitach nie stosuje się losowania końca misji. Awaria globalna obejmuje również inne orbity. Z 16 763 sterowalnych przed filtrem trzy odpadają przy starcie, pozostawiając 16 760 do porównania. Ciała bierne od początku nie są liczone jako nowe awarie.
- Warianty startów wprowadzają po 1500 lub 3000 **satelitów**, a nie rakiet, w połowie każdego z pierwszych 10 lat. Służba nowych satelitów trwa 7 lat. Masy, geometria i orbity są próbkowane z kontrolowanej części katalogu LEO, węzeł i anomalia średnia są losowane. Brak nowych stopni rakietowych oraz skoordynowanych płaszczyzn konstelacji.
- Próbkowanie CUBE i I-CUBE losuje jedną chwilę w każdym z sześciu przedziałów roku (365,25 doby). Intensywność w kroku wynosi λ = v π ((r₁+r₂)/1000)² Δt / V, gdzie v jest w km/s, r w metrach, Δt w sekundach, V w km³. Dla I-CUBE V = 4πR³/3, a dla CUBE to objętość komórki. R = 20 km odpowiada bokowi około 32,24 km. To sąsiedztwo statystyczne, a odległość w chwili wylosowania nie oznacza fizycznego styku. Prawdopodobieństwo wynosi 1 − exp(−λ po redukcji). Rodzeństwo z tej samej kolizji jest wyłączone przez dobę, nowe obiekty mogą zderzać się od kolejnej próbki. Rzadkie próbkowanie może pominąć szybkie zjawiska.
- W odniesieniu redukcja intensywności wynosi 99,9% dla dwóch sterowalnych i 90% dla jednej strony sterowalnej. W badaniu 4 taka sama wartość 0–99,9% obowiązuje oba rodzaje par. Dwa ciała bierne nie unikają zderzenia. Założenia nie są pomiarami operatorów.

## Interpretacja pomiarów

G1 oznacza pierwsze zderzenie obiektów pierwotnych. Generacja zdarzenia jest o jeden większa od maksymalnej generacji jego rodziców. G2+ uwzględnia udział odłamka lub pozostałości konstrukcyjnej. Wymuszona kolizja syntetyczna to dodatkowe ciała 9000 i 1000 kg o promieniach 2,5 i 1,5 m na orbitach kołowych przy prędkości względnej 10 km/s. Zdarzenie inicjuje genealogię i jest pomijane w liczbie kolizji losowych. `from_initial` liczy wyłącznie losowe zdarzenia związane z pierwotną chmurą, również przez kolejne pokolenia. Sam wzrost ogólnej liczby kolizji może mieć inne przyczyny.

Sygnał kaskady wymaga dwóch kolejnych dekad wzrostu populacji LEO ≥10 cm po zakończeniu wprowadzania satelitów, katastroficznego zdarzenia G2+ w pierwszej i G3+ w drugiej. Liczy się wartości na granicach dekad w przesuwanym co rok oknie. To umowne kryterium ułatwia porównania. Ani wystąpienie, ani brak sygnału nie przesądza o samopodtrzymywaniu się kaskady.

Ekspozycja pasma to suma liczby obiektów przebywających w nim w każdej próbce pomnożonej przez długość przedziału w latach. Używa się chwilowej wysokości |r| − 6371 km. Sumę zdarzeń ze wszystkich prób dzielimy przez sumę obiektolat i mnożymy przez 100 000. Kolizja jest zapisywana raz w miejscu modelowanego rozpadu. Wskaźnik nie jest rocznym prawdopodobieństwem utraty pojedynczego obiektu. Gęstość jest średnią liczbą obecnych obiektów podzieloną przez objętość sferycznej powłoki w miliardach km³. Pasma są lewostronnie domknięte. W tabelach roboczych zapisano również pasma poniżej 300 i od 2000 km. Przy małej liczbie zdarzeń ranking wysokości może się zmieniać z kolejnymi losowaniami. Na wykresie 7 przedstawiono orientacyjne przedziały percentylowe 2,5–97,5% z 10 000 prób bootstrapowych. Losujemy całe przebiegi ze zwracaniem, zachowujemy te same indeksy dla wszystkich pasm i w każdej próbie dzielimy sumę zdarzeń przez sumę ekspozycji. Użyto generatora NumPy z ziarnem 2026. Porównanie pasm 300–500 i 700–900 km ma charakter eksploracyjny po obejrzeniu wyników. Niepewność modelu i selekcji pasm nie wchodzi do przedziału.

Czas życia fragmentu kończy powtórne zderzenie lub wejście w atmosferę. Chmura początkowa i test izolowany mają jednakowe okno obserwacji 100 lat. Odłamki z późniejszych kolizji analizuje się przez pierwszych 20 lat po narodzinach i włącza wyłącznie zdarzenia z lat 0–80. Do średniej wchodzi czas obserwowany do końca okna. Obiekt wciąż istniejący po 20 latach wnosi 20 lat, przy czym jego całkowity czas życia pozostaje nieznany. Przypisanie do pasma następuje według wysokości narodzin. Zaplanowane usunięcia i naturalne wejścia w atmosferę są liczone oddzielnie. Dziewięć początkowych odrzuceń jest odjętych w `drag_new`.

## Walidacja

Dla Iridium 33 i Cosmos 2251 zachowano oryginalną geometrię scenariusza z 10 lutego 2009 r. o 16:56 UTC, orbity kołowe na około 789 km i masy 560 oraz 900 kg. Prędkość zderzenia wynika z wektorów prędkości. Prawo liczebności NASA SBM zaimplementowane w projekcie to N(≥L) = 0,1 M^0,75 L^−1,71, z masą w kg i L w metrach. Nie jest ono niezależnym pomiarem. Otrzymujemy 1211,34 przed ograniczeniami. Porównanie ma charakter statystyczny. Rozmiar progowy SBM nie odtwarza procesu wykrywania radarowego.

- [NASA ODQN 17(1), s. 5](https://www.orbitaldebris.jsc.nasa.gov/quarterly-news/pdfs/odqnv17i1.pdf) podaje w styczniu 2013 odpowiednio 598 i 1603 skatalogowane odłamki, z czego na orbicie 479 i 1342.
- [NASA ODQN 20(1–2), s. 6, tabela 1](https://www.orbitaldebris.jsc.nasa.gov/quarterly-news/pdfs/odqnv20i1-2.pdf) podaje w styczniu 2016 odpowiednio 628 i 1668 skatalogowanych, z czego na orbicie 364 i 1141. Dla obu miesięcy użyto 1 stycznia jako reprezentatywnego dnia.
- W listopadzie 2026 wykorzystano dostarczone grupy TLE z CelesTrak. Grupy mają 109 i 581 wierszy satelitarnych, w tym identyfikatory obiektów macierzystych. Ścisła definicja DEB daje 108 i 580. Epoki TLE obejmują 30.10–12.11 oraz 27.10–12.11. Symulację kończy 12 listopada. Rozkłady wysokości TLE pochodzą z własnych epok elementów. Historyczne tablice oparte na wszystkich wpisach mają inną definicję. Stosunek liczebności z dwóch dat nie identyfikuje przeżycia pojedynczych obiektów.
- Użyto historycznego [F10.7 CelesTrak](https://celestrak.org/SpaceData/SW-All.csv) z 81-dniową średnią wycentrowaną, siatką gęstości 70–250 sfu, przybliżonym Ap i krokiem oporu do 10 dni. W pliku wejściowym 7650 dni oznaczono jako OBS i 17 jako INT. Skrypt `tools/prepare_solar.py` pozwala powtórzyć ekstrakcję z archiwalnego SW-All.csv. Pierwotne orbity i własności materiałowe, zwłaszcza stosunek powierzchni do masy, są przybliżone. [Opis NASA z 2013 r., s. 4](https://www.orbitaldebris.jsc.nasa.gov/quarterly-news/pdfs/odqnv17i1.pdf) wskazuje na różnice konstrukcji i szybszy zanik Iridium. Zastosowany wspólny typ SC nie odtwarza tej różnicy dostatecznie dobrze. Obserwacje nie posłużyły do dostrajania modelu.
- W porównaniu numerycznym losuje się 720 wspólnych chwil z roku dla katalogu początkowego bez ewolucji populacji. Przeliczenie prawdopodobieństw dla 6, 12 i 365,25 próbek w roku izoluje jedynie nieliniowość wagi w kroku. Nie jest pełnym testem zbieżności kaskady. Nazwy rodzin konstelacji wyznacza istniejący klasyfikator prefiksów. Poza scenariuszem bazowym wyniki skrajne mogą być silnie obciążone brakiem koordynacji faz. [J.-C. Liou, NASA, 2013, slajd 36](https://ntrs.nasa.gov/citations/20140000478) przytacza wcześniejsze projekcje jednej katastroficznej kolizji LEO co 5–9 lat dla innego środowiska. Zbieżność rzędu wielkości z taką projekcją nie waliduje obecnego modelu.
- Kontrole w `tools/analyse_nine.py` odrzucają brakujące pary, zmianę progu, niekompletne horyzonty, niespójny bilans liczby obiektów, wzrost energii kinetycznej w układzie środka masy, nadmierny błąd pędu lub masy dla kolizji katastroficznych i niewłaściwą konfigurację awarii. Testy są warunkiem spójności obliczeń. Nie potwierdzają kalibracji bezwzględnego ryzyka.

### Krótkoterminowa kontrola na tych samych obiektach

W badaniu 3 porównano niezależnie zmianę półosi wielkiej między 12.11.2026 o 12:00 UTC a epoką grudniowego GP, czyli w ciągu 48,399 dnia. Elementy początkowe i jednodniową pochodną ruchu średniego wyznaczono za pomocą SGP4 wyłącznie z listopadowych TLE. Funkcja `fitted_area_to_mass` z istniejącego importera wyznacza efektywne A/M z tej pochodnej. Model oporu używa nominalnego F10.7. Wartości grudniowe służą wyłącznie do identyfikacji par oraz wyznaczenia błędów końcowych. Dwa porównania kontrolne to niezmienna półoś i liniowe przedłużenie jej jednodniowego tempa zmian. Do testu wchodzą tylko obiekty dostępne w obu źródłach.

Plik `audit.json`, sekcja `arc_check`, zawiera statystyki. Jest to test zgodności z późniejszymi średnimi elementami orbitalnymi, także sprowadzonymi za pomocą SGP4 do wspólnej epoki. Nie są to niezależne pomiary pozycji w przestrzeni. Dla 20 brakujących dopasowań nie zakładamy automatycznie wejścia w atmosferę. Lepsza mediana i gorszy średni błąd bezwzględny względem ekstrapolacji liniowej pokazują, jak silny jest wpływ części orbit. Dopasowanie A/M do wcześniejszego ruchu znanego obiektu nie mówi, jak dobra będzie prognoza dla materiału powstałego po przyszłej kolizji.

## Pliki do dalszej analizy

| Plik | Zawartość |
|---|---|
| `annual.csv`, `summary.csv` | Lata 0–100 dla każdego przebiegu, statystyki lat 1, 10, 25, 50, 100 |
| `metrics.csv`, `metrics_summary.csv` | Miary końcowe, rozrzut i czasy oczekiwania. `t_first_g*` ma puste braki, `wait100_g*` uwzględnia pełne 100 lat bez zdarzenia |
| `paired_vs_closed.csv`, `paired_metrics.csv`, `differences.csv` | Różnice względem odniesienia dla zgodnych ziaren, statystyki i przedziały |
| `events.csv`, `cohorts.csv`, `altitude.csv` | Zdarzenia, śledzenie grup odłamków i przekroje liczebności wg półosi |
| `shells.csv`, `shells_summary.csv` | Ekspozycje i częstości według wysokości chwilowej dla okresów 0–10, 10–25, 25–50, 50–100 i 0–100 lat |
| `historical.json`, `historical_*.csv` | NASA, TLE, miary KS i Wassersteina, rozkłady h, osobne realizacje. W histogramach liczby TLE powtarzają się dla każdego ziarna, nie sumuj ich |
| `solar_cloud.*` | Identyczna chmura dla trzech cykli w każdym ziarnie, z wyłączonymi kolejnymi kolizjami |
| `runs.csv`, `manifest.json`, `audit.json`, `benchmark.json` | Kompletność, konfiguracje, skróty danych i kodu, weryfikacja oraz test na wspólnych stanach |

W arkuszach CSV użyto przecinka jako separatora kolumn i kropki dziesiętnej. Wartości puste oznaczają brak zastosowania miary lub brak zdarzenia. W `shells_summary.csv` częstość łączna `pooled_per_100k` jest ważona ekspozycją, a `events_per_100k_mean` przypisuje ten sam ciężar każdej realizacji z dodatnią ekspozycją.

## Korekta syntetycznej kolizji RB/SC

Syntetyczny człon rakiety otrzymuje typ RB i brak sterowalności, a satelita typ SC. Poprzednio oba miały typ `unknown`, co uruchamiało zastępcze przypisywanie fragmentów i mogło pozostawić prawie cały lżejszy obiekt jako jedną pozostałość. Zmiana nie kalibruje masy dużych pozostałości konstrukcyjnych. Nie zmieniono protokołu Unity.

Po tej zmianie należy przeliczyć 30 przebiegów wariantów `impact`, `impact_500`, `impact_1000` i 30 izolowanych chmur w badaniu 6. Pozostałe 140 przebiegów nie wywołują zmienionej funkcji. Narzędzie `tools/refresh_impact.py` zachowuje ich oryginalne skróty, sprawdza dokładnie znaną wersję źródeł oraz oryginalny katalog, weryfikuje sumy plików i dopiero po pełnym audycie może zastąpić raporty. Nie mieszamy innych wersji kodu ani NumPy. W przypadku dwóch trybów obliczeń (Python/C++) manifest i raport jawnie wskazują tę różnicę. Kopia poprzednich wyników pozostaje w ignorowanym folderze `results/nine_before_parent_fix/`.

```powershell
uv run --frozen python tools/refresh_impact.py --workers 4 --publish
# Jeśli wcześniej skompilowano akcelerator, dodaj --fast.
```

Skróty tekstowych źródeł w `study.provenance()` są po korekcie liczone z jednolitymi końcami LF, niezależnie od ustawień Git dla Windows. Katalog lokalny nadal jest sprawdzany bajt po bajcie. W przypadku innych różnic przerwij odświeżanie; nie zmieniaj ręcznie zapisanych skrótów.
