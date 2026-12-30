# F11.3 — I-CUBE z opcjonalną kontrolą geometrii orbit

## Cel i status

F11.2 wykazał, że na katalogu 32 589 obiektów intensywność CUBE jest zdominowana
przez kontrolowane satelity. Losowanie niezależnych faz nie usuwało zależności
od skali przestrzennej. Nie jest to dowód, że prawdziwe ryzyko tych par wynosi
zero. Nie stosujemy wykluczenia według nazwy konstelacji.

F11.3 dodaje **eksperymentalny model produkcyjny**, dostępny przez CLI, również
w `ensemble`. Bez nowych flag stary algorytm i jego domyślne parametry pozostają
bez zmian. Wyniki nie stanowią jeszcze skalibrowanej prognozy liczby kolizji.

## Sferyczne I-CUBE

Dla jawnego promienia `R = --encounter-radius-km` wyszukujemy wszystkie
nieuporządkowane pary o odległości <= R za pomocą `scipy.spatial.cKDTree`.
Nie powielamy par, uwzględniamy sąsiednie obszary przestrzeni i sortujemy według
ID, aby zachować powtarzalność. SciPy jest już zależnością projektu.

Ekspozycja pary to `lambda = pi*((radius_a_m+radius_b_m)/1000)^2 * v_rel * dt /
(4*pi*R^3/3)`. R jest promieniem estymatora gęstości, a nie fizycznym promieniem
obiektu. W tym trybie `cube_km` i przesunięcie siatki nie wpływają na pary ani
na intensywności. Promień R nadal ma wpływ na wynik, zwłaszcza dla cienkich
powłok orbitalnych. Nie wolno interpretować niezależności od siatki jako
zbieżności względem fizycznego promienia.

Zachowujemy wygaszanie ryzyka par kontrolowanych, wykluczenie młodego rodzeństwa,
losowanie Poissona lub liniowe (według ustawienia), zakaz wielokrotnego zderzenia
obiektu w jednej próbce, osobne strumienie RNG oraz istniejący silnik fragmentacji.
Dla małych promieni warto porównać kroki 1 h i 6 h; Poisson nie usuwa błędu
kwadratury przy rzadkim próbkowaniu. KDTree przechowuje listę znalezionych par:
w bardzo gęstej chmurze koszt pamięci nadal rośnie z liczbą par.

## Opcjonalna geometria kontrolowanych satelitów

`--controlled-geometry-margin-km M` aktywuje filtr tylko dla dwóch obiektów,
które w chwili próbkowania mają status `controlled`. Po awarii filtr nie
obowiązuje dla tej pary. Domyślnie filtr jest wyłączony. Nie ma podziału po
operatorze ani nazwie. Wszystkie pozostałe pary korzystają z I-CUBE bez filtra.

Niech D będzie sumą promieni fizycznych (w km), M i małego zabezpieczenia
numerycznego. M oznacza **założoną granicę względnego odchylenia 3D** od
zamrożonych elips średnich, a nie odchylenie standardowe ani znaną kowariancję.
Jeżeli zakresy radialne elips dzieli więcej niż D, nominalne tory nie mogą
zbliżyć się na D. Dla niekoplanarnych elips stosujemy dodatkowo konserwatywny
warunek oparty na linii węzłów wzajemnych:

- Jeśli dwa punkty orbit są od siebie nie dalej niż D, odległość każdego
  punktu od płaszczyzny drugiej orbity nie przekracza D. Dla orbity k z
  perygeum rp_k i kątem między płaszczyznami I oznacza to sąsiedztwo jednego
  z dwóch węzłów o półkącie delta_k = asin(D/(rp_k*sin(I))).
- Sprawdzamy, czy przeciwległe węzły nie mogą się zbliżyć: dolna granica
  różnicy rzutów na linię węzłów to rp_1*cos(delta_1)+rp_2*cos(delta_2).
- W sąsiedztwie każdego z dwóch węzłów ograniczamy przedział promienia z
  równania r = p/(1 + e_vec dot u). Dla węzłowego wektora jednostkowego w,
  kierunku prostopadłego w płaszczyźnie t i |theta|<=delta zmiana mianownika
  nie przekracza |e_vec dot w|*(1-cos(delta)) + |e_vec dot t|*sin(delta).
- Wykluczamy tylko wtedy, gdy przeciwległe węzły nie mogą się spotkać i oba
  przedziały odpowiadających sobie węzłów są rozłączne o więcej niż D.
  Jeżeli granica nie rozstrzyga, np. dla orbit prawie koplanarnych, pozostaje
  dotychczasowe ryzyko; brak wykluczenia nie oznacza przecięcia torów.

To warunek wystarczający rozłączności dla **zamrożonych nominalnych elips**,
nie pełny MOID, nie obliczenie prawdopodobieństwa koniunkcji i nie model
sterowania konstelacją. TLE oraz nasza propagacja nie zapewniają ograniczenia
błędu do M. Dlatego nie wolno włączać filtra z M=0 jako realnego założenia
operacyjnego. Nawet przy dużym M nie twierdzimy, że oszacowaliśmy fizyczne
ryzyko; porównanie marginesów jest eksperymentem czułości.

## Uruchomienie i odtwarzalność

```powershell
uv run pytest -q tests/test_icube.py
uv run python .\tools\validate_icube.py --samples 720
uv run python -m kessler_sim.cascade --scenario catalogue_full_remnants --years 0.0833333333 --seed 1 --encounter-radius-km 10 --step-s 21600 --probability poisson --output results/f11_3_smoke.json
```

Wariant eksperymentalny z filtrem: do ostatniej komendy dodać
`--controlled-geometry-margin-km 5` oraz zmienić nazwę raportu. Wartość 5 km
jest wyłącznie przykładem czułości; nie jest skalibrowaną wartością.
`--active-pair-avoidance` pozostaje istniejącym parametrem. Raport zapisuje
pełną konfigurację, `encounter_kernel` i `geometry_excluded_pairs`. Nazwy
pól `cube_intensity`, `cube_probability` i `origin=statistical_cube` zostają
ze względu na zgodność z poprzednimi raportami i Unity; typ estymatora
jest jawnie zapisany w `encounter_kernel` także dla każdego zdarzenia.

Audyt `validate_icube.py` używa zamrożonej populacji i tych samych stratyfikowanych
czasów co F11.2 (seed 912, 30 dni). Porównuje R=5,10,20 km, M=wyłączony/0/1/5 km,
unikanie 0/0.9 oraz krok 1/6/24 h. Nie zmienia katalogu ani nie losuje kolizji
w przebiegu audytu. Na pierwszej próbce konfrontuje wektorowe obliczenie
z produkcyjnym samplerem i zmienia dawną szerokość siatki. Dane o nasyceniu
odnoszą się do intensywności >=1, a nie faktycznych kolizji.

## Kryteria i dalsza walidacja

- Zgodność listy sąsiadów z niezależnym przeglądem wszystkich par.
- Niezależność od siatki dla tego samego R oraz permutacji wejścia.
- Poprawna objętość sfery, jednostki, unikanie, cooldown, awaria, konflikty.
- Filtr nie wyklucza rzeczywistych przecięć nominalnych orbit; wykrywa także
  rozłączne tory przy nakładających się przedziałach radialnych.
- Pozostaje weryfikacja szerokości kernela, marginesu i unikania na niezależnych
  danych o koniunkcjach/kolizjach, z uwzględnieniem rzeczywistej niepewności,
  korelacji faz i manewrów. Jeżeli nie ma takich danych, przedstawiamy zakres
  wyników, nie jedną „prawdziwą” częstość. F11.3 nie poprawia historycznego
  rozkładu A/M ani modelu atmosfery.

Inspiracja: *An Introduction to a New Space Debris Evolution Model: SOLEM*,
DOI: 10.1155/2019/2738276 (sferyczny I-CUBE).
Ograniczenia geometrii w CUBE omawia także *Simulation of satellites and
constellations for the assessment of collision avoidance operations*,
DOI: 10.1007/s12567-022-00471-y. Filtr graniczny powyżej jest własnym
rozwiązaniem dla tego projektu, nie implementacją pełnego Orbit Trace.
