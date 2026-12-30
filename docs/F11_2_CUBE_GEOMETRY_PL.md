# F11.2 — atrybucja intensywności CUBE i geometria orbit

## Cel

Rozdzielić zależność intensywności od szerokości CUBE, korelacji faz,
klas par, rozłączności radialnej oraz nasycenia prawdopodobieństwa.
To diagnostyka nieruchomej populacji (zmieniają się fazy i orientacja orbit),
bez kolizji, awarii, narodzin, oporu atmosferycznego i manewrów.
Nie zmienia silnika ani domyślnych parametrów.

## Uruchomienie

```powershell
uv run pytest -q tests/test_cube_geometry_audit.py
uv run python .\tools\audit_cube_geometry.py --samples 720 --phase-control
uv run python .\tools\audit_cube_geometry.py --samples 720 --unknown-propulsion passive --output results/f11_2_passive_propulsion.json
uv run pytest -q
```

Domyślny raport: `results/f11_2_cube_geometry.json`. Katalog lokalny jest
wymagany. Raport nie zawiera identyfikatorów ani nazw pojedynczych obiektów.
Wariant `time` odtwarza próbki F11.1 (30 dni, seed 912, te same chwile i
przesunięcia siatki). `random_phase` losuje niezależne anomalie średnie,
pozostawiając pozostałe elementy i własności fizyczne. Jest to eksperyment
czułości, a nie poprawka synchronizacji konstelacji.

Dla każdej komórki 5/10/20 km i unikania 0/0.9:

- suma ekspozycji lambda i jej średnia annualizowana;
- rozkład na trzy rozłączne klasy par wg `controlled`, oraz nakładające się
  maski (tag konstelacji, Starlink, zakresy radialne, prędkość względna);
- nasycenie lambda >= 1 oraz suma prawdopodobieństw liniowych i Poissona
  dla 1 h, 6 h i 24 h, przy tych samych stanach orbitalnych;
- liczba kandydatów i próbki annualizowane, SHA-256 źródeł i katalogu.

Rozłączność radialna: max(rp_i-ra_j, rp_j-ra_i) - (radius_i+radius_j)/1000.
Dodatni wynik wyklucza kontakt w przyjętych stałych elipsach Keplera.
Nie dowodzi braku realnego ryzyka przy perturbacjach krótkookresowych,
błędach elementów orbitalnych, zmianach orbit i niepewności wymiarów.
Nie stosujemy tej maski do odrzucania kolizji w silniku.

## Wynik referencyjny (720 próbek, 32 589 obiektów)

| CUBE [km] | Suma bez unikania | Starlink-Starlink | Inne pary | Suma z unikaniem 0.9 |
|---|---:|---:|---:|---:|
| 5 | 247.793 | 240.952 | 6.841 | 25.590 |
| 10 | 139.796 | 133.374 | 6.422 | 15.634 |
| 20 | 89.337 | 82.646 | 6.691 | 10.563 |

To nie są liczby zaobserwowanych zderzeń. Po odjęciu Starlink-Starlink
łączna pozostała intensywność jest podobna, lecz nie gwarantuje to
zbieżności każdej klasy par. Przy 5 km bez unikania liczba nasyceń dla
24 h wynosi 203, a dla 1 h i 6 h zero. Zmiana kroku nie usuwa zależności
surowej intensywności od rozmiaru CUBE. Suma prawdopodobieństw nie
uwzględnia jeszcze konfliktów par ani aktualizacji populacji.

Losowanie faz daje surowe intensywności 276.780 / 151.574 / 93.228;
nie usuwa zależności od rozmiaru CUBE. Dla par o rozłącznych zakresach
radialnych otrzymujemy 6.105 / 9.738 / 21.737 rocznie przed unikaniem.
Ograniczenie wyłącznie radialne nie rozwiąże głównego problemu.

Wniosek: rozbieżność jest skoncentrowana w kolizjach wewnątrz konstelacji.
Nie dowiedziono błędu wzoru CUBE, ale wykazano niedostateczną odporność
jego przybliżenia na silnie ustrukturyzowany rozkład orbit. Nie wolno
arbitralnie wyzerować konstelacji ani dopasować 0.9 do oczekiwanej liczby.
Dalsza praca powinna porównać warunkowy model zderzeń z niezależnym
modelem geometrii orbit i uwzględnić operacyjne manewry oraz awarie.

Bibliografia: Survey of the Current Activities in the Field of Modeling
 the Space Debris Environment at TU Braunschweig (2018),
 https://www.mdpi.com/2226-4310/5/2/37
 (CUBE i Orbit Trace, filtrowanie obiektów zsynchronizowanych).
