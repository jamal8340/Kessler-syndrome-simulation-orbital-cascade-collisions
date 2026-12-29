# Rozszerzony katalog orbitalny (GP/OMM + SATCAT)

## Uruchomienie lokalne

Zaloguj się do Space-Track i pobierz najnowsze GP w formacie CSV. Pobierz też
SATCAT CSV z CelesTrak. Nie zapisuj danych logowania w kodzie ani w repozytorium.
Skrypt nie łączy się z Internetem i nie zmienia pierwotnego katalogu TLE.

PowerShell, z katalogu głównego projektu:

```powershell
uv run python src/data_pipeline/import_full_catalogue.py --gp "$HOME\Downloads\gp_full.csv" --satcat "$HOME\Downloads\satcat.csv"
uv run pytest -q
uv run python -m kessler_sim.cascade --scenario catalogue_full --years 0.1 --seed 1 --solar-cycle nominal --output data/local/full_catalogue/smoke.json
```

Scenariusz `catalogue` nadal używa pierwotnego zestawu (listopad 2026), a
`catalogue_full` używa nowego lokalnego pliku
`data/local/full_catalogue/catalogue_full.json`. Importer zapisuje obok raport
`catalogue_full.summary.json`. Istniejący snapshot nie jest nadpisywany bez
`--force`. Opcjonalne `--epoch` ustala epokę UTC, `--max-age-days` ogranicza
wiek wejściowych elementów (domyślnie 10 dni). Domyślna epoka to najnowsza epoka GP
niepóźniejsza niż bieżący czas UTC; rekordy z przyszłą epoką są pomijane i liczone
w `future_epoch`. Jeśli potrzebujesz innej epoki, podaj ją jawnie przez `--epoch`.
Zapis alternatywny przez `--output` (tylko w katalogu lokalnym) pozwala
zachować kopię snapshotu, ale scenariusz domyślnie czyta standardową nazwę.

Dane źródłowe i pochodne zawierające elementy orbitalne/identyfikatory pozostają
lokalne (`data/local/` jest ignorowany przez Git). Przed udostępnianiem innym
sprawdź warunki korzystania ze Space-Track. Nie commituj surowych GP/SATCAT ani
pełnego snapshotu czy raportu przebiegu z danymi obiektowymi. Do powtarzalności
importu zapisz lokalnie oba CSV, epokę, ustawienia, sumy SHA-256 i wersję kodu.

## Import i klasyfikacja

- Łączenie po NORAD_CAT_ID; typ z GP ma pierwszeństwo, SATCAT uzupełnia nieznany
  typ. Niezgodności i brak metadanych są raportowane.
- Jeden rekord GP na ID, najnowszy nie późniejszy niż wspólna epoka i nie starszy
  niż zadany limit. Odrzucenie rekordów zdeorbitowanych, niepoprawnych orbit lub
  błędów SGP4; konflikt dwóch różnych rekordów o tej samej epoce przerywa import.
- OMM/CSV → `sgp4.omm.initialize` → średnie elementy TEME w jednej epoce oraz
  jednodniowe oszacowanie ndot, jak w istniejącym loaderze TLE. Nie konwertujemy
  CSV do TLE. Zachowujemy numery sześciocyfrowe. Obecna przestrzeń identyfikatorów
  silnika rezerwuje ID od 1 000 000 dla odłamków syntetycznych, więc importer
  jawnie odmawia importu realnych ID z tego zakresu zamiast tworzyć kolizję ID.
- Kody operacyjne SATCAT `+ P B S X` oznaczają aktywny payload; `-` nieaktywny,
  brak/`?` nieznany. Status `D` jest odrzucany. Aktywność nie oznacza automatycznie
  napędu: istniejąca tabela typów określa `maneuverable`, a nieznane aktywne
  payloady nadal mają wcześniejsze założenie o napędzie (liczone w raporcie).
- Nieaktywny payload zachowuje oszacowanie masy i przekroju całego satelity,
  ale staje się pasywny. W istniejącym UI/silniku należy do kategorii `debris`,
  jego szczegółowa klasyfikacja pozostaje w lokalnym snapshotcie. Obiekt o
  nieznanym statusie payloadu jest również pasywny (założenie konserwatywne
  względem kontroli, niekoniecznie górna granica ryzyka). Nieznany typ obiektu
  korzysta jawnie z zastępczych parametrów odłamka (`unknown_proxy`).
- Masy, geometrie i A/M pochodzą z dotychczasowych funkcji `object_parameters`
  oraz dopasowania oporu. Dla pasywnych satelitów dopasowane A/M jest parametrem
  efektywnym; nie jest bezpośrednim pomiarem fizycznej powierzchni. Typy członów
  rakiet i nieznanych satelitów pozostają w dużej mierze oszacowaniami. Dla
  rozpoznanych chmur historycznych pozostaje limit masy rodzica. Usuwamy tylko
  członków ISS/CSS z jawną relacją dokowania SATCAT, nie obiekty po prostu bliskie.
- Loader nowego katalogu dodaje całą populację wektorowo i zachowuje `ndot`,
  `am_m2_per_kg` oraz `maneuverable`. Standardowy loader i scenariusze historyczne
  są niezmienione. `--initial-impact` działa również z `catalogue_full`.

Źródła formatów: https://celestrak.org/NORAD/documentation/gp-data-formats.php,
https://celestrak.org/satcat/satcat-format.php,
https://celestrak.org/satcat/status.php,
https://www.space-track.org/documentation .

## Ograniczenia i kolejne testy

Rozszerzony katalog obejmuje śledzone, publicznie dostępne obiekty z elementami
GP; nie wszystkie istniejące odłamki, zwłaszcza małe i nieśledzone. Średnie
parametry fizyczne oraz status satelitów są obarczone niepewnością. Sam większy
katalog nie rozwiązuje problemu kalibracji Cube Method, fragmentacji ani
rzeczywistych manewrów unikowych. Raport importu pozwala sprawdzić pokrycie
metadanych, odrzucone rekordy, liczbę typów, kontrolowanych satelitów i założenia.

Porównanie wcześniejszego katalogu z nowym jest orientacyjne, ponieważ oba
pochodzą z różnych epok. Aby izolować wpływ kompletności katalogu, przygotuj
później podzbiory z tego samego snapshotu i identycznej epoki, przy tych samych
parametrach i wielu seedach. Nie traktuj różnicy liczby kolizji z jednego przebiegu
jako dowodu jakości modelu. Najpierw wykonaj import, sprawdź raport i testy,
a potem krótki przebieg na obu scenariuszach.
