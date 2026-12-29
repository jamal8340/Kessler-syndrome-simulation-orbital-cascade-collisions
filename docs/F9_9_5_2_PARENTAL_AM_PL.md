# F9.9.5.2 — eksperymentalny A/M zależny od rodzica

Domyślny `am_model: "legacy"` pozostaje bez zmian. Tryby `SC` i `RB`
są jednorodnymi wariantami porównawczymi. Nowy tryb `parental` działa
wyłącznie przy katastroficznej kolizji dwóch obiektów o znanych typach.

## Założenia i ograniczenia

- Katalog pełny: `active_payload`, `inactive_payload` i
  `unknown_status_payload` mapują się na SC, `rocket_body` na RB.
  Jeśli brak `object_class`, tylko jawna kategoria `rocket_body` daje RB.
  Inne obiekty (w tym debris i fragmenty nowej generacji) pozostają `unknown`.
  Dla ręcznych obiektów scenariusza można podać `am_parent_type: "SC"` lub `"RB"`.
  Pozostałość niekatastroficzna zachowuje typ celu.
- Kandydat otrzymuje rodzica przed losowaniem A/M, z prawdopodobieństwem
  proporcjonalnym do masy rodzica. To hipoteza robocza, nie reguła NASA.
  Globalne prawo liczby i rozmiarów (w tym wspólne L_max) nie zmienia się.
  Nie zapewnia to indywidualnej granicy geometrycznej dla każdego rodzica.
- Każdy rodzic ma osobny budżet masy. W ramach budżetu zachowano dotychczasowe
  odrzucanie najcięższych kandydatów. Nie dokonujemy jeszcze fizycznego
  podziału reszty na małe fragmenty i duże pozostałości.
- Nieznany typ jednego z rodziców lub kolizja niekatastroficzna powodują
  jawny powrót do legacy (`am_model_effective` opisuje przyczynę).
- Silnik wykorzystuje przypisania samplera bez ponownego przypisywania
  fragmentów do rodziców. Nadal obowiązują ograniczenia pędu, energii i CM.
- Przejście A/M 8–11 cm pozostaje eksperymentalne; zgodność z pełnym EVOLVE
  nie jest deklarowana. Nie zmieniono wartości limitu Δv ani jego progu.
- `sampled_count_above_cap_before` liczy bezpośrednio przekraczające limit
  wektory po centrowaniu pędu i przed przycięciem, przed rekonstrukcją chmur.
  Nie oznacza liczby wszystkich wektorów zmienionych wskutek ponownego
  centrowania i wspólnego skalowania. Przy wyłączonym limicie licznik to 0.

## Uruchomienie

W scenariuszu opt-in:

```json
{"am_model": "parental"}
```

W każdym obiekcie ręcznym można jawnie podać `am_parent_type`.
Porównanie bez propagacji orbitalnej:

```powershell
uv run python .\tools\compare_parental_am.py --seeds 500
uv run pytest -q tests/test_parental_am.py tests/test_parental_am_engine.py
```

JSON: `results/f9_9_5_2_parental_am.json`.
Warianty SC/RB dla obu geometrii są analizą wrażliwości, nie przypisaniem
rzeczywistych typów do Fengyun i impaktora. Wartości wejściowe pochodzą
z dotychczasowych eksperymentów. Przed zmianą trybu domyślnego potrzebne
są fizyczne domknięcie masy i walidacja historyczna oraz niepewność
przypisania fragmentów do rodziców.
