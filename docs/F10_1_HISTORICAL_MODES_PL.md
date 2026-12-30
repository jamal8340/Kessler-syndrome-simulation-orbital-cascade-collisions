# F10.1 — porównanie historycznych chmur fragmentów

Uruchom `uv run python .\tools\validate_historical_modes.py --seeds 100` z katalogu repozytorium. Wynik: `results/f10_1_historical_modes.json`. Testy: `uv run pytest -q tests/test_historical_modes.py`.

Dwa istniejące scenariusze (Iridium/Cosmos i Fengyun), 100 seedów na każdy z czterech wariantów: legacy, legacy+pozostałości, parental, parental+pozostałości. Bez zmiany scenariuszy źródłowych i silnika. Parametry i geometria historyczna pozostają idealizowane. Dla Fengyun klasyfikacja interceptora jako RB to założenie testowe; jego masa i trajektoria nie są niezależnie zwalidowane. W porównaniu z TLE analizujemy tylko odłamki satelity Fengyun, nie interceptora.

Porównujemy natychmiastowe rozkłady inklinacji, perygeum, apogeum i okresu z późnymi obserwacjami TLE, z użyciem empirycznych odległości KS oraz Wassersteina (w jednostkach danej zmiennej). Zapisujemy także liczbę fragmentów, bilans masy/pędu/energii, filtr orbitalny, pozostałości i skalowanie CM. Raport zawiera wyniki per seed i hashe źródeł/TLE. Brak danych liczony jako null; nie jako zerowa odległość.

To nie jest walidacja w tej samej epoce: nie propagujemy chmur przez lata, nie modelujemy selekcji obserwacyjnej, a elementy średnie TLE i elementy bezpośrednio po zderzeniu nie są identyczną konwencją. KS to opis różnicy, nie test istotności. Seedy są wspólne, ale losowania nie muszą odpowiadać sobie fragment po fragmencie. Nie wybieramy modelu tylko na podstawie tych odległości. Następny etap: diagnoza wpływu globalnej kontrakcji CM w Fengyun oraz porównanie po ewolucji do wspólnej epoki.
