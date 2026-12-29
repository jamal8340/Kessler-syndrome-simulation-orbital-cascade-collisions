# F9.9.3.2 — wykonalność alternatywnego zamknięcia masy

Audyt diagnostyczny, bez zmian w silniku. Porównuje rzeczywisty wynik
`simulate_collision()` z populacją próbek o Lc od 0,1 m do 1 m, której
liczność jest różnicą skumulowanych N(>Lc). Sprawdza, ile masy pozostaje
na osobny przedział dużych fragmentów. Dla 2, 4 i 8 próbnych fragmentów
przy reprezentatywnym Lc = 1 m losuje A/M według bieżącej funkcji i mierzy,
czy próbna masa mieści się w reszcie. Rezerwy 0, 10 i 20% całkowitej masy
są wyłącznie analizą wrażliwości, nie modelem masy poniżej 10 cm.

Raportuje również hipotetyczny wspólny mnożnik A/M, potrzebny do dokładnego
zamknięcia pozostałej masy przy ustalonych rozmiarach. Nie stosuje tego
mnożnika ani nie tworzy nowej chmury. Mnożnik równy 1 oznacza, że nie byłaby
potrzebna zmiana A/M; brak dodatniej reszty oznacza niewykonalność takiego
wariantu. Samo zmieszczenie próbnych mas w budżecie nie oznacza zamknięcia
masy ani poprawności fizycznej.

Przypadki: dwa scenariusze z F9.9.3.1, przykładowe masy i prędkości z rys. 3
Krisko (2011) oraz syntetyczny przypadek niekatastroficzny. Promienie trzech
ostatnich przypadków są założeniami. W przypadkach niekatastroficznych
rozbijamy obecną resztę na część poza budżetem wyrzutu i niewykorzystany
budżet wyrzutu — wyłącznie algebraicznie.

NASA opisuje osobny końcowy przedział dużych fragmentów w katastroficznych
kolizjach, ale nie narzuca w tym opisie uniwersalnej liczby 2–8 dla kolizji;
ten zakres dotyczy przedstawionego modelu eksplozji. Aktualny sampler A/M
jest uproszczony i nie modeluje wiarygodnie całej populacji 1 mm–10 cm.
Nie należy wybierać produkcyjnej metody wyłącznie na podstawie tego audytu.

Źródło: P. Krisko, Proper Implementation of the 1998 NASA Breakup Model,
ODQN 15(4), 2011, s. 4–5:
https://www.orbitaldebris.jsc.nasa.gov/newsletter/pdfs/odqnv15i4.pdf#page=5

```powershell
uv run python .\tools\compare_mass_closure.py --seeds 500
uv run pytest -q tests/test_mass_closure_comparison.py
```

Wynik: `results/f9_9_3_2_mass_closure_comparison.json`.
