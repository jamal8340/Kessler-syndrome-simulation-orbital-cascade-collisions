# F9.9.1 — zgodność prawa pola przekroju NASA SBM 1998

Raport NASA Standard Breakup Model 1998 Revision, sekcja 4, równania (4-1) i (4-2),
nie używa jednego współczynnika dla całego zakresu charakterystycznej długości.

- dla `Lc <= 0.00167 m`: `A = 0.540424 * Lc^2` (przybliżenie fragmentu jako kostki);
- dla `Lc >= 0.00167 m`: `A = 0.556945 * Lc^2.004707` (płyta o grubości zależnej od rozmiaru).

Dotychczas kod używał pierwszej zależności także dla domyślnego `Lc >= 0.1 m`.
Poprawka wprowadza wspólną funkcję pola oraz jej odwrotność i stosuje je zarówno
w generatorze fragmentów, jak i w estymacji parametrów katalogowych oraz przy
przeskalowaniu masy chmury. Zachowana jest ciągłość numeryczna w punkcie 1.67 mm.

To poprawia jedną konkretną zależność geometryczną. Nie oznacza pełnej zgodności
z NASA SBM: osobno pozostają do audytu rozkłady masy, A/M, Δv i składniki ejecta/target.

Źródło: NASA, *Standard Breakup Model, 1998 Revision*, LMSMSS-32532,
sekcja 4, równania (4-1), (4-2).
