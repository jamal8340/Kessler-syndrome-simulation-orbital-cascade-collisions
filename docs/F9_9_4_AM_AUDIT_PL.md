# F9.9.4 – audyt A/M

Narzędzie eksperymentalne, bez zmiany silnika. Johnson et al. (2001), DOI
10.1016/S0273-1177(01)00423-9, równania 5–7. Rozkład SOC dla Lc do 8 cm,
S/C i R/B od 11 cm. Przejście 8–11 cm jako liniowa mieszanina rozkładów
w długości (jawna decyzja eksperymentalna); współczynniki zaokrąglono
przez interpolację między końcami przedziałów. Nie jest to potwierdzenie
pełnej zgodności z implementacją EVOLVE.

Uruchomienie: `uv run python tools/audit_nasa_am.py --samples 100000`.
Raport: `results/f9_9_4_am_audit.json`.

Masy przed ograniczeniem obliczamy z wartości oczekiwanej A*10^(-chi)
 dla mieszaniny normalnej, całkując po różniczkowym rozkładzie liczebności
 od 1 mm do 1 m. Wyniki nie stanowią fizycznie zrealizowanej chmury:
 mogą przekraczać dostępną masę. Nie ma populacji poniżej 1 mm ani dużych
 pozostałości. S/C i R/B to skrajne warianty jednorodne, a nie rekonstrukcje
 konkretnych zdarzeń. Dla wysokiego A/M wpływ ciśnienia promieniowania
 słonecznego ogranicza wiarygodność oszacowań masy. Następny etap:
 uzgodnienie reguły zamknięcia masy i przypisania typu rodzica.
