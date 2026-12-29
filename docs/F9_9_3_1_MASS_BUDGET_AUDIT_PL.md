# F9.9.3.1 — Audyt budżetu masy fragmentów

## Cel

To narzędzie diagnostyczne odtwarza etap próbkowania i przycinania masy z
`src/collision_physics/fragmentation.py`. Nie zmienia kodu produkcyjnego ani
nie implementuje jeszcze nowego modelu fizycznego.

## Uruchomienie

```powershell
uv run python .\tools\audit_mass_budget.py --seeds 500
```

Domyślny wynik:

```text
results\f9_9_3_mass_budget_audit.json
```

Można zmienić liczbę seedów, początkowy seed i próg śledzenia:

```powershell
uv run python .\tools\audit_mass_budget.py --seeds 1000 --seed-start 0 --l-min-m 0.1
```

## Co raportuje narzędzie

- surową sumę mas wszystkich wylosowanych kandydatów;
- budżet masy;
- liczbę i masę kandydatów zachowanych oraz odrzuconych przez aktualną regułę;
- udział seedów, w których surowa masa kandydatów przekracza budżet;
- medianę Lc, A/M i masy odrzuconych kandydatów;
- liczbę i masę próbek o `Lc > 1 m`;
- resztową masę `total_parent_mass - retained_tracked_fragment_mass`;
- algebraiczny błąd zamknięcia masy.

## Ważna interpretacja

`dropped_candidate_mass_kg` jest masą odrzuconych, hipotetycznych próbek.
Nie jest fizyczną masą utraconą w symulacji.

`remnant_residual_mass_kg` jest resztą obliczoną po odjęciu zachowanych
fragmentów od całkowitej masy rodziców. Obecny kod nie rozdziela tej reszty
na małe fragmenty poniżej progu śledzenia i fizyczne duże pozostałości.

Raport pokazuje więc, czy obecna metoda selekcji zniekształca populację
kandydatów. Nie stanowi walidacji całego modelu ani propagacji orbitalnej.

## Odniesienie do NASA

P. Krisko, *Proper Implementation of the 1998 NASA Breakup Model*,
Orbital Debris Quarterly News, Vol. 15, Issue 4, October 2011, p. 5.

Dokument wyjaśnia, że dla kolizji katastroficznych rozkład potęgowy jest
uzupełniany kilkoma dużymi fragmentami w końcowym przedziale, aby zamknąć
bilans masy. Dla kolizji niekatastroficznych końcowy fragment jest pojedynczą,
masywną pozostałością odpowiadającą skraterowanemu celowi.

Źródło:
https://www.orbitaldebris.jsc.nasa.gov/quarterly-news/pdfs/ODQNv15i4.pdf#page=5
