# F8.3 — wrażliwość na nieznaną zdolność do manewrowania

Status operacyjny w SATCAT nie jest dowodem posiadania działającego napędu.
GCAT uzupełnia masę/geometrię, ale nie rozstrzyga tej kwestii. W F8.2 nadal
istnieją aktywne `payload_unknown` z założoną zdolnością do manewrowania.

Dwa warianty na tym samym lokalnym snapshocie:

- `catalogue_full`: dotychczasowe flagi, bez zmiany zachowania.
- `catalogue_full_conservative`: `unknown_propulsion=passive`, wyłącza
  manewrowanie tylko obiektom z `category=active`, `object_class=active_payload`,
  `object_type=payload_unknown`, którym poprzednio przypisano manewrowanie.
  Zachowuje aktywny status, masę, geometrię, A/M, epokę i elementy orbitalne.
  Silnik nie utrzymuje im orbity ani nie uwzględnia ich jako kontrolowanych
  przy unikaniu kolizji. Nie są to zdarzenia awarii (`failed_by_end`).

To dwa założenia modelowe, nie potwierdzone granice rzeczywistego ryzyka.
Zdolności znanych rodzin pozostają oszacowaniami, a pasywne A/M może nadal
być niepewne. GCAT nie zmienia etykiety `payload_unknown` po uzupełnieniu masy.
Nie zmieniamy ani nie duplikujemy danych wejściowych.

## Porównanie

```powershell
uv run python -m kessler_sim.cascade --scenario catalogue_full --years 1 --seed 1 --solar-cycle nominal --output data/local/full_catalogue/propulsion-assumed-s1.json
uv run python -m kessler_sim.cascade --scenario catalogue_full_conservative --years 1 --seed 1 --solar-cycle nominal --output data/local/full_catalogue/propulsion-passive-s1.json
```

Porównuj `controlled_initial`, `controlled_final`, `drag_reentries`,
`expected_collisions`, `secondary_collisions`, `final_alive` i status zakończenia.
Pojedynczy seed jest testem technicznym, nie wynikiem statystycznym. Do badań
powtórz dla wielu seedów z identycznym snapshotem i ustawieniami.
