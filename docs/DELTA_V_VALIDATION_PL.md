# F9.3 — diagnostyka Δv i rozrzutu fragmentów

## Co dodaje etap F9.3

Każde zdarzenie rozpadu zawiera teraz w `event.delta_v_diagnostics` zwięzłe statystyki prędkości fragmentów. Dane trafiają automatycznie do `events[]` w raporcie JSON z `kessler_sim.cascade`.

Raport rozróżnia dwie wielkości:

- `kick_speed_mps` — prędkość kopnięcia po centrowaniu chmur i ograniczeniu energii, mierzona względem środka własnej chmury. To wielkość najbliższa Δv z empirycznego modelu NASA SBM.
- `fragment_delta_v_mps` — rzeczywista zmiana prędkości używana przez silnik. Dla zderzenia katastroficznego jest liczona względem prędkości pierwotnego rodzica; dla niekatastroficznego względem środka masy (CM). To rozróżnienie jest celowe — w modelu dwóch chmur prędkość środka każdej chmury może się zmienić, aby zachować całkowity bilans energii i pędu.

Dla obu rozkładów raportowane są: p50, p90, p95, p99, maksimum oraz RMS ważony masą. Dodatkowo raport zawiera:

- `sbm_standardized_log10_residual` — statystyki reszt względem zależności SBM `log10(Δv [m/s]) = 0.9 log10(A/m) + 2.9`, z odchyleniem standardowym 0.4;
- `kick_direction_resultant` — długość średniego wektora jednostkowych kierunków kopnięć; wartość bliska zeru oznacza brak silnego wspólnego kierunku, ale sama nie dowodzi pełnej izotropii;
- `kick_energy_fraction_of_cm` — udział energii kinetycznej kopnięć w dostępnym budżecie CM;
- `sbm_energy_scale` — skala zastosowana przez bazowy SBM przed dodatkowym centrowaniem dwóch chmur;
- liczby fragmentów na etapach: wylosowane, przypisane do rodziców, pozostawione na orbicie, re-entry i ucieczki.

Statystyki są liczone dla wszystkich fragmentów przypisanych do chmur przed filtrowaniem orbitalnym. Fragmenty, które nie mieszczą się w budżecie masy rodziców, są osobno raportowane jako `assignment_untracked_count`.

## Testy

```powershell
uv run pytest -q tests/test_fragmentation.py tests/test_cloud_energy.py
uv run pytest -q
```

Testy sprawdzają spójność liczników, kolejność kwantyli, skończoność diagnostyki, ograniczenie energii kopnięć oraz rozróżnienie układu odniesienia dla zderzeń katastroficznych i niekatastroficznych. Istniejące testy `test_delta_v_distribution_follows_am_relation` i `test_delta_v_directions_isotropic` sprawdzają rozkład bazowego próbnika SBM.

## Jak odczytać wynik symulacji

Po uruchomieniu, np.:

```powershell
uv run python -m kessler_sim.cascade --scenario catalogue_full --years 1 --seed 1 --solar-cycle nominal --output data/local/full_catalogue/f93-s1.json
```

można wyświetlić diagnostykę zdarzeń:

```powershell
$r = Get-Content "data/local/full_catalogue/f93-s1.json" -Raw | ConvertFrom-Json
$r.events | Select-Object event_id, altitude_km, v_rel_kms, n_fragments,
    @{Name="dv_p50_mps"; Expression={$_.delta_v_diagnostics.kick_speed_mps.p50_mps}},
    @{Name="dv_p95_mps"; Expression={$_.delta_v_diagnostics.kick_speed_mps.p95_mps}},
    @{Name="dv_p99_mps"; Expression={$_.delta_v_diagnostics.kick_speed_mps.p99_mps}},
    @{Name="dv_max_mps"; Expression={$_.delta_v_diagnostics.kick_speed_mps.max_mps}},
    @{Name="kick_energy_fraction"; Expression={$_.delta_v_diagnostics.kick_energy_fraction_of_cm}}
```

## Ograniczenia interpretacji

F9.3 dodaje obserwowalność i testy spójności implementacji — **nie kalibruje jeszcze modelu na niezależnych pomiarach rzeczywistych chmur odłamków**. Reszty SBM są liczone po centrowaniu i ograniczeniu energii, więc nie muszą mieć dokładnie średniej 0 i odchylenia 1. Nie należy też traktować maksimum z jednego zderzenia jako uniwersalnego limitu fizycznego. Do walidacji empirycznej potrzebne będą dane o rozkładzie Δv z konkretnych zdarzeń oraz analiza wielu seedów.
