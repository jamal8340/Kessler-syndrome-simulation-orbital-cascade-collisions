# F9.4 — ograniczenie hiperszybkiego Δv

## Cel

F9.4 dodaje do istniejącego modelu NASA Standard Breakup Model (SBM) ograniczenie
maksymalnej prędkości wyrzutu fragmentu w zderzeniu hiperszybkim. Poprzedni kod
losował Δv z rozkładu log-normalnego zależnego od A/M, ale nie stosował empirycznego
ograniczenia górnego.

## Podstawa modelu

W raporcie *NASA Standard Breakup Model, 1998 Revision* (LMSMSS-32532), sekcja 5.3,
rozkład Δv dla kolizji opisano parametrami zależnymi od A/M, a dla kolizji
hiperszybkich — z prędkością uderzenia większą od prędkości dźwięku w materiale —
wskazano empiryczne ograniczenie maksymalnego Δv na około `1.3 × v_impact`.

W kodzie zachowujemy dotychczasowy rozkład SBM:

`log10(Δv [m/s]) ~ Normal(0.9 × log10(A/M) + 2.9, 0.4)`

i dodajemy ograniczenie:

`|Δv| <= 1.3 × v_rel`

Ograniczenie aktywuje się, gdy `v_rel` przekracza skonfigurowany próg
`hypervelocity_threshold_kms`.

**Wartość domyślna 4.0 km/s jest progiem operacyjnym, a nie uniwersalną stałą
materiałową.** Prędkość dźwięku zależy od materiału i konstrukcji. Dlatego próg można
zmienić albo wyłączyć.

Źródło:
- Bade, A., Reynolds, R. C., Eichler, P., Krisko, P., Matney, M. (1998),
  *NASA Standard Breakup Model, 1998 Revision*, LMSMSS-32532, NASA Johnson Space Center,
  sekcja 5.3, w szczególności akapit o maksymalnym Δv w kolizjach hiperszybkich.

## Implementacja

1. W `collision_physics.fragmentation.simulate_collision` fragmenty są najpierw
   centrowane masowo, następnie ich Δv jest ograniczane do `1.3 × v_rel`.
2. Po ograniczeniu ponownie zachowywany jest zerowy całkowity pęd impulsów fragmentów.
   Jeżeli ponowne centrowanie podniesie maksimum ponad limit, stosowana jest wspólna
   kontrakcja wektorów.
3. Dotychczasowy budżet energii CM nadal działa po ograniczeniu Δv.
4. W katastroficznym modelu dwóch chmur limit jest ponownie sprawdzany po rekonstrukcji
   w globalnym układzie CM obu pierwotnych obiektów. Od F10.2, jeżeli środki chmur
   mieszczą się w limicie, skalowane są wyłącznie lokalne impulsy fragmentów,
   bez zmiany prędkości środków chmur i rezerwuarów. Tylko gdy sam środek chmury
   przekracza limit, stosowana jest awaryjna kontrakcja całego układu wokół CM.
   Obie operacje zachowują pęd i nie zwiększają energii kinetycznej CM.
5. Prędkość względem przypisanego rodzica jest raportowana osobno, ale nie jest
   referencją limitu NASA SBM.

## Konfiguracja

Domyślnie:

```json
{
  "hypervelocity_threshold_kms": 4.0
}
```

Wyłączenie ograniczenia dla całego scenariusza:

```json
{
  "hypervelocity_threshold_kms": null
}
```

Próg można też nadpisać dla pojedynczego zdarzenia:

```json
{
  "t_s": 600,
  "id_a": 24946,
  "id_b": 22675,
  "params": {
    "hypervelocity_threshold_kms": 5.0
  }
}
```

Wartość `null` w parametrach pojedynczego zdarzenia oznacza użycie konfiguracji
scenariusza; wyłączenie wykonuje się przez ustawienie `null` na poziomie scenariusza.

## Diagnostyka zdarzenia

`delta_v_diagnostics` zawiera:

- `hypervelocity_threshold_kms` — próg aktywacji,
- `hypervelocity_cap_kms` — limit `1.3 × v_rel` lub `null`,
- `hypervelocity_cap_factor` — współczynnik 1.3,
- `hypervelocity_cap_applied` — informacja, czy ograniczenie zmieniło wynik,
- `sampled_max_delta_v_before_cap_kms` — maksimum po centrowaniu, przed ograniczeniem SBM,
- `sampled_max_delta_v_after_sbm_cap_kms` — maksimum po pierwszym ograniczeniu i budżecie energii,
- `cloud_cm_frame_cap_scale` — współczynnik skalowania lokalnych impulsów (lub awaryjnej kontrakcji całego układu),
- `cloud_cm_frame_cap_policy` — `local_kicks_first` dla rekonstrukcji katastroficznej,
- `final_max_delta_v_kms` — końcowe maksimum śledzonych fragmentów w globalnym CM,
- `final_max_cm_frame_state_speed_kms` — maksimum śledzonych fragmentów i rezerwuarów,
- `final_max_parent_relative_delta_v_kms` — dodatkowe maksimum względem rodzica dla zdarzeń katastroficznych; nie jest referencją limitu.

## Testy i ograniczenia

Testy obejmują wymuszone ekstremalne próbki Δv, zachowanie pędu, limit końcowego Δv
w globalnym układzie CM po rekonstrukcji dwóch chmur, budżet energii CM oraz konfigurację progu scenariusza. Regresja
z ziarnem 8 sprawdza teraz bezpośrednio limit `1.3 × v_rel`, zerowy pęd impulsów,
budżet energii oraz powtarzalność wyniku. Dawny test `xfail(strict=True)` dla ogona
rozkładu został zastąpiony zwykłym testem regresyjnym, ponieważ ograniczenie jest już
implementowane.

To nadal jest model statystyczny SBM, a nie hydrokod z równaniami stanu materiałów.
F9.4 nie modeluje lokalnej hydrodynamiki zderzenia, temperatury, kruszenia zależnego od
materiału ani kierunkowości wynikającej z kąta uderzenia. Domyślne 4.0 km/s należy
traktować jako jawne założenie scenariusza, a nie pomiar prędkości dźwięku konkretnego
satelity.
