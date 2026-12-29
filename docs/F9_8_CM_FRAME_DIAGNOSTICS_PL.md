# F9.8.1 — egzekwowanie limitu Δv w globalnym układzie CM

> Opis historyczny. Od F10.2 końcowe ograniczenie najpierw skaluje lokalne
> impulsy, a nie środki chmur. Aktualny algorytm: `F10_2_LOCAL_KICK_CAP_PL.md`.

## Problem wykryty w F9.8

Po rekonstrukcji dwóch chmur końcowe prędkości fragmentów mogły przekraczać
limit `1.3 * v_rel` w układzie środka masy obu pierwotnych obiektów, mimo że
prędkości względem przypisanych rodziców mieściły się w limicie. Test 100 seedów
dla zderzenia 900 kg + 560 kg przy 8 km/s wykazał 10 naruszeń; maksimum wyniosło
13.17 km/s przy limicie 10.4 km/s. Pęd i budżet energii pozostawały zachowane.

NASA SBM 1998 Revision definiuje kierunki Δv w układzie CM i wskazuje dla
hiperszybkich kolizji empiryczną granicę około 1.3 prędkości zderzenia. Limit
musi więc być sprawdzany po rekonstrukcji chmur w tym samym globalnym układzie.

## Zmiana algorytmu

Po wyznaczeniu prędkości obu chmur kod sprawdza maksimum z: (1) wszystkich
śledzonych fragmentów oraz (2) obu nieśledzonych rezerwuarów masy. Jeżeli
którykolwiek przekracza limit, wszystkie prędkości są kontraktowane jednym
współczynnikiem względem globalnej prędkości CM:

`v_final = v_cm + s * (v_before - v_cm)`

`0 < s <= 1` jest dobierane tak, aby największa prędkość CM nie przekraczała
`1.3 * v_rel`. Ta sama wartość `s` jest stosowana do fragmentów i rezerwuarów.

Ponieważ przed kontrakcją całkowity pęd względny w układzie CM wynosi zero,
wspólne skalowanie zachowuje pęd. Energia kinetyczna CM maleje proporcjonalnie
do `s²`, więc nie może wzrosnąć ponad poprzedni budżet. Masy i przypisanie
fragmentów do rodziców pozostają bez zmian.

## Semantyka diagnostyki

- `hypervelocity_cap_reference` — zawsze globalny CM obu pierwotnych obiektów.
- `final_max_delta_v_kms` — końcowe maksimum `|v_fragment - v_cm|` dla śledzonych fragmentów.
- `final_max_cm_frame_state_speed_kms` — maksimum obejmujące śledzone fragmenty i rezerwuary.
- `final_max_parent_relative_delta_v_kms` — osobna diagnostyka względem rodzica;
  nie jest to referencja limitu NASA.
- `cloud_cm_frame_cap_scale` — wspólny współczynnik kontrakcji po rekonstrukcji.
- `cm_frame_hypervelocity_cap_*` — kontrola limitu obejmująca fragmenty i
  nieśledzone rezerwuary.
- `cm_frame_fragment_speed_mps` oraz energia/pęd fragmentów nadal opisują tylko
  śledzone fragmenty; rezerwuar jest raportowany oddzielnie.
- `sbm_sampled_cm_kick_direction_tensor`, `post_cloud_local_kick_direction_tensor`
  i `cm_frame_fragment_direction_tensor` — porównanie anizotropii przed
  rekonstrukcją, dla lokalnych kopnięć chmur i dla końcowych prędkości CM.
- `cm_frame_fragment_direction_tensor.eigenvalues` — wartości własne drugiego
  momentu kierunków; dla izotropii powinny być bliskie `[1/3, 1/3, 1/3]`.
- `cm_frame_fragment_direction_tensor.anisotropy_frobenius` — odchylenie tensora
  od `I/3`; zero oznacza idealną izotropię.

## Testy

Dodano test regresyjny dla seed=8, który przed poprawką przekraczał limit CM,
oraz test kontrakcji rezerwuaru. Testy sprawdzają równocześnie limit, zachowanie
pędu i nieprzekraczanie dostępnej energii.

F9.8.1 naprawia spójność limitu Δv z układem odniesienia NASA SBM. Nie dowodzi
jeszcze pełnej poprawności rozkładów fragmentacji, A/M, masy dużych fragmentów
ani długoterminowej ewolucji orbitalnej.

## Dodatkowy wynik walidacji kierunków

W kontrolnym eksperymencie 100 seedów dla zderzenia 900 kg + 560 kg przy 8 km/s
średnie wartości własne tensora kierunków końcowych wyniosły około
`[0.0035, 0.0046, 0.9920]`, a norma anizotropii około `0.807`. To silnie
bipolarne skupienie wzdłuż osi zderzenia, a nie izotropowy rozkład NASA SBM.
Globalny limit prędkości naprawia naruszenia maksimum, ale nie usuwa tej
anizotropii. Jest to osobny problem modelu dwóch chmur i musi zostać rozwiązany
w F9.9 przed uznaniem implementacji za zgodną z NASA SBM.
