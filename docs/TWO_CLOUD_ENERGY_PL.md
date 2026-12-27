# F9.2 — bilans energii modelu dwóch chmur

F9.1 ogranicza energię względnych prędkości w module SBM. W silniku po tym
kroku odłamki katastroficzne były przypisywane do rodziców i otrzymywały ich
prędkości plus wycentrowane losowe Δv. Zachowanie pędu osobno dla obu rodziców
pozostawiało całą energię ich ruchu względnego, a rozrzut dodawał energię ponad
budżet zderzenia.

## Zmiana modelu

Dla mas mA, mB, prędkości vA, vB oraz środka masy V:

- E_CM = 0.5 * mA*mB/(mA+mB) * |vA-vB|² (w SI).
- Próbki mas i rozmiarów nadal pochodzą z SBM. Przypisanie do rodzica nie może
  przekroczyć jego budżetu masy. Fragment, którego nie można przypisać do żadnego
  rodzica, przechodzi do łącznej masy nieśledzonej (nie oznacza to re-entry).
- Losowe Δv centrujemy masowo w obrębie każdej chmury. E_kick = 0.5 Σ m_i |Δv_i|².
- Przy za dużym E_kick skaluje się cały rozrzut. Następnie skala ruchu chmur
  s = sqrt(max(0, E_CM - E_kick) / E_CM), z niewielkim marginesem numerycznym.
- Prędkość chmury rodzica p to V + s*(v_p - V). Jej fragmenty mają dodatkowo
  wycentrowane Δv. Nieśledzona masa rodzica porusza się z prędkością jego chmury.

Dzięki zerowej sumie ważonych masą Δv wyraz mieszany energii znika, a pęd całego
układu jest zachowany. Pędy poszczególnych rodziców nie muszą być zachowane —
zderzenie przekazuje pęd. Jest to przybliżona fizyczna korekta rozszerzenia SBM,
nie dodatkowy empiryczny wzór NASA. Wykorzystuje górną granicę dostępnej energii;
nie modeluje wydatku na ciepło, deformacje, rozpad ani rozrzutu najmniejszych
nieśledzonych fragmentów. Nie stanowi kalibracji historycznej rozkładów.

## Diagnostyka

`BreakupEvent.summary()` dodaje `cm_energy_before_j`, `cm_energy_after_j`,
`cloud_bulk_scale`, `assignment_untracked_count`, `cm_momentum_error_kg_kms`.
Bilans liczony jest przed filtrowaniem orbit, więc obejmuje także odłamki
uciekające i natychmiast usuwane przez próg perygeum. `energy_j` nadal oznacza
energię pocisku w definicji EMR, a `fragment_dv_kms` rzeczywistą zmianę prędkości
względem pierwotnego rodzica (lub CM dla zderzeń niekatastroficznych).

Testy: `uv run pytest tests/test_cloud_energy.py tests/test_sim_engine.py -q`.
Nie wprowadzamy arbitralnego ograniczenia maksymalnego Δv pojedynczego odłamka;
pozostały xfail dotyczący ogona rozkładu należy analizować niezależnie (F9.3).
