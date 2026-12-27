# F9.1 — ograniczenie energii fragmentów w SBM

Empiryczne losowanie Δv nie uwzględnia energii konkretnego zderzenia.
Dla słabego zderzenia (cel 15 kg, pocisk 4 g, 7 km/s, seed 18)
wcześniejsza implementacja dawała E_dv/E_CM około 1,593.

W układzie środka masy energia wejściowa wynosi
`E_CM = 0.5 * m_a*m_b/(m_a+m_b) * (1000*v_rel_kms)**2` [J].
Po wyzerowaniu masowo ważonej sumy kopnięć obliczamy
`E_dv = 0.5 * sum(m_i * |1000*dv_i_kms|**2)`.
Jeżeli E_dv przekracza E_CM, wszystkie kopnięcia mnożymy przez
`sqrt((1-1e-12)*E_CM/E_dv)`. W przeciwnym razie pozostają bez zmian.
Margines 1e-12 jest wyłącznie numeryczny. Nie zmieniamy generatora
rozmiarów, mas, A/M ani progu katastroficzności. Współczynnik
`dv_energy_scale` w BreakupResult pozwala wykryć korektę.

To projektowe ograniczenie fizyczne, nie nowy wzór NASA SBM ani kalibracja
udziału energii w fragmentacji. Przyjęto maksymalny budżet 100% energii
względnej (bez dodatkowej energii chemicznej); w realnym zderzeniu część
energii przechodzi w ciepło, deformacje i nieśledzone odłamki.

## Zakres

Obowiązuje dla surowego wyniku `simulate_collision`, gdzie pozostała masa
porusza się z prędkością CM. W zderzeniach niekatastroficznych ten wynik
jest bezpośrednio wykorzystywany przez silnik. Katastroficzny model dwóch
chmur w `kessler_sim.breakup.apply_breakup` następnie przenosi kopnięcia na
prędkości rodziców — wymaga oddzielnego bilansu całkowitego (w tym masy
nieśledzonej), którego F9.1 nie naprawia. Nie usuwamy testu xfail dotyczącego
ogona Δv > 20 km/s: sama prędkość pojedynczego małego odłamka nie dowodzi
przekroczenia budżetu energii, a rozkład wymaga niezależnej walidacji.

## Testowanie

`uv run pytest tests/test_fragmentation.py -q` oraz `uv run pytest -q`.
Dotychczasowy xfail dla słabego zderzenia jest teraz testem regresyjnym.
Testy przeliczają energię bezpośrednio z prędkości i kontrolują pęd.

Źródła modelu empirycznego:
- Johnson i in., NASA's new breakup model of EVOLVE 4.0 (2001),
  https://doi.org/10.1016/S0273-1177(01)00423-9
- ESA, opis modelowania fragmentacji,
  https://fragmentation.esoc.esa.int/home/modelling
