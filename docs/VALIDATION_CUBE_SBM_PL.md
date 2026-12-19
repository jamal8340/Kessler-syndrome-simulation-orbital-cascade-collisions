# Walidacja: NASA Cube Method, model rozpadu (NASA SBM) oraz kolizja Iridium 33 × Cosmos 2251

Dokument podsumowuje drugą część walidacji silnika symulacji (`kessler_sim`):
1. Weryfikację analityczną i analizę wrażliwości **NASA Cube Method** (`src/kessler_sim/cascade.py`).
2. Weryfikację **NASA Standard Breakup Model (SBM)** (`src/collision_physics/fragmentation.py`, `src/kessler_sim/breakup.py`).
3. Dodatkowe testy automatyczne (`tests/test_validation_cube_sbm.py`), w tym syntetyczny test end-to-end zderzenia dwóch obiektów.
4. Porównanie wyników symulacji z literaturą NASA (2009) oraz danymi TLE (2026) dla rzeczywistej kolizji **Iridium 33 × Cosmos 2251**.

Skrypt odtwarzający wszystkie poniższe wyniki i wykresy:
```bash
uv run python -m kessler_sim.validation_cube_sbm
uv run pytest tests/test_validation_cube_sbm.py -v
```

---

## 1. Weryfikacja NASA Cube Method

### 1.1. Zgodność ze wzorem analitycznym i niezmienniki (testy `pytest`)
W [tests/test_validation_cube_sbm.py](../tests/test_validation_cube_sbm.py) zweryfikowano wprost implementację wzoru:

$$\lambda = \sigma \cdot \frac{v_{\text{rel}} \cdot \Delta t}{L^3}, \qquad \sigma = \pi (r_1 + r_2)^2$$

| Kryterium weryfikacji | Wynik | Szczegóły |
|---|---|---|
| Jednostki (`r` w metrach → km, `v` w km/s, `L` w km, `dt` w s) | **PASS** | Zgodność z obliczeniem ręcznym co do `1e-12` (`test_cube_analytical_formula_and_units`). |
| Skalowanie przekroju czynnego ($2\times\sigma \implies 2\times\lambda$, $2\times r \implies 4\times\lambda$) | **PASS** | Potwierdza użycie promieni $(r_1+r_2)^2$, a nie średnic (`test_cube_scaling_proportionality`). |
| Skalowanie prędkości, kroku i objętości ($2\times v$, $2\times \Delta t$, $1/L^3$) | **PASS** | Dokładna proporcjonalność liniowa względem $v_{\text{rel}}, \Delta t$ oraz $1/8$ przy $2\times L$. |
| Brak podwójnego liczenia par | **PASS** | Dla $N \in \{2, 3, 5, 10\}$ obiektów w kostce liczba par to dokładnie $\binom{N}{2} = N(N-1)/2$. |
| Unikanie kolizji (`active_pair_avoidance`) | **PASS** | Skaluje wyłącznie pary `active–active` (`0.0`, `0.9`, `1.0`), pozostawiając pary `active–debris` i `debris–debris` nietknięte. |
| Model liniowy vs Poissona | **PASS** | Zgodność < 0,2% dla małych $\lambda$, poprawne obcięcie $P_{\text{lin}} \le 1$ oraz $P_{\text{pois}} = 1 - e^{-\lambda} < 1$. |

### 1.2. Analiza wrażliwości (pełny katalog ~18 558 obiektów, horyzont 30 dni, 5 seedów)

Wyniki zapisane w `results/validation_cube_sensitivity.json` i na wykresie `results/figures/validation_cube_sensitivity.png`:

| Wariant konfiguracji | Roczna intensywność $\lambda$ [kolizji / rok] | Zaobserwowane kolizje (suma z 5 seedów) | Pary nasycone ($\lambda \ge 1$) | Śr. czas [s] |
|---|---:|---:|---:|---:|
| `cube=5km, 1d, random, lin` | `25,88 ± 3,31` | 13 | 0 | 1,24 |
| `cube=10km, 1d, random, lin` *(bazowy)* | `18,80 ± 2,98` | 7 | 0 | 0,88 |
| `cube=20km, 1d, random, lin` | `11,74 ± 0,74` | 5 | 0 | 0,83 |
| `cube=10km, 6h, random, lin` | `15,70 ± 1,44` | 1 | 0 | 2,26 |
| `cube=10km, 5d, random, lin` | `22,28 ± 3,38` | 13 | 0 | 0,47 |
| `cube=10km, 1d, random, pois` | `18,80 ± 2,98` | 7 | 0 | 1,13 |
| `cube=10km, 1d, fixed, lin` | `16,92 ± 2,26` | 4 | 0 | 0,77 |
| `cube=10km, 1d, avoid=0.9` | `1,92 ± 0,27` | 1 | 0 | 0,90 |

**Kluczowe wnioski z analizy wrażliwości:**
1. **Brak nasycenia (`saturated_pairs = 0`)**: we wszystkich wariantach $\lambda \ll 1$, dlatego model `linear` i `poisson` dają identyczne wyniki (`18,80 ± 2,98 /rok`).
2. **Wpływ rozmiaru kostki $L$**: zmniejszenie kostki (`20 → 10 → 5 km`) zwiększa szacowaną intensywność (`11,74 → 18,80 → 25,88 /rok`), ponieważ mniejsza kostka lepiej rozdzielają wąskie, gęste powłoki megakonstelacji (np. Starlink ~550 km), podczas gdy kostka 20 km uśrednia gęstość na większej objętości.
3. **Wpływ kroku czasowego i siatki**: krok `6h` daje mniejszy rozrzut (`±1,44`) niż `5d` (`±3,38`); stała siatka (`fixed`) zaniża wynik względem losowo przesuwanej (`16,92` vs `18,80 /rok`) przez efekt granic komórek.
4. **Dominacja par aktywnych bez unikania kolizji**: włączenie `active_pair_avoidance = 0.9` obniża intensywność **blisko 10-krotnie** (`18,80 → 1,92 /rok`). Oznacza to, że ok. 90% statystycznego ryzyka w bazowym katalogu z 2026 r. generują aktywne satelity (głównie megakonstelacje), co należy zawsze jawnie raportować w eksperymentach kaskadowych.

---

## 2. Weryfikacja modelu rozpadu (NASA Standard Breakup Model)

### 2.1. Testy fizyczne i determinizm
W [tests/test_validation_cube_sbm.py](../tests/test_validation_cube_sbm.py) oraz [tests/test_fragmentation.py](../tests/test_fragmentation.py) zweryfikowano:
- **Próg katastroficzności (`40 J/g`)**: dokładnie na granicy (`39,99` vs `40,00` vs `40,01 J/g`) model poprawnie przełącza reżim z niekatastrofalnego na katastrofalny (`test_sbm_catastrophic_threshold_boundary`).
- **Bilans masy i pędu**: w 20 testowanych seedach suma mas fragmentów nigdy nie przekracza budżetu masy, a $\sum m_{\text{frag}} + m_{\text{remnant}} = m_a + m_b$ z dokładnością maszynową; pęd jest zachowany zarówno globalnie, jak i osobno dla chmury każdego rodzica.
- **Brak wartości niefizycznych (`NaN`/`Inf`/ujemne masy)**: wszystkie masy, rozmiary ($\ge L_{\min}$), $A/M$ oraz prędkości są skończone i dodatnie.
- **Syntetyczny test end-to-end** (`test_synthetic_end_to_end_collision_and_determinism`): kontrolowane zderzenie dwóch obiektów 500 kg w pełnym `Simulation` + `CascadeSampler` potwierdziło pełny determinizm dla tego samego seeda, bilans masy (śledzone + nieśledzone + spalone/uciekające = 1000 kg), poprawność orbit powstałych fragmentów (związane, perygeum > 150 km) oraz odtwarzalność cofania czasu przed zderzenie.

### 2.2. Wykryte ograniczenie w ogonie rozkładu $\Delta v$
Podczas testu wieloseedowego (`seed = 0..19`) wykryto konkretny przypadek brzegowy:
- Dla `seed = 8` pojedynczy fragment z `fragmentation.py` otrzymał odrzut **$\Delta v > 20\text{ km/s}$** (udokumentowane w teście `xfail`: `test_sbm_dv_tail_outlier_documented`).
- **Przyczyna:** rozkład $\log_{10}(\Delta v[\text{m/s}]) \sim \mathcal{N}(0{,}9\chi + 2{,}9,\ 0{,}4)$ w `fragmentation.py` nie ma górnego obcięcia.
- **Zabezpieczenie w silniku:** `breakup.py` poprawnie odrzuca takie ekstremalne fragmenty jako trajektorie ucieczkowe (`escaped_count`), więc nie psują one symulacji orbitalnej, natomiast sam nieobcięty ogon rozkładu tłumaczy zbyt szerokie apogea w porównaniu z danymi rzeczywistymi (ok. 3,6% fragmentów dostaje $\Delta v > 1\text{ km/s}$).

---

## 3. Porównanie z rzeczywistą kolizją Iridium 33 × Cosmos 2251 (2009)

Wieloseedowy audyt (`20 seedów: 2009–2028`, wyniki w `results/validation_sbm_iridium_audit.json` i `results/figures/validation_sbm_iridium_audit.png`) zestawiono zarówno z raportami NASA z momentu kolizji (2009), jak i z aktualnymi danymi TLE z CelesTrak (2026, ~17 lat oporu atmosferycznego):

| Parametr | Symulacja (20 seedów, $t=0$) | Literatura NASA (2009, tuż po kolizji) | Dane TLE CelesTrak (2026, +17 lat) |
|---|---:|---:|---:|
| Wysokość zderzenia | `789 km` | `~789 km` | — |
| Prędkość względna $v_{\text{rel}}$ | `11,7 km/s` | `~11,7 km/s` | — |
| Masy (Iridium / Cosmos) | `560 / 900 kg` | `~560 / ~950 kg` | — |
| Wskaźnik EMR | `~42 600 J/g` (katastrofalne) | `> 40 000 J/g` (katastrofalne) | — |
| Liczba fragmentów $\ge 10\text{ cm}$ (wzór SBM) | `1211` (zachowane: `1209,3 ± 1,3`) | — | — |
| Fragmenty na orbicie (razem) | **`1092,0 ± 10,0`** | **`~1800–2296`** | **`690`** |
| — w tym Iridium 33 | `543,8` | `~628` | `109` |
| — w tym Cosmos 2251 | `548,2` | `~1668` | `581` |
| Natychmiastowe re-entry / ucieczka | `117,0` / `0,30` | — | — |
| Średnie nachylenie (Iridium / Cosmos) | `86,38°` / `74,04°` | `86,4°` / `74,0°` | `86,33°` / `74,01°` |
| Mediana / p95 / p99 $\Delta v$ | `110,5` / `819,6` / `1812,8 m/s` | — | — |

### Interpretacja różnic
1. **Zgodność płaszczyzn orbit (potwierdzona)**: średnie nachylenia obu chmur zgadzają się z rzeczywistymi odłamkami z TLE z dokładnością do `0,05°`, co potwierdza poprawność dwuchmurowego podziału pędu w `breakup.py`.
2. **Liczba fragmentów względem literatury z 2009 r.**: symulacja generuje ok. `1092` fragmenty na orbicie wobec `~1800–2296` skatalogowanych w 2009 r. (~2× mniej). Wynika to z dwóch czynników:
   - bazowy wzór NASA SBM ($N = 0{,}1 M^{0{,}75} L_c^{-1{,}71}$) dla $M = 1460\text{ kg}$ daje teoretycznie `1211` obiektów (w literaturze NASA sama kolizja Iridium–Cosmos była znana jako wyjątkowo „produktywna” dla Cosmos 2251),
   - zachłanny podział budżetu masy w `breakup.py` dzieli fragmenty niemal po równo (`544` vs `548`), podczas gdy w rzeczywistości Cosmos 2251 wytworzył ~2,6× więcej katalogowych odłamków niż Iridium 33.
3. **Rozrzut wysokości (perygeum/apogeum)**: w porównaniu z TLE z 2026 r. (patrz również [VALIDATION.md](VALIDATION.md) i wykresy `results/figures/validation_iridium_cosmos_*.png`) symulowana chmura ma niższe perygea (brak 17 lat oporu atmosferycznego) oraz wyższy odsetek apogeów > 1500 km (`10%` vs `0–1%` realnych) wynikający z nieobciętego ogona rozkładu $\Delta v$.
