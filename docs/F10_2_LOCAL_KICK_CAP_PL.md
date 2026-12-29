# F10.2 — ograniczenie impulsów lokalnych bez sztucznego hamowania chmur

## Problem i zakres

F10.1 wykazał, że końcowa wspólna kontrakcja względem globalnego CM,
wywołana nawet przez jeden szybki odłamek, zmienia także prędkości środków
obu chmur. W przybliżonym scenariuszu Fengyun powodowało to masowe odrzucanie
fragmentów z powodu niskiego perygeum. Jest to efekt wybranej metody
ograniczenia, a nie konieczny skutek przestrzegania limitu.

F10.2 zmienia tylko końcowy etap `_cloud_velocities`. Rozkłady SBM, A/M,
masy, przypisania do rodziców, konfiguracja limitu, filtr orbitalny,
model pozostałości i fragmentacja niekatastroficzna pozostają bez zmian.

## Algorytm

Niech `b_i = c_i - v_cm`, gdzie `c_i` jest wyznaczonym energetycznie
środkiem chmury, a `k_j` lokalnym impulsem fragmentu przypisanego do `i`.
Po centrowaniu masowym `sum_j m_j k_j = 0` w każdej chmurze. Jeżeli oba
środki spełniają limit `C`, szukamy największego `s` z przedziału `[0, 1]`,
dla którego `|b_i + s k_j| <= C` dla wszystkich fragmentów.
Zbiór dopuszczalny jest przedziałem zawierającym zero (wypukłość normy).
Bisekcja (45 iteracji) zwraca dopuszczalny dolny koniec przedziału.
Jeżeli nie ma przekroczenia, stan nie zmienia się. Gdy sam środek
przekracza limit, pozostaje poprzednia awaryjna kontrakcja całego układu.
Przy nominalnym `C = 1.3 v_rel` środki są dopuszczalne, ponieważ ich
prędkości CM nie przekraczają `v_rel`.

Pęd obu chmur i rezerwuarów jest zachowany. Składnik mieszany energii
`sum_j m_j b_i · k_j` znika po centrowaniu, więc energia całkowita CM
wynosi `E_bulk + s^2 E_kick` i nie rośnie. Pozostałości konstrukcyjne
nadal dziedziczą prędkość rezerwuaru. Limit pozostaje zdefiniowany względem
pre-impact CM, nie względem rodzica; ten drugi pomiar jest diagnostyczny.

`cloud_cm_frame_cap_scale` zmienia interpretację: zwykle jest to skala
lokalnych impulsów, a nie całego stanu. Nowe pole
`cloud_cm_frame_cap_policy = local_kicks_first` rozróżnia politykę F10.2
od starszych raportów. Wyniki poprzednich uruchomień nie są nadpisywane.

## Weryfikacja

`uv run pytest -q tests/test_local_kick_cap.py`

`uv run python tools/validate_historical_modes.py --seeds 100 --output results/f10_2_historical_modes.json`

Porównanie F10.1 / F10.2 na 100 seedach dla każdej kombinacji (odłamki
na orbicie bezpośrednio po zdarzeniu, w tym włączone pozostałości):

| Scenariusz | Model | F10.1 | F10.2 |
|---|---|---:|---:|
| Iridium/Cosmos | legacy | 1046.62 | 1093.16 |
| Iridium/Cosmos | legacy + pozostałości | 1046.69 | 1093.23 |
| Iridium/Cosmos | parental | 1068.42 | 1091.06 |
| Iridium/Cosmos | parental + pozostałości | 1068.81 | 1091.47 |
| Fengyun | legacy | 518.81 | 562.02 |
| Fengyun | legacy + pozostałości | 518.83 | 562.04 |
| Fengyun | parental | 50.49 | 690.67 |
| Fengyun | parental + pozostałości | 50.50 | 690.80 |

800 realizacji po poprawce: zero naruszeń sprawdzanych niezmienników.
W odtworzonym środowisku Python 3.13 / NumPy 2.3.5 z Pythonową implementacją
SGP4 przeszły także 173 wybrane testy (w tym 8 nowych). Pełny zestaw należy
uruchomić w docelowym środowisku. To nie jest walidacja obserwacyjna:
TLE opisują późniejszych ocalałych, geometria/materiały interceptora są
przybliżone, a nominalny SBM nie musi odtwarzać liczby odłamków Fengyun.
Skalowanie nadal dotyczy wszystkich lokalnych impulsów, energia po
rekonstrukcji może być bliska całemu budżetowi; rzeczywiste straty na
deformację i ogrzewanie nie są kalibrowane. Nie zmieniano domyślnego A/M.
