# F9.9.5.4 — Śledzone pozostałości konstrukcyjne

## Problem i zakres

Po katastroficznym rozpadzie silnik przechowuje masę niezmodelowanych
fragmentów jako dwa rezerwuary masy poruszające się ze środkami chmur.
Rezerwuar nie jest obiektem w `ObjectTable` i nie uczestniczy w kolejnych
kolizjach. W szczególności modele R/B mogą pozostawić w nim znaczną masę.

Nowy **opcjonalny** tryb `track_residual_remnants: true` reprezentuje
nadwyżkę rezerwuaru ponad oszacowaną masę małych fragmentów jako maksymalnie
jedną pozostałość konstrukcyjną na rodzica. To produkcyjna integracja
przybliżenia, nie kompletna implementacja NASA EVOLVE 4.0 ani zwalidowany
rozkład liczby/rozmiarów dużych odłamków. Nie zmieniamy generatora SBM ani
jego reguły odrzucania najcięższych kandydatów.

## Algorytm

1. Po dotychczasowym losowaniu i przypisaniu fragmentów oszacuj oczekiwaną
   masę z przedziału 1 mm–efektywny próg śledzenia (ograniczenie do rozmiaru
   rodzica i 1 m), wykorzystując rozkład rozmiarów, analityczne E[1/(A/M)]
   i proporcjonalny do masy udział rodzica. Dla RB używamy rozkładu RB,
   dla SC/unknown rozkładu SC. To oczekiwanie bez warunkowania na masę,
   także jeśli śledzone fragmenty używają trybu legacy.
2. Rezerwa małych fragmentów to min(oczekiwanie, pozostała masa rodzica).
   Nadwyżka jest kandydatem na śledzoną pozostałość. Niedobór względem
   oczekiwania pozostaje jawny; nie odejmujemy kolejnej masy od odłamków.
3. Dla udziału masy f = m_proxy / m_parent stosujemy geometryczne
   podobieństwo: r_proxy = r_parent * f^(1/3), A_proxy = A_parent * f^(2/3),
   (A/M)_proxy = (A/M)_parent * f^(-1/3). Jeśli brak A/M rodzica, przyjmujemy
   A_parent = pi*r_parent^2. To założenie stałej efektywnej gęstości i
   kształtu, nie zmiana losowanych A/M odłamków SBM. Lc_proxy = 2*r_proxy.
4. Pozostałość dostaje prędkość rezerwuaru tego samego rodzica, ID,
   masę, promień, A/M, pochodzenie i kategorię `fragment`. Nie ma napędu.
   Jej typ A/M pozostaje `unknown`, ponieważ po rozpadzie nie znamy
   rzeczywistej konstrukcji. Nie dodajemy losowego impulsu.
5. Przeniesienie masy przy tej samej prędkości zachowuje pęd i energię CM
   oraz limit Delta-v. Normalny filtr orbit decyduje, czy obiekt pozostaje
   na orbicie. Jeśli pozostaje, CUBE może wykryć jego późniejsze zderzenia.
6. Szanujemy `max_fragments`: przy katastrofie i limicie >2 rezerwujemy dwa
   miejsca przed doborem progu, przy mniejszym limicie używamy wolnych
   miejsc. Zbyt małe pozostałości oraz nadwyżka bez miejsca pozostają w
   rezerwuarze; przy progu >1 m nie stosujemy modelu proxy.

Kolizje niekatastroficzne i ich istniejąca pozostałość celu nie są zmieniane.
Model nie opisuje masy poniżej 1 mm, nie odtwarza usuniętych hipotetycznych
kandydatów i nie dowodzi, że nadwyżka rezerwuaru rzeczywiście jest jednym
lub dwoma dużymi odłamkami. Śledzone proxy mogą też reprezentować kilka
realnych części konstrukcji. W szczególności niedobór rezerwy małych
odłamków oznacza, że nie ma podstaw do tworzenia dodatkowej pozostałości.

## Włączenie i porównanie

Domyślna konfiguracja i dotychczasowe scenariusze pozostają bez zmian,
żeby zachować możliwość reprodukcji wcześniejszych eksperymentów.
W nowym scenariuszu `catalogue_full_remnants` włączono tryb `parental`
oraz śledzenie pozostałości. Aby porównać samą zmianę rezerwuaru,
użyj dwóch identycznych plików scenariusza z `am_model: parental`,
zmieniając wyłącznie `track_residual_remnants` z false na true.

```powershell
uv run python -m kessler_sim.cascade --scenario catalogue_full_remnants --years 1 --seed 1 --solar-cycle nominal --output results/f9_9_5_4_smoke.json
```

W dowolnym scenariuszu JSON (także historycznym) można ustawić
`"track_residual_remnants": true` przed jego załadowaniem.

## Diagnostyka

`delta_v_diagnostics.residual_remnants` zawiera masę przed podziałem,
oczekiwaną rezerwę, niedobór, nadwyżkę nierozdzieloną, status każdego
rodzica, liczbę i masę utworzonych proxy oraz ID obiektów zachowanych na
orbicie. Osobno raportujemy utratę przez ucieczkę/reentry.
`assigned_sbm_fragments` nie obejmuje proxy, `assigned_fragments` obejmuje
wszystkie obiekty przed filtrem orbitalnym. Statystyki samplera SBM nie
obejmują dodatkowych proxy. `tracked_mass_kg + lost_mass_kg + untracked_mass_kg`
nadal domyka masę katastrofy.

## Źródło i ograniczenia

P. Krisko (2011), *Proper Implementation of the 1998 NASA Breakup Model*,
ODQN 15(4), s. 5: https://www.orbitaldebris.jsc.nasa.gov/quarterly-news/pdfs/ODQNv15i4.pdf#page=5
— uzasadnienie osobnego traktowania dużych fragmentów; powyższa metoda
proxy jest własnym uproszczeniem, nie algorytmem zalecanym przez NASA.
Do walidacji historycznej należy porównać liczby, masy, orbity i czasy
życia przy tym samym katalogu, progu i seedach, z trybem włączonym i wyłączonym.
