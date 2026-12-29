# F9.5 — audyt zastosowania limitu Δv

## Reguła kwalifikacji

Limit jest aktywny wyłącznie wtedy, gdy skonfigurowano próg i prędkość względna
kolizji przekracza go ściśle:

`v_rel_kms > hypervelocity_threshold_kms`

Nie porównujemy `sampled_max_delta_v_before_cap_kms` z progiem. Próg dotyczy
prędkości zderzenia rodziców, a nie prędkości odrzutu fragmentów.

Jeżeli limit jest aktywny:

`hypervelocity_cap_kms = hypervelocity_cap_factor * v_rel_kms`

`hypervelocity_cap_kms = null` nie oznacza limitu równego zero. Oznacza, że
limit nie ma zastosowania albo został wyłączony. Rozróżnia to pole
`hypervelocity_cap_status`.

## Statusy diagnostyczne

- `disabled` — `hypervelocity_threshold_kms` ustawiono na `null`.
- `not_applicable_below_threshold` — próg istnieje, ale `v_rel_kms` nie jest
  większe od progu (równość również nie aktywuje limitu).
- `applied` — ograniczenie zmieniło co najmniej jeden kick lub prędkość chmury.
- `not_needed` — limit był aktywny, ale końcowe prędkości nie wymagały redukcji.

`hypervelocity_cap_violation` sprawdza końcową prędkość fragmentów względem
globalnego środka masy obu pierwotnych obiektów i jest oceniane tylko wtedy, gdy
limit ma zastosowanie. Prędkość względem przypisanego rodzica jest osobną diagnostyką.
`hypervelocity_cap_margin_kms` to limit minus końcowe maksimum; wartość ujemna
oznacza przekroczenie. `hypervelocity_cap_tolerance_kms` zapisuje tolerancję
numeryczną użytą w teście naruszenia.

## Ograniczenie interpretacji

F9.5 porządkuje audyt i semantykę diagnostyki. F9.8.1 egzekwuje limit po
rekonstrukcji dwóch chmur w globalnym układzie CM. Nie kalibruje ani nie potwierdza
fizycznej poprawności wartości progu 4 km/s lub współczynnika 1.3. Ich zasadność
wymaga odrębnego uzasadnienia materiałowego i porównania z dokumentacją/modelami
referencyjnymi.
