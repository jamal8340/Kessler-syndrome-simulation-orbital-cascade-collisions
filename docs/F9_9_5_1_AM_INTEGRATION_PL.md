# F9.9.5.1 – eksperymentalna integracja A/M

Domyślny `am_model="legacy"` zachowuje dotychczasowe losowanie. Jawne
`"SC"` i `"RB"` uruchamiają rozkłady z F9.9.4 w produkcyjnej fragmentacji,
również przez pole `am_model` w JSON scenariusza lub `BreakupConfig`.
Wybór jest jednorodny dla całego zdarzenia, nie oznacza identyfikacji
materiału fragmentu ani automatycznego doboru do typu rodzica.

Źródło: Johnson et al. (2001), DOI 10.1016/S0273-1177(01)00423-9,
równania 5–7. Mieszanina liniowa w Lc między 8 i 11 cm jest założeniem
F9.9.4, nie odtworzeniem dokładnego mostka EVOLVE. Raport ESA/ESOC
15857/01/D/HK (2004), sekcja 2.3.2, opisuje inny mostek i zakres R/B;
nie rozstrzygamy tej różnicy w niniejszym eksperymencie.

Nie zmieniono reguły selekcji masy, rekonstrukcji chmur, limitu Δv,
promienia kolizji ani progu domyślnego 10 cm. Nadal nie modelujemy masy
nieśledzonej przez jawne próbkowanie poniżej tego progu. Rozkłady A/M
wpływają na masę oraz Δv pośrednio przez istniejące równania. Zmiana
kolejności losowania oznacza, że równe seedy nie gwarantują par identycznych
fragmentów. Nie wolno interpretować trybu RB jako rekonstrukcji zdarzenia
Iridium/Cosmos ani Fengyun.

`uv run python tools/compare_am_models.py --seeds 500` zapisuje
`results/f9_9_5_1_am_comparison.json` (bez propagacji orbitalnej).
Testy: `uv run pytest -q tests/test_am_model_integration.py tests/test_am_model_engine.py`.
