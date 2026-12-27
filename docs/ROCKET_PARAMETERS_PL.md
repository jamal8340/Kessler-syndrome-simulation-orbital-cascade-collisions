# F8.1 — parametry członów rakiet

Nowy katalog GP/SATCAT dostaje 30 jawnych modeli rodzin członów rakiet.
Stary katalog TLE oraz jego parametry pozostają bez zmian. Model SL-16
z F7 (8900 kg) również pozostaje bez zmian. Dopasowanie następuje wyłącznie
po klasyfikacji `rocket_body` i dokładnej znormalizowanej nazwie. Brak modelu
pozostawia wcześniejszy fallback, a raport podaje jego liczebność.

## Źródła i ograniczenia

- Anselmo, Pardini, *Ranking upper stages in low Earth orbit for active removal*,
  EUCASS 2015, tabela 1, s. 3–6: https://www.eucass.eu/component/docindexer/?id=3851&task=download
- ESA/Thales Alenia Space, D4R final presentation, 2017, slajd 15:
  https://nebula.esa.int/sites/default/files/neb_study/1250/C4000116081FP.pdf
- SOZ: masa w tabeli EUCASS; wymiary przykładowego obiektu NORAD 38347:
  https://findyourobject.gmspazio.com/en/en/obj/14/38347/sl-12-r-b-aux-motor.aspx
- Blok-L/ML: przykładowy SL-6 R/B(2), NORAD 13897:
  https://keeptrack.space/satellite/13897
- Electron Kick Stage: Rocket Lab Electron Payload User Guide, specyfikacja Kick Stage:
  https://www.readkong.com/page/launch-payload-user-s-guide-august-2020-version-6-5-7292873

Tabela w `src/data_pipeline/rocket_parameters.py` zawiera masy suche i przybliżone
wymiary. Nie są to pomiary mas poszczególnych obiektów. Pozostałe paliwo i wyposażenie
misji są nieznane. `rocket_family_proxy` oznacza reprezentatywny wariant w obrębie
nazwy katalogowej, która może obejmować różne wersje. Przykładowo Ariane 5 może być
członem EPS lub ESC; wybrano ESC jako przybliżenie dla tej grupy. Falcon 9 i Delta 4
również mają warianty i różne dane w źródłach. Dla niejednoznacznych Delta 1 nie
przypisano pozornie dokładnej masy. W przyszłości potrzebne jest mapowanie po COSPAR
lub indywidualnym identyfikatorze, np. na podstawie ESA DISCOS.

Średnia powierzchnia rzutu zamkniętego walca o długości L i średnicy D przy
losowej orientacji wynosi A = pi*D*(L+D/2)/4. Promień kolizyjny = sqrt(A/pi).
Geometryczne A/M = A/m. Jeżeli F7 dopuszcza dopasowanie A/M z zaniku orbity,
używamy go w oporze, bez zmieniania masy ani promienia kolizyjnego. To efektywne
A/M, nie pomiar powierzchni. Wszystkie człony są pasywne.

## Powtarzalność

Zachowaj pliki F7 w `data/local/full_catalogue/` pod osobną nazwą. Ponowny import
z tych samych CSV i tej samej epoki pozwala izolować efekt zmiany parametrów.
Raport `rocket_bodies` podaje pokrycie nowych modeli, fallback, typy i całkowitą
masę. Nie commituj lokalnych danych ani wyników na poziomie obiektów.
F8.1 nie zmienia jeszcze niepewnych payloadów, fragmentacji ani Cube Method.
