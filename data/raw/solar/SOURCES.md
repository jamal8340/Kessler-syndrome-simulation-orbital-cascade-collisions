# Źródła plików w tym katalogu

- `ap_obs.csv`: średnie dobowe Ap z pliku CelesTrak `SW-All.csv` (https://celestrak.org/SpaceData/SW-All.csv,
  pobrany 31.12.2026, SHA-256 `17e595b40b3ae6c2…`), tylko daty i kolumny `AP_AVG`, `F10.7_DATA_TYPE`.
  Indeks Kp/ap/Ap: GFZ, licencja CC BY 4.0. Matzka J. i in. (2021), "Geomagnetic Kp index", V. 1.0,
  GFZ Data Services, https://doi.org/10.5880/Kp.0001; Matzka J. i in. (2021), Space Weather,
  https://doi.org/10.1029/2020SW002641.
- `msis_density_f107_ap.csv`: uśrednione globalnie gęstości obliczone modelem NRLMSIS 2.1 przez pymsis
  (`tools/msis_ap_table.py`). Model MSIS (NRL) jest udostępniany do niekomercyjnych celów akademickich:
  https://github.com/SWxTREC/pymsis/blob/main/MSIS2_LICENSE. Licencja nie mówi wprost o tabelach wynikowych.
