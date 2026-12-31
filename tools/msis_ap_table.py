"""NRLMSIS 2.1 global mean density over F10.7 x Ap x height, for the optional Ap drag mode.

Same averaging as msis_density_table.py. Run:
    uv run --no-project --python 3.12 --with pymsis python tools/msis_ap_table.py
"""
from pathlib import Path

from msis_density_table import HEIGHTS_KM, LEVELS, global_mean_density

F107 = [f for f, _ in LEVELS]
AP = [0, 4, 9, 15, 22, 30, 48, 80]
OUTPUT = Path(__file__).resolve().parents[1] / 'data/raw/solar/msis_density_f107_ap.csv'


def main():
    lines = ['f107,ap,' + ','.join(f'h{int(h)}' for h in HEIGHTS_KM)]
    for f107 in F107:
        for ap in AP:
            lines.append(f'{f107},{ap},' + ','.join(f'{x:.5e}' for x in global_mean_density(f107, ap)))
    OUTPUT.write_text('\n'.join(lines) + '\n', encoding='ascii')
    print(OUTPUT)


if __name__ == '__main__':
    main()
