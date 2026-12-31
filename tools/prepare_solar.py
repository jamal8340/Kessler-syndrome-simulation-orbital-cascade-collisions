"""Extract daily historical (OBS and INT) F10.7 and Ap from https://celestrak.org/SpaceData/SW-All.csv ."""
import csv
from datetime import date, timedelta
from pathlib import Path
import sys


START, STOP = date(2006, 1, 1), date(2026, 12, 28)


def extract_ap(source, output):
    """Daily mean Ap (AP_AVG) over the same dates as the F10.7 table."""
    with Path(source).open(encoding="utf-8-sig") as file:
        rows = [(r['DATE'], float(r['AP_AVG']), r['F10.7_DATA_TYPE'])
                for r in csv.DictReader(file) if r['F10.7_DATA_TYPE'] in ('OBS', 'INT')
                and START.isoformat() <= r['DATE'] <= STOP.isoformat()]
    if len(rows) != (STOP-START).days+1 or any(not 0 <= ap <= 400 for _, ap, _ in rows):
        raise ValueError('Missing or invalid Ap observation')
    with Path(output).open('w', encoding='ascii', newline='') as file:
        writer = csv.writer(file, lineterminator='\n')
        writer.writerow(['date', 'ap_avg', 'flag'])
        writer.writerows(rows)


def extract(source, output):
    start, stop = START, STOP
    with Path(source).open(encoding="utf-8-sig") as file:
        rows = [(date.fromisoformat(r['DATE']), float(r['F10.7_OBS']), r['F10.7_DATA_TYPE'])
                for r in csv.DictReader(file) if r['F10.7_DATA_TYPE'] in ('OBS', 'INT')
                and start.isoformat() <= r['DATE'] <= stop.isoformat()]
    if len(rows) != (stop-start).days+1 or any(
            dt != start+timedelta(days=i) or not 30 < flux < 1000
            for i, (dt, flux, flag) in enumerate(rows)):
        raise ValueError('Missing, duplicate or invalid F10.7 observation')
    with Path(output).open('w', encoding='ascii', newline='') as file:
        writer = csv.writer(file, lineterminator='\n')
        writer.writerow(['date', 'f107_obs_sfu', 'flag'])
        writer.writerows(rows)


if __name__ == '__main__':
    folder = Path(__file__).resolve().parents[1] / 'data/raw/solar'
    if sys.argv[2:] == ['--ap-only']:     # keep the committed F10.7 table unchanged
        extract_ap(sys.argv[1], folder / 'ap_obs.csv')
    else:
        extract(sys.argv[1], folder / 'f107_obs.csv')
        extract_ap(sys.argv[1], folder / 'ap_obs.csv')
