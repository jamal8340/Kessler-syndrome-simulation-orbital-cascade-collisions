"""Extract daily historical (OBS and INT) F10.7 from https://celestrak.org/SpaceData/SW-All.csv ."""
import csv
from datetime import date, timedelta
from pathlib import Path
import sys


def extract(source, output):
    start, stop = date(2006, 1, 1), date(2026, 12, 28)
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
    extract(sys.argv[1], Path(__file__).resolve().parents[1] / 'data/raw/solar/f107_obs.csv')
