"""Refresh only the 30 forced-impact runs and the matched solar-cloud experiment.

Run from the repository root. Preserve the old directory and raw provenance.
The original 140 non-impact runs are copied byte for byte, never relabelled.
"""
import argparse
import gzip
import hashlib
import json
from pathlib import Path
import shutil
import subprocess
import sys

import numpy as np

from kessler_sim.study import CASES, provenance
from kessler_sim.study_provenance import OLD, CORRECTED, compatible


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def read(path):
    return json.loads(path.read_text(encoding='utf-8'))


def copy_verified(source, target):
    if target.exists():
        if sha(source) != sha(target):
            raise ValueError(f'Existing copy differs: {target}')
    else:
        shutil.copy2(source, target)


def prepare(old, new):
    current = provenance()
    if any(current.get(k) != v for k,v in CORRECTED.items()):
        raise ValueError('This refresh is only for the exact RB/SC correction')
    manifest = read(old/'manifest.json')
    if not compatible(manifest['sha256'], current, impact=False) or any(
            manifest['sha256'].get(k) != v for k,v in OLD.items()):
        raise ValueError('Old inputs differ from the expected original study')
    if manifest['years'] != 100 or manifest['numpy'] != np.__version__:
        raise ValueError(f"Need original NumPy {manifest['numpy']} and 100-year results; current NumPy {np.__version__}")
    audit = read(old/'audit.json')
    expected = {f'{c}-{s}.json.gz' for c in CASES for s in range(1,11)}
    if set(audit['raw_hashes']) != expected:
        raise ValueError('Incomplete original audit')
    for name in sorted(expected):
        path = old/'runs'/name
        if sha(path) != audit['raw_hashes'][name]:
            raise ValueError(f'Original trajectory checksum mismatch: {path}')
    # Verify inputs used only by the historical diagnostic as well.
    from validate_nine import OBS_FILE, NAME, resolve
    historical = read(old/'historical.json')
    for path, key in [(OBS_FILE,'solar_sha256'),(resolve(NAME),'input_sha256'),
                      (Path(__file__).with_name('validate_nine.py'),'script_sha256')]:
        data = Path(path).read_bytes()
        if historical[key] not in {hashlib.sha256(b).hexdigest() for b in
                                  (data,data.replace(b'\r\n',b'\n'))}:
            raise ValueError(f'Historical input changed: {path}')
    (new/'runs').mkdir(parents=True,exist_ok=True)
    for case, cfg in CASES.items():
        if cfg.impact:
            continue
        for seed in range(1,11):
            name = f'{case}-{seed}.json.gz'
            path = old/'runs'/name
            with gzip.open(path,'rt',encoding='utf-8') as stream:
                r = json.load(stream)
            if not (r['completed'] and r['study']['case_name']==case and r['seed']==seed
                    and not r['case']['impact'] and r['study']['sha256']==manifest['sha256']):
                raise ValueError(f'Incompatible original run {path}')
            copy_verified(path,new/'runs'/name)
    for name in ['historical.json','historical_seeds.csv','historical_events.csv',
                 'historical_height.csv','benchmark.json']:
        copy_verified(old/name,new/name)
    print('Verified and retained 140 unchanged trajectories.',flush=True)


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument('--workers', type=int, default=2)
    p.add_argument('--fast', action='store_true')
    p.add_argument('--publish', action='store_true',help='swap in new results only after successful full audit')
    a=p.parse_args()
    if a.workers<1:
        p.error('positive workers required')
    old=Path('results/nine')
    new=Path('results/nine_corrected')
    backup=Path('results/nine_before_parent_fix')
    if a.publish and backup.exists():
        p.error(f'Backup already exists: {backup}; do not overwrite it')
    if a.fast:
        from kessler_sim.fast_drag import _load
        _load()
    prepare(old,new)
    mode=['--fast'] if a.fast else []
    subprocess.run([sys.executable,'-m','kessler_sim.study','--cases','impact','impact_500','impact_1000',
                    '--years','100','--seeds','1-10','--workers',str(a.workers),'--out',str(new),*mode],check=True)
    subprocess.run([sys.executable,'tools/validate_nine.py','--part','solar','--seeds','10','--out',str(new),*mode],check=True)
    subprocess.run([sys.executable,'tools/analyse_nine.py','--seeds','10','--out',str(new)],check=True)
    checks=read(new/'audit.json')
    if checks['runs']!=170 or checks['snapshots']!=17170:
        raise ValueError('Incomplete corrected ensemble')
    if a.publish:
        old.rename(backup)
        try:
            new.rename(old)
        except OSError:
            backup.rename(old)
            raise
        print(f'Published {old}; previous results preserved in {backup}')
    else:
        print(f'Corrected results are in {new}; original results unchanged.')


if __name__=='__main__':
    main()
