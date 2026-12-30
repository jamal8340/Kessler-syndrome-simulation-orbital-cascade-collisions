"""Recompute one study trajectory with full orbital histories and serve it to Unity."""
import argparse
import asyncio
import csv
import json
from pathlib import Path

from .cascade_preview import CascadePreviewServer
from .study import CASES, simulate, provenance, SCENARIO, study_options, study_paths


def ensemble_points(directory, case, scenario=SCENARIO):
    path = directory/'summary.csv'
    if not path.exists():
        return []
    manifest = json.loads((directory/'manifest.json').read_text(encoding='utf-8'))
    if manifest['sha256'] != provenance(scenario):
        return []  # never mix the interactive run with an unrelated saved catalogue
    with path.open(encoding='utf-8') as file:
        return [dict(year=int(r['year']), runs=int(r['n']), total=int(r['requested']),
                     leo=float(r['leo_10cm_mean']), collisions=float(r['collisions_mean']),
                     descendants=float(r['g2plus_mean']))
                for r in csv.DictReader(file) if r['case']==case and int(r['n']) > 0]


def build_server(sim, report, case, *, directory=Path('results/nine'), port=8765, pause=True):
    if sim.fast_forward:
        raise ValueError('replay requires full histories')
    server = CascadePreviewServer(sim, report, port=port, rate_hz=5, pause_at_events=pause)
    # Legacy clients display a single global station-keeping flag. During
    # a blackout the capability is absent even though the drag law permits it.
    if report['case'].get('blackout'):
        server.metadata['stationkeeping'] = False
    server.metadata['study'] = dict(case=case, seed=report['seed'],
        kernel='I-CUBE' if report['encounter_kernel']=='sphere' else 'CUBE',
        checkpoints=[dict(t=h['t'], leo=h['leo_10cm'], mass_kg=h['alive_mass_kg'],
                          launched=h['launched'], failed=h['failed'], disposed=h['disposed'])
                     for h in report['history']],
        ensemble=ensemble_points(directory,case,report.get('scenario', SCENARIO)))
    return server


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--case',choices=CASES,default='impact')
    parser.add_argument('--seed',type=int,default=1)
    parser.add_argument('--years',type=int,default=1)
    parser.add_argument('--port',type=int,default=8765)
    study_options(parser)
    parser.add_argument('--continuous',action='store_true')
    args=parser.parse_args()
    if args.seed < 0 or args.years < 1 or not 1 <= args.port <= 65535:
        parser.error('invalid seed, duration or port')
    scenario, args.out = study_paths(args)
    sim,report = simulate(CASES[args.case],args.seed,args.years,scenario=scenario)
    server = build_server(sim,report,args.case,directory=args.out,port=args.port,pause=not args.continuous)
    sim.clock.set_speed(86400.)
    print(f'Ready for Unity on ws://127.0.0.1:{args.port} ({report["status"]})',flush=True)
    try:
        asyncio.run(server.serve_forever())
    except KeyboardInterrupt:
        pass


if __name__ == '__main__':
    main()
