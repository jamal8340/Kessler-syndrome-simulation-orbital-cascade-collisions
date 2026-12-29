"""Compare homogeneous A/M modes using production fragmentation, not orbit replay."""
from __future__ import annotations
import argparse
import hashlib
import json
from pathlib import Path
import sys
import numpy as np

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT/'src'))
from collision_physics import fragmentation as fr

CASES = (
    ('iridium_cosmos', 900., 560., 1.5, 1.2, 11.7),
    ('fengyun_asat', 880., 600., 1.5, .5, 8.07),
    ('synthetic_noncat', 1000., .1, 1.5, .05, 10.),
)


def compare(seeds):
    cases = []
    for name, ma, mb, ra, rb, speed in CASES:
        a = fr.Body(ma, ra, (speed*mb/(ma+mb), 0., 0.))
        b = fr.Body(mb, rb, (-speed*ma/(ma+mb), 0., 0.))
        before = .5e6*ma*mb/(ma+mb)*speed**2
        result = {}
        for model in ("legacy", "SC", "RB"):
            rows = []
            for seed in range(seeds):
                r = fr.simulate_collision(a, b, seed=seed, am_model=model)
                dv = r.velocity_kms-r.v_cm_kms
                dv_mag = np.linalg.norm(dv, axis=1)
                large = r.lc_m >= 1.
                rows.append(dict(count=r.n_fragments, mass=float(r.mass_kg.sum()), residual=r.remnant_mass_kg,
                    large_count=int(large.sum()), large_mass=float(r.mass_kg[large].sum()),
                    energy_fraction=float(.5e6*np.sum(r.mass_kg[:,None]*dv**2)/before),
                    momentum_error=float(np.linalg.norm(np.sum(r.mass_kg[:,None]*dv,axis=0))),
                    mass_error=abs(float(r.mass_kg.sum())+r.remnant_mass_kg-ma-mb),
                    budget_violation=bool(r.mass_kg.sum()>r.mass_budget_kg+1e-9),
                    cap_violation=bool(r.dv_cap_kms is not None and len(dv_mag) and dv_mag.max()>r.dv_cap_kms+1e-10),
                    cap_applied=r.dv_cap_applied))
            means = {k:float(np.mean([x[k] for x in rows])) for k in ('count','mass','residual','large_count','large_mass','energy_fraction')}
            result[model] = dict(means=means, max_mass_error_kg=max(x['mass_error'] for x in rows),
                max_momentum_error_kg_kms=max(x['momentum_error'] for x in rows),
                max_energy_fraction=max(x['energy_fraction'] for x in rows),
                energy_violations=sum(x['energy_fraction']>1+1e-12 for x in rows),
                mass_budget_violations=sum(x['budget_violation'] for x in rows),
                cap_violations=sum(x['cap_violation'] for x in rows),
                cap_applied_count=sum(x['cap_applied'] for x in rows))
        cases.append(dict(case=name, inputs=dict(mass_a_kg=ma,mass_b_kg=mb,radius_a_m=ra,radius_b_m=rb,impact_speed_kms=speed),models=result))
    return dict(scope='Homogeneous sensitivity modes, intrinsic fragmentation only, same seed numbers not identical draws; no new mass closure or historical orbit validation.',seeds=seeds,l_min_m=.1,numpy_version=np.__version__,source_sha256=hashlib.sha256(Path(fr.__file__).read_bytes()).hexdigest(),cases=cases)


def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('--seeds',type=int,default=500)
    p.add_argument('--output',type=Path,default=ROOT/'results/f9_9_5_1_am_comparison.json')
    args=p.parse_args()
    if args.seeds<1: p.error('--seeds must be positive')
    report=compare(args.seeds)
    args.output.parent.mkdir(parents=True,exist_ok=True)
    args.output.write_text(json.dumps(report,indent=2,allow_nan=False),encoding='utf-8')
    for case in report['cases']:
        for model,x in case['models'].items():
            print(case['case'], model, x['means'], 'violations:', x['mass_budget_violations'],x['energy_violations'],x['cap_violations'])
    print('JSON:',args.output)


if __name__=='__main__':
    main()
