"""Reproduce the assignment and proxy sensitivity audit without a local catalogue."""
import argparse
import csv
from pathlib import Path
import numpy as np
from kessler_sim import orbits, BreakupConfig, Simulation


def sample(seed, types, mode, limit):
    t = 600.
    sim = Simulation(config=BreakupConfig(seed=seed,am_model=mode, max_proxy_fraction=limit,
                                         max_fragments=60000, track_residual_remnants=True))
    a = orbits.R_MEAN+800.
    delta = np.arcsin(5./np.sqrt(orbits.MU/a))
    zero = np.zeros(2)
    el = orbits.Elements(np.full(2,a),zero,np.pi/2+np.array([-delta,delta]),zero,zero,zero)
    masses = [9000.,1000.]
    sim.table.add([1,2],['a','b'],'debris',masses,[2.5,1.5],el,t_ref=t,am_parent_type=list(types))
    ev = sim.trigger_breakup(1,2,t)
    if not ev.catastrophic:
        raise ValueError('expected catastrophic breakup')
    diag = ev.delta_v_diagnostics
    proxy = diag['residual_remnants']
    parents = proxy['parents']
    mask = ~np.isin(ev.fragment_ids,proxy['retained_ids'])
    origins = ev.fragment_origin_ids[mask]
    return dict(types='+'.join(types), mode=mode, effective=diag['am_model_effective'],
                limit=limit, seed=seed, retained_sbm=len(origins),
                smaller_share=float(np.mean(origins==2)), proxy_kg=proxy['created_mass_kg'],
                max_proxy_fraction=max(p['promoted_mass_kg']/m for p,m in zip(parents,masses)),
                unresolved_excess_kg=sum(p['unresolved_excess_kg'] for p in parents),
                untracked_kg=ev.untracked_mass_kg,
                mass_error_kg=abs(sum(masses)-ev.tracked_mass_kg-ev.lost_mass_kg-ev.untracked_mass_kg),
                momentum_error_kg_kms=ev.cm_momentum_error_kg_kms,
                energy_ratio=ev.cm_energy_after_j/ev.cm_energy_before_j,
                cap_violation=int(diag['hypervelocity_cap_violation']))


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('out',type=Path)
    parser.add_argument('--seeds',type=int,default=30)
    args = parser.parse_args()
    args.out.parent.mkdir(exist_ok=True,parents=True)
    with args.out.open('w',newline='') as f:
        writer = None
        for types in [('unknown','unknown'),('RB','unknown'),('RB','SC')]:
            for mode,limit in [('parental',1.),('parental_v2',1.),('parental_v2',.5),('parental_v2',.25)]:
                for seed in range(1,args.seeds+1):
                    r = sample(seed,types,mode,limit)
                    if writer is None:
                        writer = csv.DictWriter(f, fieldnames=r)
                        writer.writeheader()
                    writer.writerow(r)
