"""Intrinsic sensitivity: parent-specific provenance and direct pre-cap tail count."""
import argparse
import json
from pathlib import Path
import sys
import numpy as np
ROOT=Path(__file__).resolve().parents[1]
sys.path.insert(0,str(ROOT/'src'))
from collision_physics import fragmentation as fr


def run(seeds):
    cases=[]
    for name,ma,mb,ra,rb,speed in [('iridium_inputs',900.,560.,1.5,1.2,11.7),('fengyun_inputs',880.,600.,1.5,.5,8.07)]:
        for types in [('SC','SC'),('SC','RB'),('RB','SC'),('RB','RB')]:
            a=fr.Body(ma,ra,(speed*mb/(ma+mb),0.,0.),types[0]); b=fr.Body(mb,rb,(-speed*ma/(ma+mb),0.,0.),types[1])
            for model in (('legacy','SC','RB','parental') if types==('SC','SC') else ('parental',)):
                rows=[]
                for seed in range(seeds):
                    r=fr.simulate_collision(a,b,seed=seed,am_model=model)
                    dv=r.velocity_kms-r.v_cm_kms
                    assigned=None if r.fragment_parent_index is None else [float(r.mass_kg[r.fragment_parent_index==i].sum()) for i in (0,1)]
                    rows.append(dict(n=r.n_fragments,mass=float(r.mass_kg.sum()),above=r.dv_count_above_cap_before,cap=int(r.dv_cap_applied),residual=r.remnant_mass_kg,assigned=assigned,
                        violation=bool(np.linalg.norm(dv,axis=1).max(initial=0)>r.dv_cap_kms+1e-10 or r.dv_kinetic_fraction>1+1e-12 or r.mass_kg.sum()>r.mass_budget_kg+1e-9 or (assigned is not None and (assigned[0]>ma+1e-9 or assigned[1]>mb+1e-9)))))
                n=sum(x['n'] for x in rows); above=sum(x['above'] for x in rows)
                cases.append(dict(case=name,parent_types=types,model=model,seeds=seeds,mean_fragments=float(np.mean([x['n'] for x in rows])),mean_fragment_mass_kg=float(np.mean([x['mass'] for x in rows])),mean_residual_kg=float(np.mean([x['residual'] for x in rows])),cap_event_count=sum(x['cap'] for x in rows),direct_above_cap_count=above,all_fragment_count=n,direct_above_cap_fraction=above/n if n else 0.,mean_parent_fragment_mass_kg=[float(np.mean([x['assigned'][i] for x in rows])) for i in (0,1)] if model=='parental' else None,violations=sum(x['violation'] for x in rows)))
    return dict(scope='Intrinsic sensitivity; parent types hypothetical except SC/SC for Iridium inputs; direct pre-cap count after momentum centering, not all vectors changed by clipping/recentering, no orbital replay or mass-closure replacement.',seeds=seeds,cases=cases)


def main():
    p=argparse.ArgumentParser(description=__doc__);p.add_argument('--seeds',type=int,default=500);p.add_argument('--output',type=Path,default=ROOT/'results/f9_9_5_2_parental_am.json');a=p.parse_args()
    if a.seeds<1:p.error('--seeds must be positive')
    report=run(a.seeds);a.output.parent.mkdir(parents=True,exist_ok=True);a.output.write_text(json.dumps(report,indent=2,allow_nan=False),encoding='utf-8')
    for c in report['cases']:
        if c['model']=='parental' or c['parent_types']==('SC','SC'):
            print(c['case'], '/'.join(c['parent_types']),c['model'],f"mass={c['mean_fragment_mass_kg']:.2f} kg; cap events={c['cap_event_count']}/{a.seeds}; direct tail={100*c['direct_above_cap_fraction']:.3f}%; violations={c['violations']}")
    print('JSON:',a.output)

if __name__=='__main__':main()
