"""Cross-check published aggregate tables offline. Standard library only."""
import argparse
from collections import defaultdict
import csv
import json
from math import isclose, isfinite
from pathlib import Path
from statistics import mean


def read(path):
    with path.open(encoding='utf-8-sig') as file:
        return list(csv.DictReader(file))


def check(ok, label):
    if not ok:
        raise ValueError(label)


def close(x,y):
    check(isclose(float(x),float(y),rel_tol=1e-10,abs_tol=1e-8), f'{x} != {y}')


def verify(out):
    hist = {(r['cloud'],int(r['year'])):int(r['observed']) for r in read(out/'historical_counts.csv')}
    nasa = {'IRIDIUM 33': (479,364),'COSMOS 2251': (1342,1141),'FENGYUN 1C':(3076,2880)}
    anchors = []
    for c,values in nasa.items():
        for year,n in zip([2013,2016],values):
            anchors.append(dict(cloud=c,year=year,nasa=n,fixed=hist[c,year],
                                difference=hist[c,year]-n))
    raw = read(out/'annual.csv') + read(out/'transfer.csv')
    by_cloud = defaultdict(list)
    for row in raw:
        by_cloud[row['cloud']].append(row)
    check(set(by_cloud)==set(nasa)|{'TOTAL','COSMOS 1408'}, 'cloud names')
    for c, rows in by_cloud.items():
        years = list(range(2022 if c=='COSMOS 1408' else 2020,2027))
        check([int(r['year']) for r in rows]==years, c)
        for k in rows[0].keys()-{'cloud','year'}:
            series=[float(r[k]) for r in rows]
            close(series[0],rows[0]['observed'])
            check(all(isfinite(x) and x >= 0 for x in series), k)
            check(all(y<=x+1e-8 for x,y in zip(series,series[1:])), k)
            if c=='TOTAL':
                for i,x in enumerate(series):
                    close(x,sum(float(by_cloud[name][i][k]) for name in nasa))
            if k=='observed' and c in nasa:
                for year,x in zip(years,series):
                    close(x,hist[c,year])
    metrics = read(out/'metrics.csv')+read(out/'transfer_metrics.csv')
    check(len(metrics)==39,'expected 4 x 9 and 3 models')
    for row in metrics:
        r=by_cloud[row['cloud']]
        y=[float(v['observed']) for v in r]
        p=[float(v[row['model']]) for v in r]
        err=[a-b for a,b in zip(p,y)]
        loss=[abs(a-b) for a,b in zip(err,err[1:])]
        close(err[-1],row['bias_end'])
        close(p[-1],row['predicted_end'])
        close(y[-1],row['observed_end'])
        close(mean(map(abs,err[1:])),row['mae_stock'])
        close(mean(loss),row['mae_losses'])
        close(100*sum(map(abs,err[1:]))/sum(y[1:]),row['wape_stock_pct'])
        close(100*sum(loss)/(y[0]-y[-1]),row['wape_losses_pct'])
    seeds = read(out/'synthetic.csv')
    for c in nasa:
        for mode in ('original','v2'):
            for sun in ('cycle','observed'):
                selected=[r for r in seeds if (r['cloud'],r['mode'],r['sun'])==(c,mode,sun)]
                check(sorted(int(r['seed']) for r in selected)==list(range(1,11)),'synthetic seeds')
                for r in by_cloud[c]:
                    close(r[mode+'_'+sun], hist[c,2020]*mean(
                        int(s['n_'+r['year']])/int(s['n_2020']) for s in selected))
    cadence = read(out/'cadence.csv')
    check(len(cadence)==30 and {(int(r['ticks_per_year']),int(r['seed'])) for r in cadence}==
          {(t,s) for t in (6,12,52) for s in range(1,11)},'paired sample')
    for r in cadence:
        check(int(r['years'])==5 and int(r['initial_alive'])==32589, 'catalogue')
        check(0<=int(r['ticks'])-5*int(r['ticks_per_year'])<=1, 'ticks')
    for row in read(out/'cadence_summary.csv'):
        sub=[r for r in cadence if r['ticks_per_year']==row['ticks']]
        close(row['expected'],mean(float(r['expected_collisions']) for r in sub))
        close(row['collisions'],mean(float(r['secondary_collisions']) for r in sub))
    impacts=read(out/'breakup.csv')
    groups=defaultdict(list)
    for r in impacts:
        groups[(r['types'],r['mode'],r['limit'])].append(r)
        check(float(r['max_proxy_fraction'])<=float(r['limit'])+1e-12,'proxy limit')
        check(int(r['cap_violation'])==0 and 0<=float(r['energy_ratio'])<=1+1e-10,'energy or speed')
        check(max(float(r[k]) for k in ['mass_error_kg','momentum_error_kg_kms'])<1e-8,'balance')
    check(len(groups)==12 and all(sorted(int(x['seed']) for x in g)==list(range(1,31))
          for g in groups.values()),'breakup seeds')
    return dict(observed_reference=anchors, metrics_checked=len(metrics),
                synthetic_rows=len(seeds), cadence_runs=len(cadence), impacts=len(impacts),
                maxima={k:max(float(r[k]) for r in impacts) for k in
                    ('mass_error_kg','momentum_error_kg_kms','energy_ratio','cap_violation')},
                means=[dict(types=k[0],mode=k[1],limit=float(k[2]),**{
                    key:mean(float(v[key]) for v in g) for key in
                    ('smaller_share','proxy_kg','max_proxy_fraction','unresolved_excess_kg','untracked_kg')})
                       for k,g in groups.items()])


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('out',type=Path)
    folder=parser.parse_args().out
    result=verify(folder)
    (folder/'verification.json').write_text(json.dumps(result,indent=2)+'\n')
    print('OK',result['metrics_checked'],'metric rows,',result['impacts'],'impacts')
