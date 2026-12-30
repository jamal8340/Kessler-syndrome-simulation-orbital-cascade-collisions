"""Generate a self-contained Polish dashboard. No remote scripts or network requests."""
import json
from pathlib import Path
from .study_provenance import compatible


def render(out,runs,annual,altitude,events,settings):
    keys = ('alive','leo_10cm','collisions','catastrophic_leo','g2plus','g3plus','alive_mass_kg',
            'fragments_alive','expected_collisions','failed','disposed','launched','direct_children_20y','generated','drag_new','controlled')
    series, bins = {}, {}
    for r in annual:
        data = series.setdefault(r['case'],{}).setdefault(r['seed'],[])
        data.append([round(r[k],4) if r[k] is not None else None for k in keys])
    for r in altitude:
        bins.setdefault(r['case'],{}).setdefault(r['seed'],{}).setdefault(r['year'],[]).append(r['alive'])
    payload = dict(keys=keys,runs=runs,series=series,bins=bins,settings=settings,
                   events=[[e['case'],e['seed'],round(e['year'],5),round(e['altitude_km'],1),
                            e['generation'],e['catastrophic']] for e in events if e['origin']!='preloaded'])
    benchmark = out/'benchmark.json'
    if benchmark.exists():
        payload['benchmark'] = json.loads(benchmark.read_text(encoding='utf-8'))['frozen']['kernels']
    historical = out/'historical.json'
    if historical.exists():
        d = json.loads(historical.read_text(encoding='utf-8'))
        if not compatible(d['engine'], json.loads((out/'manifest.json').read_text(encoding='utf-8'))['sha256'], impact=False):
            raise ValueError('Historical diagnostic and experiment sources differ')
        payload['validation'] = {pid:[p['y2026'],d['parents'][pid]['y2026']['mean'],
            p['y2026']/p['y2016'],d['parents'][pid]['ratio_16_26']['mean']]
            for pid,p in d['observations'].items()}
    text = Path(__file__).with_name('study_template.html').read_text(encoding='utf-8')
    data = json.dumps(payload,separators=(',',':'),allow_nan=False).replace('<',r'\u003c')
    (out/'index.html').write_text(text.replace('/*DATA*/', data),encoding='utf-8')
