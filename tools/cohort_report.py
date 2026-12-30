"""Generate offline Polish report and paired sampling summary from aggregate CSVs."""
import argparse
import csv
from html import escape
from pathlib import Path
from statistics import mean, stdev
from scipy.stats import t as student


def read(path):
    with path.open(encoding='utf-8-sig') as file:
        return list(csv.DictReader(file))


def num(value, dec=1):
    return f'{float(value):,.{dec}f}'.replace(',', ' ').replace('.', ',')


def table(headers, rows):
    return '<div class="scroll"><table><thead><tr>'+''.join(
        f'<th>{cell}</th>' for cell in headers)+'</tr></thead><tbody>'+''.join(
        '<tr>'+''.join(f'<td>{cell}</td>' for cell in row)+'</tr>' for row in rows)+'</tbody></table></div>'


def cadence(out):
    data = read(out/'cadence.csv')
    groups = {}
    for r in data:
        groups.setdefault(int(r['ticks_per_year']),{})[r['seed']] = r
    ref = groups[max(groups)]
    if not all(g.keys()==ref.keys() for g in groups.values()) or len(ref)<2:
        raise ValueError('incomplete paired trials')
    rows = []
    for ticks, g in sorted(groups.items()):
        def values(field):
            return [float(r[field]) for r in g.values()]
        diff = [float(r['expected_collisions'])-float(ref[s]['expected_collisions']) for s,r in g.items()]
        half = student.ppf(.975,len(diff)-1)*stdev(diff)/len(diff)**.5
        rows.append(dict(ticks=ticks, n=len(g), expected=mean(values('expected_collisions')),
            sd=stdev(values('expected_collisions')), collisions=mean(values('secondary_collisions')),
            avg_alive=mean(values('final_alive')), delta=mean(diff), lo=mean(diff)-half, hi=mean(diff)+half))
    with (out/'cadence_summary.csv').open('w',newline='') as f:
        writer=csv.DictWriter(f, fieldnames=rows[0])
        writer.writeheader()
        writer.writerows(rows)
    return table(['Próbki / rok','Średnia Σp','SD','Kolizje','Obiekty na końcu','Różnica Σp i 95% PU¹'],
        [[r['ticks'],num(r['expected'],3),num(r['sd'],3),num(r['collisions']),num(r['avg_alive'],0),
          f"{num(r['delta'],3)} [{num(r['lo'],3)} do {num(r['hi'],3)}]" if r['ticks']!=max(groups) else 'odniesienie']
          for r in rows])


LABELS = {'observed':'Katalog', 'orbit_cycle':'Orbity GCAT · cykl', 'orbit_observed':'Orbity GCAT · znane Słońce',
          'original_cycle':'Wersja 3ac6a63 · cykl', 'original_observed':'Wersja 3ac6a63 · znane Słońce',
          'v2_cycle':'Zderzenie v2 · cykl', 'v2_observed':'Zderzenie v2 · znane Słońce',
          'line_7y':'Trend z 7 lat','line_3y':'Trend z 3 lat', 'constant':'Brak zmian'}


def chart(rows):
    keys = [k for k in ('observed','v2_cycle','orbit_cycle','orbit_observed','line_7y') if k in rows[0]]
    colors = dict(zip(keys,['#132938','#b94d1f','#006b66','#7450ae','#688095']))
    ymax = float(rows[0]['observed'])
    def x(i): return 76+690*i/(len(rows)-1)
    def y(v): return 265-235*float(v)/ymax
    lines = ['<svg role="img" aria-label="Liczba obiektów na orbicie pierwszego stycznia" viewBox="0 0 810 310">']
    for i in range(5):
        h = y(ymax*i/4)
        lines.append(f'<path d="M76 {h}h690" stroke="#d7e3e7"/><text x="64" y="{h+5}" text-anchor="end">{num(ymax*i/4,0)}</text>')
    for i,r in enumerate(rows):
        lines.append(f'<text x="{x(i)}" y="292" text-anchor="middle">{r["year"]}</text>')
    for k in reversed(keys):
        pts = ' '.join(f'{x(i)},{y(r[k])}' for i,r in enumerate(rows))
        dash = 'stroke-dasharray="7 4"' if k in ('orbit_observed','line_7y') else ''
        lines.append(f'<polyline points="{pts}" fill="none" stroke="{colors[k]}" stroke-width="3" {dash}/>')
        for i,r in enumerate(rows):
            lines.append(f'<circle cx="{x(i)}" cy="{y(r[k])}" r="4" fill="{colors[k]}"><title>{LABELS[k]} · {r["year"]} · {num(r[k])}</title></circle>')
    return ''.join(lines)+'</svg><div class="key">'+''.join(
        f'<span style="color:{colors[k]}">● {LABELS[k]}</span>' for k in keys)+'</div>'


def panel(cloud, annual, scores):
    rows = [r for r in annual if r['cloud']==cloud]
    metrics = {r['model']:r for r in scores if r['cloud']==cloud}
    entries=[]
    for k,label in LABELS.items():
        if k not in metrics:
            continue
        m=metrics[k]
        entries.append([label,num(m['predicted_end']),num(m['bias_end']),num(m['mae_stock']),
                        num(m['wape_stock_pct'])+'%',num(m['mae_losses']),num(m['wape_losses_pct'])+'%'])
    header = 'Trzy starsze chmury razem' if cloud=='TOTAL' else escape(cloud.title())
    desc = ('Osobne zdarzenie po okresie kalibracji, niższe orbity.' if cloud=='COSMOS 1408' else
            'Parametry A/M przeniesione z innego zdarzenia.' if cloud=='FENGYUN 1C' else
            'Suma może ukrywać błędy o przeciwnych znakach.' if cloud=='TOTAL' else
            'Dane do stycznia 2020 r. wykorzystano do wspólnego dopasowania A/M.')
    keys = [k for k in LABELS if k in rows[0]]
    return f"""<section><p class="kicker">{rows[0]['year']} – 2026  /  1 stycznia</p><h2>{header}</h2>
    <p>{desc} W katalogu liczba obiektów spadła z <b>{rows[0]['observed']}</b> do <b>{rows[-1]['observed']}</b>.</p>""" + chart(rows) + table(
    ['Metoda','2026','Błąd 2026','MAE stanu','WAPE stanu','MAE ubytku','WAPE ubytku'],entries) + '<details><summary>Wartości dla każdego roku</summary>'+table(['Rok']+[LABELS[k] for k in keys],
    [[r['year']]+[num(r[k]) for k in keys] for r in rows])+'</details></section>'


def pooled_errors(annual, out):
    groups = {c:[r for r in annual if r['cloud']==c] for c in
              ('IRIDIUM 33','COSMOS 2251','FENGYUN 1C')}
    result=[]
    for model in LABELS:
        if model=='observed':
            continue
        totals=[0.]*4
        for g in groups.values():
            y=[float(r['observed']) for r in g]
            e=[float(r[model])-a for r,a in zip(g,y)]
            totals[0]+=sum(map(abs,e[1:]))
            totals[1]+=sum(y[1:])
            totals[2]+=sum(abs(a-b) for a,b in zip(e,e[1:]))
            totals[3]+=y[0]-y[-1]
        result.append(dict(model=model,wape_stock_pct=100*totals[0]/totals[1],
                           wape_losses_pct=100*totals[2]/totals[3]))
    with (out/'pooled.csv').open('w',newline='') as f:
        writer=csv.DictWriter(f, fieldnames=result[0])
        writer.writeheader()
        writer.writerows(result)
    return table(['Metoda','WAPE stanu','WAPE ubytku'],[
        [LABELS[r['model']],num(r['wape_stock_pct'],2)+'%',num(r['wape_losses_pct'],2)+'%']
        for r in result])


def build(out):
    annual = read(out/'annual.csv')+read(out/'transfer.csv')
    scores = read(out/'metrics.csv')+read(out/'transfer_metrics.csv')
    panels = ''.join(panel(c,annual,scores) for c in ('TOTAL','IRIDIUM 33','COSMOS 2251','FENGYUN 1C','COSMOS 1408'))
    head = """<!doctype html><html lang="pl"><meta charset="utf-8"><meta name="viewport" content="width=device-width,initial-scale=1">
<title>Kessler | Test historyczny</title><style>
*{box-sizing:border-box}body{margin:0;background:#f0f5f6;color:#152e3e;font:16px/1.53 system-ui,sans-serif}
main{max-width:1020px;margin:auto;padding:20px}header{background:#102e41;color:white;padding:38px;border-radius:20px}
h1,h2{line-height:1.13;letter-spacing:-.03em;margin:10px 0 16px}h1{font-size:clamp(28px,5vw,47px)}
h2{font-size:30px}.kicker{color:#08746e;letter-spacing:.13em;font-weight:750;font-size:12px;text-transform:uppercase}
header .kicker{color:#8fedda}section{margin:18px 0;background:white;border-radius:18px;padding:26px 34px;break-inside:avoid}
p{max-width:86ch}svg{display:block;width:100%;margin:auto;max-width:810px;fill:#3e5869;font-size:15px}
.key{display:flex;flex-wrap:wrap;gap:4px 18px;font-weight:650;font-size:13px;justify-content:center}
.scroll{overflow:auto}table{width:100%;border-collapse:collapse;font-variant-numeric:tabular-nums;font-size:13px;margin:17px 0}
th,td{text-align:right;border-bottom:1px solid #dfe9eb;padding:9px 6px;white-space:nowrap}th:first-child,td:first-child{text-align:left}
th{background:#eaf3f3}summary{cursor:pointer;color:#006b66;font-weight:bold}a{color:#006b66}
@media(max-width:620px){main{padding:8px}header,section{padding:16px}}@media print{body{background:white}main{padding:0}section{padding:10px}table{font-size:10px}header{color:#132938}summary{display:none}}
</style><main><header><div class="kicker">Kessler &nbsp; / &nbsp; 3ac6a63 + wariant v2</div>
<h1>Ile odłamków pozostaje na orbicie?</h1>
<p>Porównanie rocznych stanów czterech grup odłamków z datami zejść z orbity w SATCAT. Każda krzywa zaczyna od tej samej zaobserwowanej liczby. Kolejnych lat nie korygujemy pomiarami.</p></header>
<section><h2>Jak czytać wynik</h2>
<p><b>Zderzenie</b> generuje własne odłamki. Skalujemy wyłącznie udział ocalałych do liczby na początku testu. <b>Orbity GCAT</b> wykorzystują wczesne orbity rzeczywistych obiektów i statystyczny rozkład stosunku pola powierzchni do masy (A/M), dopasowany do zaniku dwóch chmur w latach 2013–2020.</p>
<p><b>Cykl</b> powtarza wcześniejszą aktywność słoneczną z przesunięciem o 11 lat. <b>Znane Słońce</b> korzysta z rzeczywistego przebiegu F10.7, dostępnego dopiero po czasie. Trend przedłuża średni roczny ubytek.</p>
<p><b>MAE</b> to przeciętny bezwzględny błąd w obiektach. <b>WAPE</b> dzieli sumę bezwzględnych błędów przez sumę obserwacji. Stan liczymy na początku roku, ubytek między kolejnymi datami. Dodatni błąd końcowy oznacza nadmiar obiektów w modelu. Kolumny błędu pomijają datę startową.</p></section>"""
    tail = """<section><h2>Jak często sprawdzać kolizje?</h2>
<p>Pełny katalog, pięć lat bez startów, dziesięć tych samych ziaren losowych na wariant. Σp to suma prawdopodobieństw par w przebiegu. SD opisuje rozrzut Σp między przebiegami. Kolizje to średnia liczba wylosowanych zdarzeń.</p>"""+cadence(out)+"""
<p>¹ Przybliżony przedział ufności z rozkładu t dla sparowanych różnic względem 52 próbek rocznie. To sprawdzian numeryczny. Nie określa błędu prognozy względem rzeczywistej liczby kolizji.</p></section>
<section><h2>Zakres dowodów</h2><p>To retrospektywna rekonstrukcja wybranych obiektów. Daty z obecnych katalogów mogą uwzględniać korekty. Test nie mierzy zdolności wykrywania odłamków, nowych startów ani częstotliwości rzeczywistych kolizji. Szczegóły metody i ograniczenia zawiera raport dołączony do pakietu.</p>
<p><a href="https://celestrak.org/pub/satcat.csv">CelesTrak SATCAT</a> · <a href="https://planet4589.org/space/gcat/">GCAT</a> · <a href="https://celestrak.org/SpaceData/SW-All.csv">F10.7</a> · <a href="https://www.orbitaldebris.jsc.nasa.gov/quarterly-news/pdfs/odqnv17i1.pdf">NASA ODQN 17(1)</a></p></section></main></html>"""
    main = """<section><p class="kicker">Wynik główny &nbsp; / &nbsp; 18 porównań</p>
<h2>Ile błędu ukrywa suma?</h2>
<p>Najpierw liczymy błąd osobno dla każdej z trzech chmur i każdego z sześciu lat. Dopiero potem sumujemy wartości bezwzględne. W ten sposób nadmiar odłamków w jednej chmurze nie kompensuje braku w innej.</p>"""+pooled_errors(annual,out)+"""
<p>Porównaj tę tabelę z sumą na pierwszym wykresie. Dopasowanie wspólnego A/M osiągnęło górną granicę rozrzutu. Traktuj je jako próbę kalibracji, bez przenoszenia do innych populacji. Kosmos 1408 ma inny okres obserwacji i jest oceniany osobno.</p></section>"""
    (out/'WALIDACJA.html').write_text(head+main+panels+tail,encoding='utf-8')


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('out',type=Path)
    build(parser.parse_args().out)
