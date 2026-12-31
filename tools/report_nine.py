"""Generate self-contained Polish reports and nine scalable figures from audited data."""
import csv
from html import escape
import io
import json
from pathlib import Path
import statistics

import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.ticker import FuncFormatter
import numpy as np


def fmt(x, digits=1):
    if x is None or x=='':
        return '—'
    return f'{float(x):,.{digits}f}'.replace(',',' ').replace('.',',').replace('-','−')


def load(out,file):
    with (out/file).open(encoding='utf-8') as f:
        return list(csv.DictReader(f))


def band_label(row):
    return f"{row['lo']}–{row['hi']}"


def render(out):
    def js(k):
        return json.loads((out/(k+'.json')).read_text(encoding='utf-8'))
    h,cloud,qa,benchmark = [js(k) for k in ('historical','solar_cloud','audit','benchmark')]
    n=len(qa['seeds'])
    summary={(r['case'],int(r['year'])):r for r in load(out,'summary.csv')}
    data={(r['case'],r['metric']):r for r in load(out,'metrics_summary.csv')}
    dif={(r['case'],r['metric']):r for r in load(out,'paired_metrics.csv')}
    metrics=load(out,'metrics.csv')
    shells={(r['case'],int(r['lo']),int(r['stop'])):r for r in load(out,'shells_summary.csv')
            if r['start']=='0' and 300<=int(r['lo'])<2000}
    series=load(out,'annual.csv')
    case='closed'
    labels={'closed':'Odniesienie','impact_500':'500 km','impact':'800 km','impact_1000':'1000 km',
            'no_avoidance':'0%','avoid_50':'50%','avoid_90':'90%','avoid_99':'99%','avoid_999':'99,9%',
            'blackout':'Awaria globalna','failures':'Awarie 5% rocznie','high_sun':'Wysoka','low_sun':'Niska',
            'cube':'CUBE 32,24 km','radius_15':'I-CUBE 15 km','launches':'1500 rocznie','growth':'3000 rocznie'}
    def v(c,key):
        return float(data[c,key]['mean'])
    def m(c,key,k=1):
        return fmt(v(c,key),k)
    def moment(c,key,k=1):
        r=data[c,key]
        return fmt(r['mean'],k)+' ± '+fmt(r['sd'],k)
    def delta(c,key,k=1):
        r=dif[c,key]
        return f"{fmt(r['mean'],k)} [{fmt(r['low'],k)} do {fmt(r['high'],k)}]"
    def stat(c,y,key,k=1):
        r=summary[c,y]
        return fmt(r[key+'_mean'],k)+' ± '+fmt(r[key+'_sd'],k)
    def ymean(c,y,key,k=1):
        return fmt(summary[c,y][key+'_mean'],k)
    def series_of(c,key):
        items=[r for r in series if r['case']==c]
        return np.array([float(r[key]) for r in items]).reshape(n,101)
    def effect(c,key):
        if not dif[c,key]['low']:
            return 'Za mało danych, by określić niepewność różnicy.'
        a,b=float(dif[c,key]['low']),float(dif[c,key]['high'])
        return ('Przedział obejmuje zero, więc kierunek różnicy jest niepewny.' if a<=0<=b else
                'Przedział dla tej pary wariantów leży po jednej stronie zera. Nie obejmuje niepewności modelu.')

    navy,teal,amber,blue='#12344b','#087c70','#b95118','#4969a2'
    plt.rcParams.update({'font.size':10,'axes.spines.top':False,'axes.spines.right':False,
        'axes.spines.left':False,'axes.edgecolor':'#cbd7dc','axes.labelcolor':navy,
        'text.color':navy,'ytick.color':navy,'xtick.color':navy,'ytick.major.size':0,
        'axes.facecolor':'none','svg.fonttype':'none','svg.hashsalt':'nine','font.family':'DejaVu Sans'})
    figures=out/'figures'
    figures.mkdir(exist_ok=True)
    sections=[]
    def chart(title, ylabel, xlabel=None):
        fig,ax=plt.subplots(figsize=(9.4,3.55),layout='constrained')
        ax.set_title(title,loc='left',pad=13,fontsize=13,weight=700)
        ax.set_ylabel(ylabel,labelpad=9)
        if xlabel: ax.set_xlabel(xlabel)
        ax.grid(axis='y',color='#dfe6ea',linewidth=.75)
        ax.set_axisbelow(True)
        ax.yaxis.set_major_formatter(FuncFormatter(lambda x,pos:fmt(x,1 if x%1 else 0)))
        return ax
    def add(title,question,answer,ax,headers,rows,notes):
        number=len(sections)+1
        if ax.get_legend_handles_labels()[1]:
            ax.legend(frameon=False,loc='upper center',bbox_to_anchor=(.5,-.22 if ax.get_xlabel() else -.12),
                      ncol=4,fontsize=9)
        buf=io.StringIO()
        ax.figure.savefig(buf,format='svg',metadata={'Date':None})
        plt.close(ax.figure)
        svg=buf.getvalue()
        file=f'figures/{number:02d}.svg'
        (out/file).write_text(svg,encoding='utf-8')
        inline=svg[svg.index('<svg'):].replace('id="','id="f'+str(number)+'_').replace('href="#','href="#f'+str(number)+'_').replace('url(#','url(#f'+str(number)+'_')
        sections.append(dict(title=title,q=question,a=answer,fig=inline,file=file,head=headers,rows=rows,notes=notes))

    base=series_of(case,'leo_10cm')
    year=np.arange(101)
    ax=chart('Populacja LEO po wyłączeniu nowych startów','Obiekty ≥10 cm','Lata od początku')
    ax.fill_between(year,base.min(0),base.max(0),color=teal,alpha=.13,label='Minimum i maksimum')
    for s in base:
        ax.plot(year,s,color=teal,lw=.6,alpha=.28)
    ax.plot(year,base.mean(0),color=teal,lw=2.4,label='Średnia')
    ax.set_xlim(0,100)
    ax.set_ylim(bottom=0)
    years=[10,25,50,100]
    add('Populacja bez nowych startów','Jak zmienia się liczba obiektów na orbicie w ciągu stulecia?',
        f"Na początku model obejmuje {fmt(base[0,0],0)} obiektów ≥10 cm na LEO. Po 100 latach pozostaje średnio {m(case,'final',0)}. "
        f"Między 25. a 100. rokiem wzrost występuje w {fmt(n*v(case,'increase_25_100'),0)} z {n} prób. "
        f"Średnia zmiana w tym okresie wynosi {m(case,'delta_25_100',0)} obiektów.",ax,
        ['Rok','LEO ≥10 cm','Wszystkie orbity','Zderzenia','G2+','Nowe odłamki','Wejścia w atmosferę','Usunięcia po misji'],
        [[y,stat(case,y,'leo_10cm',0),ymean(case,y,'alive',0),stat(case,y,'collisions'),ymean(case,y,'g2plus'),
          ymean(case,y,'generated',0),ymean(case,y,'drag_new',0),ymean(case,y,'disposed',0)] for y in years],
        f"Ubytek w pierwszych latach zależy od założenia o zakończeniu misji i skuteczności usuwania. "
        f"Kryterium dwóch dekad wzrostu z katastroficznymi zderzeniami potomnymi spełnia {summary[case,100]['signals']} z {n} prób. "
        "To pomocnicze kryterium. Nie pozwala stwierdzić, że kaskada jest samopodtrzymująca.")
    impacts=['impact_500','impact','impact_1000']
    ax=chart('Odłamki pierwotnej chmury wciąż na orbicie','Średnia liczba odłamków','Wiek chmury w latach')
    for c,col in zip(impacts,[amber,teal,blue]):
        xx=[0,1,10,25,50,100]
        ax.plot(xx,[v(c,'initial_cloud')]+[v(c,'cloud_'+str(y)) for y in xx[1:]],'o-',color=col,label=labels[c],lw=2)
    ax.set_ylim(bottom=0)
    add('Jedna duża kolizja','Czy znaczenie jednego zdarzenia zależy od wysokości?',
        f"Do katalogu dodano dwa ciała o masach 9 t i 1 t. Zderzają się przy 10 km/s. Po 100 latach z pierwotnej chmury na 800 km "
        f"pozostaje średnio {m('impact','cloud_remaining',0)} odłamków. Z tą chmurą wiąże się średnio {m('impact','from_initial')} dalszych zderzeń.",ax,
        ['Wysokość','Odłamki na starcie','Czas do 100 lat [lata]','Zderzenia losowe','Potomne z chmury','Δ LEO 10 lat','Δ 25 lat','Δ 50 lat','Δ 100 lat'],
        [[labels[c],moment(c,'initial_cloud',0),moment(c,'cloud_rmst100'),moment(c,'collisions'),m(c,'from_initial')]+
         [fmt(float(summary[c,y]['leo_10cm_mean'])-float(summary[case,y]['leo_10cm_mean']),0) for y in years] for c in impacts],
        'Δ oznacza różnicę w liczbie obiektów ≥10 cm na LEO względem odniesienia, łącznie z dalszymi skutkami zderzeń. '
        f"Na 800 km różnica po stuleciu wynosi {delta('impact','final',0)}. {effect('impact','final')} "
        'Czas życia to średnia z min(czas do zniknięcia, 100 lat). Punkty na wykresie łączą kolejne pomiary.')
    ax=chart('Odłamki pozostające na orbicie w trzech przekrojach','Liczba odłamków')
    xx=np.array([2013,2016,2026.86])
    rows=[]
    for pid,label,col in [('24946','Iridium 33',teal),('22675','Cosmos 2251',amber)]:
        a,b=h['observations'][pid],h['parents'][pid]
        vals=[a[k] for k in ('y2013','y2016','y2026')]
        pred=[b[k]['mean'] for k in ('y2013','y2016','y2026')]
        ax.plot(xx,vals,'o-',label=label+' · katalog',color=col,lw=2)
        ax.plot(xx,pred,'s--',label=label+' · model',color=col,lw=1.6)
        rows.append([label,fmt(b['initial']['mean'],0)]+[f'{o} / {fmt(p,0)}' for o,p in zip(vals,pred)]+
            [fmt(100*vals[2]/vals[1])+'% / '+fmt(b['ratio_16_26']['mean']*100)+'%',
             fmt(a['height_km_median'])+' / '+fmt(b['height_km_median']['mean']),fmt(b['height_km_ks']['mean'],2)])
    ax.set_xticks(xx,['I 2013','I 2016','XI 2026'])
    cloud_findings=''
    for pid,label in [('24946','Iridium 33'),('22675','Cosmos 2251')]:
        a,b=h['observations'][pid],h['parents'][pid]
        cloud_findings+=(f"{label}: w 2026 r. model ma {fmt(b['y2026']['mean'],0)} obiektów, katalog {fmt(a['y2026'],0)}; "
            f"od 2016 r. w modelu pozostaje {fmt(100*b['ratio_16_26']['mean'],0)}% obiektów, w katalogu {fmt(100*a['y2026']/a['y2016'],0)}%. ")
    ax.set_ylim(bottom=0)
    add('Rekonstrukcja Iridium 33 i Cosmos 2251','Czy model odtwarza obie chmury z 10 lutego 2009 roku?',
        f"Równanie liczebności NASA SBM dla 1460 kg daje {fmt(h['sbm_above_10cm'],0)} odłamków ≥10 cm. Po ograniczeniu masy i odrzuceniu niedozwolonych orbit "
        f"symulator śledzi średnio {fmt(h['event']['count']['mean'])} ± {fmt(h['event']['count']['sd'])}. "
        "Zestawienie NASA ze stycznia 2016 obejmuje 2296 skatalogowanych do tego czasu odłamków, z czego 1505 pozostawało na orbicie.",ax,
        ['Chmura','Model na starcie','I 2013','I 2016','XI 2026','2026 / 2016','Mediana h [km]','D KS dla h'],rows,
        'W parach podano katalog / model. Wiersze TLE dotyczą wyłącznie DEB. Po uwzględnieniu obu identyfikatorów macierzystych byłoby 109 i 581 wpisów. '
        +cloud_findings+
        'Współczynnik D KS mierzy maksymalną różnicę dystrybuant wysokości średnich w 2026 roku. Zero oznacza identyczne rozkłady. Zmiany wykrywalności ograniczają porównanie.')
    avoid=['no_avoidance','avoid_50','avoid_90','avoid_99','avoid_999']
    ax=chart('Zderzenia w ciągu 100 lat przy różnych założeniach o unikaniu','Zderzenia','Redukcja intensywności dla par z co najmniej jednym sterowalnym satelitą')
    for i,c in enumerate(avoid):
        xx=[float(r['collisions']) for r in metrics if r['case']==c]
        ax.scatter(i+np.linspace(-.10,.10,len(xx)),sorted(xx),color=blue,s=21,alpha=.6,label='Przebiegi' if i==0 else '')
        ax.hlines(np.mean(xx),i-.25,i+.25,color=amber,lw=3,label='Średnia' if i==0 else '')
    ax.set_xticks(np.arange(len(avoid)),[labels[c] for c in avoid])
    ax.set_ylim(bottom=0)
    raw=benchmark['frozen']['kernels'][case]
    share=raw['raw_controlled_same_family']['mean']/raw['raw_all']['mean']
    add('Unikanie zderzeń','Jak zmiana skuteczności manewrów wpływa na długoterminową ewolucję?',
        f"Bez unikania przypada średnio {m(avoid[0],'collisions')} zderzeń, z czego {m(avoid[0],'collisions_10')} w pierwszej dekadzie. "
        f"Przy redukcji o 99,9% w obu typach par średnia za stulecie to {m(avoid[-1],'collisions')}.",ax,
        ['Redukcja','Zderzenia','Pierwsze 10 lat','G2+','G3+','Nowe odłamki','LEO ≥10 cm po 100 latach'],
        [[labels[c],moment(c,'collisions'),m(c,'collisions_10'),moment(c,'g2plus'),m(c,'g3plus'),m(c,'generated',0),moment(c,'final',0)] for c in avoid],
        f"W teście na zamrożonym katalogu {fmt(100*share)}% surowej intensywności I-CUBE przypada na pary sterowalnych obiektów z tej samej rozpoznanej konstelacji. "
        f"Bez unikania przeliczenie prawdopodobieństw dla 6 próbek rocznie daje {fmt(raw['raw_6']['mean'])} zdarzeń na rok, a z wagami dobowymi {fmt(raw['raw_daily']['mean'])}. "
        'Model nie odtwarza koordynacji faz przez operatora. Wysokie wartości przy braku unikania są wynikiem scenariusza skrajnego. '
        'Odniesienie ma dwie różne redukcje, 90% i 99,9%, więc nie jest punktem tej serii.')
    fail=[case,'no_avoidance','blackout','failures']
    names=['Odniesienie','Bez unikania','Awaria globalna','Awarie 5% rocznie']
    ax=chart('Tempo przyrostu liczby zderzeń po utracie kontroli','Średnia skumulowana liczba zderzeń','Lata od początku')
    for c,label,color in zip(fail,names,[teal,amber,blue,navy]):
        ax.plot(year,series_of(c,'collisions').mean(0),color=color,label=label,lw=2)
    ax.set_xlim(0,100)
    ax.set_ylim(bottom=0)
    add('Globalna utrata kontroli','Czym różni się utrata unikania od całkowitej awarii?',
        f"Awaria wyłącza unikanie, utrzymywanie orbity i planowe usuwanie u wszystkich {fmt(qa['blackout_failed'],0)} sterowalnych satelitów obecnych po odrzuceniu niskich perygeów. "
        f"Zmiana liczby zderzeń względem odniesienia to {delta('blackout','collisions')}. {effect('blackout','collisions')}",ax,
        ['Wariant','Zderzenia','Δ LEO od startu','G2+ do 100 lat','Czekanie G2+ [lata]','Czekanie G3+ [lata]','Usunięcia po misji'],
        [[label,moment(c,'collisions'),m(c,'delta_100',0),f"{fmt(n*v(c,'seen_g2'),0)}/{n}",moment(c,'wait100_g2'),moment(c,'wait100_g3'),m(c,'disposed',0)]
         for c,label in zip(fail,names)],
        'Po utracie kontroli satelity na niskich orbitach mogą szybciej wejść w atmosferę. Wariant stopniowy zwiększa roczne prawdopodobieństwo awarii z 1% do 5% dla sterowalnych satelitów LEO w trakcie misji. '
        'Czekanie to średni czas do pierwszej kolizji danej lub dalszej generacji, ograniczony do stulecia. Próba bez zdarzenia wnosi 100 lat ekspozycji. Rozkład na wysokościach podano w shells_summary.csv.')
    sun=['low_sun',case,'high_sun']
    ax=chart('Ta sama chmura na 800 km przy trzech poziomach aktywności','Odłamki wciąż na orbicie','Wiek chmury w latach')
    rows=[]
    for c,key,label,color in zip(sun,['low','nominal','high'],['Niska','Nominalna','Wysoka'],[blue,teal,amber]):
        d=cloud['summary'][key]
        ax.plot([0,1,10,25,50,100],[d['initial']['mean']]+[d['remaining_'+str(y)]['mean'] for y in (1,10,25,50,100)],'o-',color=color,label=label,lw=2)
        rows.append([label,fmt(d['rmst100_y']['mean'])+' ± '+fmt(d['rmst100_y']['sd']),
                     fmt(d['remaining_100']['mean'],0),m(c,'drag',0),moment(c,'collisions')]+[ymean(c,y,'leo_10cm',0) for y in years[1:]])
    ax.set_ylim(bottom=0)
    add('Aktywność Słońca','Jak zmienia się czas przebywania odłamków na orbicie?',
        f"Średni czas życia mierzony przez maksymalnie 100 lat spada z {rows[0][1]} roku przy niskiej aktywności do {rows[2][1]} roku przy wysokiej. "
        'Przy silniejszym ogrzewaniu górna atmosfera rozszerza się, co zwiększa opór na danej wysokości.',ax,
        ['Aktywność','Czas chmury [lata]','Pozostało z chmury','Wejścia w atmosferę','Zderzenia','LEO po 25 l.','Po 50 l.','Po 100 l.'],rows,
        'Wykres i dwie pierwsze miary dotyczą osobnej chmury bez dalszych zderzeń, identycznej w trzech wariantach dla danego ziarna. '
        'Pozostałe kolumny dotyczą pełnego katalogu bez wymuszonej kolizji. Krzywe NASA MSFC P5, P50 i P95 po 2041 roku powtarzają ostatni cykl. Nie wyznaczają przedziału prognozy stulecia.')
    bands=[300,500,700,900,1100,1300]
    group=[shells[case,k,100] for k in bands]
    worst=max(group,key=lambda r:float(r['pooled_per_100k']))
    largest=max(group,key=lambda r:float(r['mean_residents_mean']))
    names=[band_label(r) for r in group]
    ax=chart('Częstość zderzeń z uwzględnieniem czasu przebywania','Zdarzenia na 100 tys. obiektolat','Wysokość w km')
    # Paired cluster bootstrap: an entire trajectory is a sampling unit.
    raw_shells=load(out,'shells.csv')
    idx=np.random.default_rng(2026).integers(0,n,(10000,n))
    rates={}
    for lo in bands:
        rows=[r for r in raw_shells if r['start']=='0' and r['stop']=='100' and r['case']==case and int(r['lo'])==lo]
        sample=np.array([[float(r['events']),float(r['object_years'])] for r in sorted(rows,key=lambda a:int(a['seed']))])
        counts,weights=sample[idx].sum(1).T
        rates[lo]=1e5*counts/weights
    diff=np.percentile(rates[300]-rates[700],[2.5,97.5])
    low,high=np.percentile(np.array([rates[lo] for lo in bands]),[2.5,97.5],axis=1)
    means=np.array([float(r['pooled_per_100k']) for r in group])
    ax.bar(names,means,color=[amber if r==worst else teal for r in group],width=.62)
    ax.errorbar(np.arange(len(bands)),means,yerr=[np.maximum(0,means-low),np.maximum(0,high-means)],
                fmt='none',ecolor=navy,elinewidth=1.5,capsize=5,label='Orientacyjny przedział 95% dla częstości')
    qualification='Ranking tych dwóch pasm nie jest rozstrzygnięty.' if diff[0]<=0<=diff[1] else ''
    add('Wysokość i częstość kolizji','Czy największa populacja oznacza największą częstość zdarzeń na jednostkę ekspozycji?',
        f"Najwięcej obiektów przebywa średnio w paśmie {band_label(largest)} km. Najwyższa częstość po uwzględnieniu ekspozycji wynosi {fmt(worst['pooled_per_100k'],2)} zdarzenia na 100 tys. obiektolat w paśmie {band_label(worst)} km. "
        f"Dla różnicy częstości między 300–500 a 700–900 km orientacyjny przedział 95% wynosi od {fmt(diff[0],2)} do {fmt(diff[1],2)}. {qualification}",ax,
        ['Pasmo [km]','Obiekty średnio','Na 10⁹ km³','Obiektolata łącznie','Zderzenia łącznie','Na 100 tys.','Czas do 20 l.'],
        [[band_label(r),fmt(r['mean_residents_mean'],0),fmt(r['density_billion_km3_mean'],2),fmt(r['exposure'],0),r['total_events'],fmt(r['pooled_per_100k'],2),fmt(r['pooled_rmst20'])] for r in group],
        'Przedziały na wykresie wyznaczono metodą bootstrap, losując ze zwracaniem całe przebiegi. Każde zdarzenie liczymy raz. Mianownik szacujemy z chwilowych pozycji wszystkich śledzonych obiektów w losowych próbkach czasu. Wskaźnik opisuje pasmo, a ryzyko konkretnego satelity zależy też od jego orbity, rozmiaru i sterowalności. '
        'Czas do 20 lat to średni czas życia odłamków utworzonych w paśmie w pierwszych 80 latach, przy 20 latach obserwacji każdej chmury. Znak — oznacza brak pełnej kohorty.')
    methods=[case,'cube','radius_15']
    names=['I-CUBE 20 km','CUBE 32,24 km','I-CUBE 15 km']
    ax=chart('Rozrzut wyników przy zmianie metody losowania kolizji','Zderzenia w ciągu 100 lat','Numer ziarna losowego')
    for c,label,color in zip(methods,names,[teal,amber,blue]):
        selected=sorted((r for r in metrics if r['case']==c),key=lambda r:int(r['seed']))
        ax.scatter(qa['seeds'],[int(r['collisions']) for r in selected],label=label,color=color,s=50,alpha=.8)
    ax.set_xticks(qa['seeds'])
    ax.set_ylim(bottom=0)
    add('Porównanie CUBE i I-CUBE','Jak wybór sąsiedztwa zmienia oszacowanie liczby zderzeń?',
        f"Różnica CUBE minus I-CUBE 20 km wynosi {delta('cube','collisions')} zderzeń w stuleciu. {effect('cube','collisions')}",ax,
        ['Metoda','Zderzenia','Min–maks','Nowe odłamki','LEO po 100 latach','G2+','Katastroficzne na LEO / rok'],
        [[label,moment(c,'collisions'),fmt(data[c,'collisions']['min'],0)+'–'+fmt(data[c,'collisions']['max'],0),
          m(c,'generated',0),moment(c,'final',0),m(c,'g2plus'),ymean(c,100,'catastrophic_leo_rate',3)] for c,label in zip(methods,names)],
        f"Porównano sześcian i kulę o tej samej objętości oraz mniejszą kulę. Na zamrożonym katalogu I-CUBE 20 km daje {fmt(raw['cat_6']['mean'],3)} oczekiwanych katastroficznych kolizji LEO rocznie przy 6 próbkach i {fmt(raw['cat_daily']['mean'],3)} przy przeliczeniu dobowym. "
        'To kontrola wagi czasowej na tych samych stanach, bez zmian populacji. Żadna z dwóch metod nie odtwarza rzeczywistej koniunkcji.')
    launches=[case,'launches','growth']
    ax=chart('Zderzenia na jednostkę ekspozycji w pierwszej dekadzie','Zdarzenia na 100 tys. obiektolat','Wysokość w km')
    for j,(c,name,col) in enumerate(zip(launches,['Bez startów','1500 rocznie','3000 rocznie'],[navy,teal,amber])):
        ax.bar(np.arange(6)+(j-1)*.25,[float(shells[c,k,10]['pooled_per_100k']) for k in bands],width=.23,color=col,label=name)
    ax.set_xticks(np.arange(6),[band_label(r) for r in group])
    add('Rozbudowa megakonstelacji','Co dzieje się po dekadzie intensywnych startów?',
        f"Przy 3000 nowych satelitów rocznie przez 10 lat model daje średnio {m('growth','collisions_10')} zderzeń w pierwszej dekadzie. "
        f"Różnica po 100 latach względem wariantu bez startów wynosi {delta('growth','collisions')} zderzeń. {effect('growth','collisions')}",ax,
        ['Nowe satelity','Wprowadzone','LEO po 10 latach','Po 25 latach','Po 100 latach','Zderzenia','Nowe odłamki','G2+'],
        [[name,m(c,'launched',0)]+[ymean(c,y,'leo_10cm',0) for y in (10,25,100)]+[moment(c,'collisions'),m(c,'generated',0),m(c,'g2plus')] for c,name in zip(launches,['Brak','1500 rocznie','3000 rocznie'])],
        'Nowe obiekty są losowane z katalogu sterowalnych satelitów LEO. Losowe położenia węzłów i fazy pomijają skoordynowane płaszczyzny, separację i prawdziwe harmonogramy. Wynik dotyczy hipotetycznego wzrostu populacji.')
    publish(out,sections,n,qa,benchmark)


def publish(out,sections,n,qa,benchmark):
    def row(items,th=False):
        tag = 'th' if th else 'td'
        return '<tr>'+''.join(f'<{tag}>'+escape(str(x))+f'</{tag}>' for x in items)+'</tr>'
    count = qa['events_including_initial']-3*n
    parts=[]
    heading='Dziewięć badań środowiska orbitalnego'
    intro=(f"W każdym z 17 wariantów wykonano {n} przebiegów po 100 lat. "
           "Porównania pokazują skutki zmiany założeń. Różnice względem dwóch historycznych chmur podano w badaniu 3; "
           "dlatego dokładna liczba przyszłych zderzeń pozostaje niepewna.")
    method=(f"Wszystkie serie stulecia zaczynają się 600 s po epoce katalogu z 30 grudnia 2026 r. o 21:34:34 UTC. "
            f"Wykorzystano {fmt(qa['gp_rows'],0)} unikalnych obiektów GP. Wyniki porównujemy parami dla tych samych ziaren od 1 do {n}. "
            "Znak ± oznacza odchylenie standardowe między przebiegami. W nawiasach kwadratowych podano orientacyjne 95% przedziały t dla średnich różnic w parach. "
            "Nie uwzględniają błędu modelu ani wielu porównań. Kolizje i odłamki liczymy narastająco na wszystkich orbitach. Pomijamy wymuszone zdarzenia w liczbie zderzeń. "
            "W tabelach populacji LEO liczymy obiekty o średnicy zastępczej ≥10 cm i średniej wysokości do 2000 km. G2+ to zdarzenia z udziałem produktu wcześniejszej kolizji, G3+ wymaga kolejnej generacji.")
    groups = json.loads((out/'manifest.json').read_text(encoding='utf-8')).get('source_groups', [])
    if len(groups)>1:
        method += (' Korekta klasyfikacji rodziców RB/SC: ponownie obliczono warianty z wymuszoną '
                   'kolizją oraz izolowaną chmurę. Warianty bez wymuszonej kolizji zachowano '
                   'z poprzedniej wersji, ponieważ nie wykonują zmienionej funkcji. '
                   'Oryginalne skróty i tryby obliczeń znajdują się w source_groups w manifest.json.')
        if len({g['fast'] for g in groups})>1:
            method += (' Użyto obu implementacji (Python i C++); zgodność sprawdzono w krótkim '
                       'teście, lecz nie gwarantuje ona identyczności stuletnich realizacji.')
    scenario = qa.get('scenario', 'catalogue_full_remnants')
    if scenario != 'catalogue_full_remnants':
        label = scenario.rsplit('_', 1)[-1].upper()
        heading += f' ({label})'
        method += f' Wariant {label}: ustawienia w scenariuszu {scenario}.json.'
        if label == 'V3':
            method += (' Limit prędkości dla każdego fragmentu, atmosfera obracająca się z Ziemią, aktywność '
                       'geomagnetyczna Ap i A/M katalogu dopasowane ponownie do tej atmosfery.')
    md=['# '+heading,intro,'## Jak czytać wyniki',method]
    for i,s in enumerate(sections,1):
        title=escape(s['title'])
        parts.append(f"""<article id="b{i}"><div class="num">BADANIE {i:02} / 09</div>
<h2>{title}</h2><h3>{s['q']}</h3><p>{s['a']}</p><figure role="img" aria-label="{title}">{s['fig']}</figure>
<div class="data"><table><thead>{row(s['head'],True)}</thead><tbody>{''.join(row(r) for r in s['rows'])}</tbody></table></div>
<p class="note">{s['notes']}</p><a class="top" href="#spis">↑ Spis badań</a></article>""")
        md.extend([f"## {i}. {s['title']}",'**'+s['q']+'**',s['a'],f"![{s['title']}]({s['file']})",
            '| '+' | '.join(s['head'])+' |\n|'+'---|'*len(s['head'])+'\n'+
            '\n'.join('| '+' | '.join(map(str,r))+' |' for r in s['rows']),s['notes']])
    test=benchmark['one_year']
    runs=load(out,'runs.csv')
    conflicts=sum(int(r['conflicts']) for r in runs)
    high_intensity=sum(int(r['saturated']) for r in runs)
    audit=(f"Sprawdzono bilans liczby obiektów w {fmt(qa['snapshots'],0)} zapisach rocznych. "
           f"Przeanalizowano {fmt(count,0)} zdarzeń losowych i {3*n} wymuszonych. "
           f"Liczba zdarzeń z podniesionym progiem fragmentacji wynosi {qa['cutoff_increased']}. "
           f"Odrzucone losowania z powodu wykorzystania jednego obiektu w dwóch zdarzeniach w tej samej próbce to {conflicts}. "
           f"Liczba par z intensywnością co najmniej 1 w kroku wynosi {high_intensity}. Użyto ograniczonego prawdopodobieństwa Poissona. "
           f"Porównanie rocznego przebiegu w Pythonie i z akceleratorem dla ziarna 1 dało ten sam zbiór {fmt(test['alive'],0)} obiektów na końcu. "
           f"Największa różnica czasów wejścia w atmosferę wyniosła {fmt(test['max_decay_error_s']*1e6)} µs. "
           "Zgodność implementacji i zachowanie bilansów nie usuwają błędu względem obserwacji.")
    arc=qa.get('arc_check',{})
    if 'parents' in arc:
        hosts=arc['parents']
        all_n=sum(group['alive_model'] for group in hosts.values())
        better=sum(group['better_linear'] for group in hosts.values())
        audit+=(f" W dodatkowym teście badania 3 porównano półoś wielką po {fmt(arc['days'])} dniach dla {all_n} "
                f"odłamków widocznych w obu katalogach. Model oporu z parametrami oszacowanymi z wcześniejszych TLE "
                f"miał mniejszy błąd od liniowej ekstrapolacji zmiany półosi dla {better} obiektów.")
        for name,group in hosts.items():
            audit+=(f" Dla {name} mediana błędu bezwzględnego wyniosła {fmt(group['medae_m'],0)} m "
                    f"w modelu i {fmt(group['linear_medae_m'],0)} m przy ekstrapolacji, a średnia odpowiednio "
                    f"{fmt(group['mae_m'],0)} i {fmt(group['linear_mae_m'],0)} m.")
        if any(group['mae_m']>group['linear_mae_m'] for group in hosts.values()):
            audit+=" W co najmniej jednej chmurze średni błąd modelu jest większy niż przy ekstrapolacji."
        audit+=" Test dotyczy obiektów nadal katalogowanych, nie samego procesu fragmentacji."
    src=[('NASA ODQN 17(1), s. 5 · styczeń 2013','https://www.orbitaldebris.jsc.nasa.gov/quarterly-news/pdfs/odqnv17i1.pdf'),
         ('NASA ODQN 20(1–2), s. 6 · dane ze stycznia 2016','https://www.orbitaldebris.jsc.nasa.gov/quarterly-news/pdfs/odqnv20i1-2.pdf'),
         ('CelesTrak · historyczna aktywność słoneczna','https://celestrak.org/SpaceData/SW-All.csv'),
         ('NASA MSFC · scenariusze F10.7','https://www.nasa.gov/solar-cycle-progression-and-forecast/')]
    md.extend(['## Kontrola wyników',audit,'## Źródła','\n'.join(f'- [{name}]({link})' for name,link in src)])
    (out/'WYNIKI.md').write_text('\n\n'.join(md)+'\n',encoding='utf-8')
    nav=''.join(f'<a href="#b{i}"><b>{i:02}</b> {s["title"]}</a>' for i,s in enumerate(sections,1))
    css="""
    *{box-sizing:border-box}html{scroll-padding-top:18px}body{margin:0;color:#16364b;background:#eef3f6;font:16px/1.53 system-ui,sans-serif;font-variant-numeric:tabular-nums}
    main,.wrap{max-width:1070px;margin:auto;padding:0 24px}header{background:#0b283e;color:#f6fafb;border-top:5px solid #45c8b3}
    header .wrap{padding-top:44px;padding-bottom:38px}h1,h2{letter-spacing:-.035em;line-height:1.13;margin:10px 0 16px}
    h1{font-size:clamp(34px,4.7vw,53px);max-width:810px}h2{font-size:clamp(26px,3vw,34px)}
    h3{margin:0;font-size:18px;line-height:1.3}p{max-width:92ch;margin:12px 0}
    header p{color:#d5e7ee;max-width:78ch;font-size:17px}header small,.num{font-size:12px;font-weight:700;letter-spacing:.14em;color:#08776c}header small{color:#7ee5d5}
    nav{display:grid;grid-template-columns:repeat(3,1fr);gap:1px;background:#d9e3ea;border:1px solid #d9e3ea;border-radius:12px;overflow:hidden;margin:26px 0 18px}
    nav a{padding:14px 12px;display:flex;align-items:center;gap:12px;background:white;text-decoration:none;color:#183748;font-size:14px;font-weight:600}
    nav b{color:#08776c;font-size:12px}nav a:hover,nav a:focus-visible{background:#dff4ef}
    article,aside{margin:22px 0;background:white;border-radius:14px;padding:32px;border:1px solid #dce5eb}
    a{color:#036c63}a.top{font-size:13px;font-weight:600}figure{margin:24px 0 16px;overflow:auto}svg{display:block;width:100%;height:auto;min-width:560px}
    figure svg text{font-family:DejaVu Sans,Arial,sans-serif!important}
    table{border-collapse:collapse;font-size:13px;width:100%;text-align:right}td,th{padding:10px 9px;border-bottom:1px solid #dee7ec}
    td{white-space:nowrap}th{background:#edf4f6;vertical-align:bottom}td:first-child,th:first-child{text-align:left;font-weight:600}
    .data{overflow:auto}.note,aside{color:#405c6e;font-size:14px}p.note{padding:13px 15px;border-left:3px solid #188c7d;background:#f1f8f7;max-width:none}
    details{font-size:14px}summary{cursor:pointer;font-weight:650}footer{margin:25px 0 55px;font-size:14px}
    @media(max-width:720px){main,.wrap{padding:0 12px}article,aside{padding:18px 14px}nav{grid-template-columns:1fr}nav a{padding:8px 12px}header .wrap{padding:24px 18px}figure{margin:12px 0}table{font-size:12px}body{font-size:15px}}
    @page{size:A4;margin:14mm}
    @media print{body{font-size:11pt;background:white}main,.wrap{padding:0}header{background:white;color:#142d44}header p,header small{color:#142d44}a.top{display:none}nav a{padding:8px}article{break-before:page;border:0;padding:0;margin:0}aside{padding:0;border:0}figure, .data{overflow:visible}figure svg{width:100%;min-width:0}table{font-size:8pt}td,th{white-space:normal;padding:5px}h2{font-size:20pt}p.note{font-size:10pt}footer{break-inside:avoid}details{display:none}}
    """
    html=f"""<!doctype html><html lang="pl"><head><meta charset="utf-8"><meta name="viewport" content="width=device-width, initial-scale=1">
<title>{heading}</title><style>{css}</style></head><body>
<header><div class="wrap"><small>SYNDROM KESSLERA　 /　 KATALOG GP　 /　 100 LAT</small>
<h1>{heading}</h1><p>{intro}</p></div></header>
<main><nav id="spis" aria-label="Spis badań">{nav}</nav><aside><h3>Jak czytać liczby</h3><p>{method}</p>
<details><summary>Założenia i granice wiarygodności</summary>
<p>W scenariuszu odniesienia pozostały czas misji na LEO jest losowy od zera do 7 lat. Prawdopodobieństwo awarii wynosi 1% rocznie.
90% sprawnych satelitów po misji jest od razu usuwanych. Unikanie zmniejsza intensywność o 90% przy jednym i o 99,9% przy dwóch sterowalnych obiektach. Są to założenia scenariuszy.</p>
<p>Na trajektorie wpływają przybliżony opór, masy, przekroje, rozkłady prędkości i wynikające z nich czasy życia. Próbkowanie sześć razy w roku służy analizie statystycznej. Model pomija m.in. eksplozje i śledzenie nowych odłamków mniejszych niż 10 cm.</p></details></aside>
{''.join(parts)}<footer><h3>Kontrola obliczeń</h3><p>{audit}</p><h3>Źródła</h3>
<ul>{''.join(f'<li><a href="{link}">{name}</a></li>' for name,link in src)}</ul></footer></main></body></html>"""
    (out/'BADANIA.html').write_text(html,encoding='utf-8')


if __name__=='__main__':
    import sys
    render(Path(sys.argv[1] if len(sys.argv)>1 else 'results/nine'))
