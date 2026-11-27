"""Plot audited population habitats and candidate functions from archived results.

Structural adaptation: use existing network edges, population IDs and local node
coordinates; rejoin reviewed sampling-substrate labels by accession.
No gene-flow inference or statistical model is rerun.
"""
from pathlib import Path
import csv
import hashlib
import json
import os
import sys
from collections import Counter

ROOT = Path(__file__).resolve().parent
PROJECT = ROOT.parents[1]
DEPENDENCIES = PROJECT / '05_Archive/04_Local_python_dependencies/python_packages'
sys.path.insert(0, str(DEPENDENCIES))
os.environ.setdefault('MPLCONFIGDIR', str(ROOT / '.mplconfig'))
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.colors import LinearSegmentedColormap, Normalize
from matplotlib.patches import Rectangle
from matplotlib.lines import Line2D
from matplotlib.transforms import offset_copy
import numpy as np
from audit_panel_alignment import require_matplotlib_panel_alignment

plt.rcParams.update({
    'font.family': 'sans-serif', 'font.sans-serif': ['Arial', 'DejaVu Sans'],
    'font.size': 7, 'axes.labelsize': 7, 'xtick.labelsize': 6.5,
    'ytick.labelsize': 7, 'legend.fontsize': 6.5, 'pdf.fonttype': 42,
    'svg.fonttype': 'none', 'axes.spines.top': False,
    'axes.spines.right': False, 'savefig.facecolor': 'white',
})

NETWORK = ROOT.parent / 'PopCOGenT_网络与聚类树_20261020/plot_data'
SOURCES = {
    'matrix': ROOT.parent / '全113株功能机制核验_20261020/results/manuscript_matrix113.tsv',
    'habitat': ROOT.parent / '海冰来源上游核验_20261022/113株海冰标签核验映射_未重跑模型.tsv',
    'edges': NETWORK / 'edge_key_57.tsv',
    'positions': NETWORK / 'network_local_positions.tsv',
    'node_ids': NETWORK / 'node_key_113.tsv',
}
TEXT = '#23313B'
MUTED = '#62717C'
GRID = '#E4E9EC'
SEA = '#3486AE'
NON = '#D5DCE1'
EDGE = '#9AA5AC'
GENERA = ['Cognaticolwellia', 'Colwellia_A', 'Pseudocolwellia', 'Colwellia']
GCOL = {'Cognaticolwellia': '#286B85', 'Colwellia_A': '#6C55A0',
        'Pseudocolwellia': '#6C873B', 'Colwellia': '#B76045'}
CMAP = LinearSegmentedColormap.from_list('Candidate_carriage', ['#F1F4F5', '#9CCFC8', '#14695E'])


def read_tsv(path):
    with path.open(encoding='utf-8-sig', newline='') as handle:
        return list(csv.DictReader(handle, delimiter='\t'))


def write_tsv(path, rows):
    with path.open('w', encoding='utf-8', newline='') as handle:
        writer = csv.DictWriter(handle, fieldnames=list(rows[0]), delimiter='\t')
        writer.writeheader()
        writer.writerows(rows)


matrix = read_tsv(SOURCES['matrix'])
habitat_rows = read_tsv(SOURCES['habitat'])
assert len(matrix) == len(habitat_rows) == 113
assert len({r['accession'] for r in matrix}) == 113
habitats = {r['accession']: r for r in habitat_rows}
assert len(habitats) == 113 and set(habitats) == {r['accession'] for r in matrix}
node_ids = {r['accession']: r['plot_id'] for r in read_tsv(SOURCES['node_ids'])}
nodes = []
for row in matrix:
    reviewed = habitats[row['accession']]
    assert reviewed['genus'] == row['genus']
    for field in ['IBP_direct_PF11999', 'cyanophycin_pair']:
        assert int(row[field]) == int(reviewed[field])
    nodes.append({
        'accession': row['accession'], 'node_id': node_ids[row['accession']],
        'population': row['display_population'], 'genus': row['genus'],
        'population_size': int(row['population_size']),
        'habitat': reviewed['sea_ice_contrast_reviewed'],
        'IBP': int(row['IBP_direct_PF11999']),
        'cyanophycin': int(row['cyanophycin_pair']),
    })
assert Counter(n['habitat'] for n in nodes) == {'sea_ice': 26, 'non_sea_ice': 87}
assert sum(n['IBP'] for n in nodes) == 25
assert sum(n['cyanophycin'] for n in nodes) == 34
included = [n for n in nodes if n['population_size'] > 1]
singletons = [n for n in nodes if n['population_size'] == 1]
assert len(included) == 42 and len(singletons) == 71
lookup = {n['accession']: n for n in included}
populations = sorted({n['population'] for n in included})
assert populations == [f'P{i:02d}' for i in range(1, 15)]
summary = []
for population in populations:
    members = [n for n in included if n['population'] == population]
    genera = {n['genus'] for n in members}
    assert len(genera) == 1
    size = len(members)
    assert all(n['population_size'] == size for n in members)
    sea = sum(n['habitat'] == 'sea_ice' for n in members)
    ibp, cph = sum(n['IBP'] for n in members), sum(n['cyanophycin'] for n in members)
    summary.append({'population': population, 'n': size, 'genus': genera.pop(),
                    'sea_ice': sea, 'non_sea_ice': size-sea,
                    'IBP_positive': ibp, 'IBP_fraction': ibp/size,
                    'cyanophycin_positive': cph, 'cyanophycin_fraction': cph/size})
assert sum(r['sea_ice'] for r in summary) == 14
assert sum(r['non_sea_ice'] for r in summary) == 28
expected = [(3,3,3,3),(4,0,1,4),(4,2,0,0),(2,0,0,0),(2,0,2,0),
            (7,7,7,7),(2,1,0,0),(5,0,0,0),(2,0,0,0),(2,1,0,2),
            (2,0,0,0),(2,0,0,0),(3,0,0,0),(2,0,0,0)]
assert [(r['n'],r['sea_ice'],r['IBP_positive'],r['cyanophycin_positive']) for r in summary] == expected
edges = read_tsv(SOURCES['edges'])
assert len(edges) == 57
assert len({tuple(sorted([e['source'],e['target']])) for e in edges}) == 57
for e in edges:
    a,b = lookup[e['source']],lookup[e['target']]
    assert a['accession'] != b['accession']
    assert a['population'] == b['population'] == e['population']
    assert a['genus'] == b['genus']
positions = {r['accession']: r for r in read_tsv(SOURCES['positions'])}
assert set(positions) == set(lookup)
write_tsv(ROOT/'population_summary14.tsv', summary)
write_tsv(ROOT/'genome_source_data113.tsv', nodes)
write_tsv(ROOT/'network_edges57.tsv', edges)
write_tsv(ROOT/'source_manifest.tsv', [
    {'source':key,'path':str(path),'sha256':hashlib.sha256(path.read_bytes()).hexdigest()}
    for key,path in SOURCES.items()])


def panel_header(ax, label, title):
    trans = offset_copy(ax.transAxes, fig=ax.figure, x=0, y=16, units='points')
    ax.text(0, 1, label, transform=trans, fontsize=10, fontweight='bold',
            ha='left', va='bottom', color=TEXT)
    trans_title = offset_copy(trans, fig=ax.figure, x=13, y=0, units='points')
    ax.text(0, 1, title, transform=trans_title, fontsize=8.3, fontweight='bold',
            ha='left', va='bottom', color=TEXT)


def build_main():
    fig = plt.figure(figsize=(183/25.4,154/25.4))
    ax_net = fig.add_axes([.055,.255,.405,.605])
    ax_profile = fig.add_axes([.535,.255,.415,.605])
    fig.text(.055,.966,'Gene-flow populations, habitat composition and candidate functions',
             fontsize=10.5,fontweight='bold',color=TEXT)
    fig.text(.055,.935,'14 multi-member populations  |  42 genomes  |  57 retained links',
             fontsize=7.3,color=MUTED)
    panel_header(ax_net,'a','Recent gene-flow connections')
    panel_header(ax_profile,'b','Habitat and functional profiles')
    ax_net.set(xlim=(0,1),ylim=(0,1)); ax_net.axis('off')
    # Fixed graphical containers: component separation is not genetic distance.
    boxes = [('Cognaticolwellia',0,.53,.465,.47),
             ('Colwellia_A',.535,.53,.465,.47),
             ('Pseudocolwellia',0,0,.465,.47),
             ('Colwellia',.535,0,.465,.47)]
    centers = {}
    for genus,x,y,w,h in boxes:
        ax_net.add_patch(Rectangle((x,y),w,h,facecolor='#F7F9FA',edgecolor='none',zorder=0))
        ax_net.text(x+.025,y+h-.035,genus,fontsize=7.1,color=GCOL[genus],
                    fontstyle='italic' if genus!='Colwellia_A' else 'normal',va='top')
        ps = [r['population'] for r in summary if r['genus']==genus]
        if len(ps)==5:
            offsets = [(.13,.325),(.335,.325),(.13,.19),(.335,.19),(.13,.065)]
            for p,(dx,dy) in zip(ps,offsets): centers[p]=(x+dx,y+dy,.045)
        else:
            for p,dy in zip(ps,[.30,.11]): centers[p]=(x+w/2,y+dy,.078)
    # Keep each local graph isotropic in physical space even in a tall panel.
    fig.canvas.draw()
    rect = ax_net.get_window_extent()
    aspect_correction = rect.width / rect.height
    plotted = {}
    for n in included:
        cx,cy,radius=centers[n['population']]
        pos=positions[n['accession']]
        plotted[n['accession']]=(cx+radius*float(pos['x']),cy+radius*float(pos['y'])*aspect_correction)
    for e in edges:
        a,b=plotted[e['source']],plotted[e['target']]
        ax_net.plot([a[0],b[0]],[a[1],b[1]],lw=.75,color=EDGE,zorder=1)
    for n in included:
        x,y=plotted[n['accession']]
        if n['habitat']=='sea_ice':
            ax_net.scatter([x],[y],s=75,facecolors='white',edgecolors=SEA,linewidths=1.1,zorder=3)
        ax_net.scatter([x],[y],s=27,c=[GCOL[n['genus']]],edgecolors='white',linewidths=.45,zorder=4)
    for population,(cx,cy,radius) in centers.items():
        bottom=min(plotted[n['accession']][1] for n in included if n['population']==population)
        ax_net.text(cx,bottom-.020,population,ha='center',va='top',
                    fontsize=6.6,color=TEXT)
    # A single aligned axis makes row-to-row comparisons exact.
    row_y=np.arange(14,dtype=float)
    for boundary in [5,7,9]: row_y[boundary:]+=.32
    ymin,ymax=-1.15,row_y[-1]+1.0
    ax_profile.set_xlim(0,1)
    ax_profile.set_ylim(ymax,ymin)
    ax_profile.axis('off')
    xpos={'pop':.045,'n':.222,'bar0':.31,'bar1':.635,'ibp':.77,'cph':.94}
    bar_unit=(xpos['bar1']-xpos['bar0'])/7
    for text,x in [('Pop.',xpos['pop']),('n',xpos['n']),('Habitat',.4725),
                   ('IBP',xpos['ibp']),('Cyanophycin',xpos['cph'])]:
        ax_profile.text(x,-.82,text,ha='left' if text=='Pop.' else 'center',
                        va='center',fontsize=6.5,color=TEXT,fontweight='bold')
    for row,y in zip(summary,row_y):
        ax_profile.add_patch(Rectangle((.003,y-.36),.014,.72,
                                      facecolor=GCOL[row['genus']],edgecolor='none'))
        ax_profile.text(xpos['pop'],y,row['population'],va='center',fontsize=7.0,color=TEXT)
        ax_profile.text(xpos['n'],y,str(row['n']),ha='center',va='center',fontsize=7.0,color=MUTED)
        for tick in [0,2,4,6,7]:
            ax_profile.plot([xpos['bar0']+tick*bar_unit]*2,[y-.40,y+.40],color=GRID,lw=.4,zorder=0)
        ax_profile.barh(y,row['sea_ice']*bar_unit,left=xpos['bar0'],height=.57,
                        color=SEA,edgecolor='none',zorder=2)
        ax_profile.barh(y,row['non_sea_ice']*bar_unit,
                        left=xpos['bar0']+row['sea_ice']*bar_unit,height=.57,
                        color=NON,edgecolor='none',zorder=2)
        for key,x in [('IBP',xpos['ibp']),('cyanophycin',xpos['cph'])]:
            frac=row[key+'_fraction']; count=row[key+'_positive']
            ax_profile.add_patch(Rectangle((x-.068,y-.36),.136,.72,
                                           facecolor=CMAP(frac),edgecolor='white',lw=.5))
            ax_profile.text(x,y,f'{count}/{row["n"]}',ha='center',va='center',fontsize=6.8,
                            color='white' if frac>=.65 else TEXT)
    axis_y=row_y[-1]+.62
    for tick in [0,2,4,6,7]:
        ax_profile.text(xpos['bar0']+tick*bar_unit,axis_y,str(tick),ha='center',va='center',fontsize=6,color=MUTED)
    # Figure-level legends remain outside the data rectangles.
    fig.text(.055,.205,'One node = one genome; blue ring = sea-ice source',fontsize=6.5,color=MUTED)
    fig.text(.055,.181,'Links are retained PopCOGenT connections; line width is constant.',fontsize=6.2,color=MUTED)
    fig.text(.055,.157,'Component positions and spacing are for display only.',fontsize=6.2,color=MUTED)
    handles=[Rectangle((0,0),1,1,fc=SEA,label='Sea ice'),
             Rectangle((0,0),1,1,fc=NON,label='Non-sea ice')]
    fig.legend(handles=handles,loc='upper left',bbox_to_anchor=(.535,.216),
               ncol=2,frameon=False,handlelength=1.2,handleheight=.7,
               columnspacing=1.2,borderaxespad=0,fontsize=6.5)
    fig.text(.535,.169,'Habitat bars: genome counts',fontsize=6.3,color=MUTED)
    cax=fig.add_axes([.535,.123,.18,.017])
    cb=fig.colorbar(plt.cm.ScalarMappable(norm=Normalize(0,1),cmap=CMAP),cax=cax,orientation='horizontal')
    cb.set_ticks([0,.5,1],labels=['0','50','100%'])
    cb.ax.tick_params(labelsize=6,length=2,pad=2)
    cb.outline.set_visible(False)
    fig.text(.74,.133,'Candidate carriage',fontsize=6.3,color=MUTED,va='center')
    fig.text(.535,.078,'Cells: positive genomes / population size',fontsize=6.3,color=MUTED)
    fig.text(.055,.042,'Multi-member subset: 14 sea-ice + 28 non-sea-ice genomes. 71 singleton populations are not shown.',
             fontsize=6.4,color=MUTED)
    require_matplotlib_panel_alignment(fig,axes=[ax_net,ax_profile],panel_ids=['a','b'],
        row_groups=[['a','b']],column_groups=[],exclude_axes=[cax],
        require_panel_labels=True,strict=True,
        json_out=ROOT/'population_network_profiles.alignment.json')
    return fig


def build_genome_detail():
    """Complement population aggregates with all 42 individual genomes."""
    ordered=[]
    for population in populations:
        ordered.extend(sorted([n for n in included if n['population']==population],key=lambda n:n['node_id']))
    fig=plt.figure(figsize=(120/25.4,238/25.4))
    ax=fig.add_axes([.055,.075,.90,.84]);ax.axis('off')
    yy=np.arange(42,dtype=float)
    for i in range(1,len(ordered)):
        if ordered[i]['population']!=ordered[i-1]['population']: yy[i:]+=.30
    ax.set(xlim=(0,1),ylim=(yy[-1]+1.0,-1.8))
    fig.text(.055,.965,'Individual genomes within PopCOGenT populations',fontsize=9.2,weight='bold',color=TEXT)
    fig.text(.055,.94,'42 genomes; reviewed sampling substrate and candidate presence',fontsize=6.7,color=MUTED)
    for x,label in [(.035,'Population'),(.21,'Assembly accession'),(.67,'Sea ice'),(.80,'IBP'),(.93,'Cyanophycin')]:
        ax.text(x,-1.1,label,ha='left' if x<.6 else 'center',fontsize=6.5,fontweight='bold',color=TEXT)
    previous=None
    for n,y in zip(ordered,yy):
        ax.add_patch(Rectangle((0,y-.36),.012,.72,fc=GCOL[n['genus']],ec='none'))
        if n['population']!=previous: ax.text(.035,y,n['population'],va='center',fontsize=6.4,color=TEXT)
        ax.text(.21,y,n['accession'],va='center',fontsize=6.4,color=TEXT)
        for x,present,positive_color in [(.67,n['habitat']=='sea_ice',SEA),(.80,n['IBP'],CMAP(1.)),(.93,n['cyanophycin'],CMAP(1.))]:
            ax.add_patch(Rectangle((x-.035,y-.36),.07,.72,fc=positive_color if present else '#EFF2F4',ec='white',lw=.3))
        previous=n['population']
    fig.text(.055,.039,'Blue: sea-ice source. Green: candidate present. Pale gray: non-sea-ice source / absent.',fontsize=6.1,color=MUTED)
    return fig


for name,builder in [('population_network_profiles',build_main),('population_genome_detail42',build_genome_detail)]:
    figure=builder()
    figure.savefig(ROOT/f'{name}.pdf',facecolor='white')
    figure.savefig(ROOT/f'{name}.svg',facecolor='white')
    figure.savefig(ROOT/f'{name}.png',dpi=300,facecolor='white')
    plt.close(figure)

audit={'date':'2026-10-22','genomes_total':113,'multi_member_populations':14,
       'multi_member_genomes':42,'singleton_genomes_not_shown':71,'retained_edges':57,
       'multi_member_habitat':{'sea_ice':14,'non_sea_ice':28},
       'all_genomes_habitat':{'sea_ice':26,'non_sea_ice':87},
       'IBP_definition':'PF11999 direct domain support, GA and >=60% model coverage',
       'cyanophycin_definition':'Selected cphA + cyanophycinase pair',
       'edge_width':'constant; depicts connectivity only',
       'layout':'Archived within-population coordinates; genus panels and between-component spacing are graphical only',
       'uncertainty':'Descriptive finite-sample counts and fractions; no confidence intervals or significance tests',
       'exclusions':'Main and individual-genome figures show all 42 members of multi-member populations; all 71 singletons remain in source data',
       'backend':'Python/matplotlib','model_refitting':False,'data_checks':'PASS'}
(ROOT/'data_checks.json').write_text(json.dumps(audit,indent=2,ensure_ascii=False),encoding='utf-8')
print(json.dumps(audit,ensure_ascii=False))
