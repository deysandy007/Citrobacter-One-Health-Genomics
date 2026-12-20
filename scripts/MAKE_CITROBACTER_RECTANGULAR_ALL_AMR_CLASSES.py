#!/usr/bin/env python3
"""Publication-style Citrobacter rectangular phylogram with all AMR classes and host/country metadata."""
from pathlib import Path
from collections import Counter, defaultdict
import colorsys
import hashlib
import re
import numpy as np
import pandas as pd
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.collections import LineCollection
from matplotlib.colors import to_rgba, to_hex, Normalize
from Bio import Phylo

ROOT = (Path.home() / 'Desktop' / 'Citrobacter_NCBI')
TREE = ROOT/'05_PHYLOGENY/Citrobacter_2129_FINAL_TREE.nwk'
MASTER = ROOT/'07_FINAL_INTEGRATED_MASTER/Citrobacter_FINAL_ONE_HEALTH_GENOMIC_MASTER.xlsx'
OUT = ROOT/'08_FINAL_TREE_ALL_METADATA/RECTANGULAR_ALL_AMR_CLASSES'
OUT.mkdir(parents=True, exist_ok=True)
JPG = OUT/'Citrobacter_2129_RECTANGULAR_ALL_AMR_CLASSES_600DPI.jpg'
XLSX = OUT/'Citrobacter_RECTANGULAR_ALL_AMR_CLASSES_SOURCE_DATA.xlsx'
N_EXPECTED = 2129
NA = '#E7E7E7'
ABSENT = '#F4F4F4'
NEUTRAL = '#80858D'
SOURCE_COLORS={'Human':'#E69F00','Animal':'#56B4E9','Environment':'#009E73','Food':'#CC79A7'}
CONTINUOUS={'Collection_Year':'viridis','GC_Percent':'YlGnBu','Genome_Length':'cividis','AMR_Hit_Count':'OrRd','AMR_Class_Count':'YlOrRd','PADLOC_Defense_Gene_Hits':'PuBu','PADLOC_Defense_System_Count':'PuBuGn','PADLOC_System_Type_Count':'BuPu','Plasmid_Replicon_Hits':'YlOrBr'}
BINARY={'IncF':'#D55E00','IncHI':'#0072B2','IncX':'#009E73','IncN':'#CC79A7','Col':'#7F3C8D'}

def text(v):
    if pd.isna(v):return ''
    s=str(v).strip()
    return '' if s.lower() in ('nan','none','null','na','not collected','not provided','missing','unknown','') else s

def first_column(frame,names, label):
    for n in names:
        if n in frame.columns:return n
    raise ValueError(f'Cannot locate {label}. Tried {names}')

def accession(s):
    m=re.search(r'GC[AF]_\d+\.\d+', str(s))
    if not m:raise ValueError(f'Tree tip without GCA/GCF accession: {s}')
    return m.group()

def deterministic_color(name,saturation=0.63,value=0.83):
    h=int(hashlib.sha256(name.encode()).hexdigest()[:12],16)/float(0xffffffffffff)
    r,g,b=colorsys.hsv_to_rgb(h,saturation,value)
    return to_hex((r,g,b))

def normalize_host(v):
    s=text(v)
    if not s:return 'Unknown'
    # Preserve host as reported, except whitespace and case-insensitive grouping.
    return re.sub(r'\s+',' ',s)

def normalize_country(v):
    s=text(v)
    return {'Czech Republic':'Czechia','USA':'United States','United States of America':'United States',
            'UK':'United Kingdom','Republic of Korea':'South Korea'}.get(s,s) if s else 'Unknown'

print('Loading workbook...',flush=True)
master=pd.read_excel(MASTER,sheet_name='FINAL_INTEGRATED_MASTER',dtype=str,keep_default_na=False)
amr=pd.read_excel(MASTER,sheet_name='AMRFINDER_ALL_DETECTIONS',dtype=str,keep_default_na=False)
if len(master)!=N_EXPECTED or master['Assembly_Accession'].nunique()!=N_EXPECTED:raise ValueError('Master genome count/accessions mismatch')
print('Loading tree...',flush=True)
tree=Phylo.read(str(TREE),'newick')
tips=tree.get_terminals()
ids=[accession(t.name) for t in tips]
if len(tips)!=N_EXPECTED or len(set(ids))!=N_EXPECTED:raise ValueError('Unexpected or nonunique tree tip accessions')
if set(ids)!=set(master['Assembly_Accession']):raise ValueError('Tree and master assembly identifiers differ')
master=master.set_index('Assembly_Accession').loc[ids].reset_index()

# Preserve genuine raw host and country, while using harmonized values for color encoding.
host_col=first_column(master,['Host','Final_Host','host','host_scientific_name','Host_Name'],'host metadata')
country_col=first_column(master,['Final_Country','Country','country','geo_loc_name'],'country metadata')
source_col=first_column(master,['Final_One_Health_Source','One_Health_Source'],'One Health source')
species_col=first_column(master,['Species','Final_Species'],'species')
master['Tree_Host_Raw']=master[host_col].map(lambda x: str(x))
master['Tree_Country_Raw']=master[country_col].map(lambda x: str(x))
master['Tree_Host']=master[host_col].map(normalize_host)
master['Tree_Country']=master[country_col].map(normalize_country)
master['Tree_Species']=master[species_col].map(lambda s: text(s) or 'Unknown')
master['Tree_Source']=master[source_col].map(lambda s: text(s) or 'Unknown')
master['Tree_Collection_Year']=pd.to_numeric(master.get('Final_Collection_Year'),errors='coerce')
master['Tree_GC_Percent']=pd.to_numeric(master.get('GC_Percent'),errors='coerce')
master['Tree_Genome_Length']=pd.to_numeric(master.get('Genome_Length'),errors='coerce')
for c in ['AMR_Hit_Count','AMR_Class_Count','PADLOC_Defense_Gene_Hits','PADLOC_Defense_System_Count','PADLOC_System_Type_Count','Plasmid_Replicon_Hits']:
    if c not in master:raise ValueError(f'Missing genomic column {c}')
    master[c]=pd.to_numeric(master[c],errors='coerce')

# AMRFinderPlus v4.2.7: Type == AMR, Class holds the class.
for col in ('Assembly_Accession','Type','Class'):
    if col not in amr:raise ValueError(f'AMRFinderPlus detail missing {col}')
amr_only=amr.loc[amr['Type'].str.upper().str.strip().eq('AMR'),['Assembly_Accession','Class']].copy()
amr_only['Class']=amr_only['Class'].map(text)
# Class labels are kept verbatim rather than conflating distinct categories.
amr_only=amr_only.loc[amr_only['Class'].ne('')]
class_counts=amr_only.groupby('Class')['Assembly_Accession'].nunique().sort_values(ascending=False)
classes=list(class_counts.index)
if not classes:raise ValueError('No AMR classes detected')
print(f'AMR classes detected: {len(classes)}',flush=True)
for name in classes:print('  ',name,int(class_counts[name]),flush=True)
class_members=amr_only.groupby('Class')['Assembly_Accession'].agg(set).to_dict()
for k,c in enumerate(classes,1):
    master[f'AMR_CLASS_{k:02d}']=master['Assembly_Accession'].isin(class_members[c]).astype(int)

# Replicon family classes use individual names from integrated master.
if 'Plasmid_Replicon_Names' not in master:raise ValueError('Missing replicon list')
for family in BINARY:
    master[f'REPLICON_{family}']=master['Plasmid_Replicon_Names'].map(
        lambda x:int(any(re.match('^'+re.escape(family),n.strip(),re.I) for n in str(x).split(';'))))

spec_vals=sorted(master['Tree_Species'].unique())
host_vals=sorted(master['Tree_Host'].unique())
country_vals=sorted(master['Tree_Country'].unique())
sp_colors={s:deterministic_color('species:'+s,0.75,0.75) for s in spec_vals}
host_colors={s:deterministic_color('host:'+s,0.65,0.82) for s in host_vals}
country_colors={s:deterministic_color('country:'+s,0.68,0.77) for s in country_vals}
for colors in (sp_colors,host_colors,country_colors):colors['Unknown']=NA

TRACKS=[('Tree_Species','Species','category','species'),('Tree_Source','One Health source','category','source'),
 ('Tree_Host','Host (NCBI)','category','host'),('Tree_Country','Country','category','country'),
 ('Tree_Collection_Year','Collection year','continuous','Collection_Year'),
 ('Tree_GC_Percent','GC (%)','continuous','GC_Percent'),('Tree_Genome_Length','Genome size (bp)','continuous','Genome_Length'),
 ('AMR_Hit_Count','AMR hits','continuous','AMR_Hit_Count'),('AMR_Class_Count','AMR class count','continuous','AMR_Class_Count')]
for k,c in enumerate(classes,1):TRACKS.append((f'AMR_CLASS_{k:02d}',f'AMR: {c}','amrclass',c))
TRACKS.extend([
 ('PADLOC_Defense_Gene_Hits','PADLOC gene hits','continuous','PADLOC_Defense_Gene_Hits'),
 ('PADLOC_Defense_System_Count','PADLOC systems','continuous','PADLOC_Defense_System_Count'),
 ('PADLOC_System_Type_Count','PADLOC type diversity','continuous','PADLOC_System_Type_Count'),
 ('Plasmid_Replicon_Hits','Replicon hits','continuous','Plasmid_Replicon_Hits')])
for fam in BINARY:TRACKS.append((f'REPLICON_{fam}',f'Replicon: {fam}','binary',fam))

scales={}
for col,label,kind,key in TRACKS:
    if kind=='continuous':
        vals=pd.to_numeric(master[col],errors='coerce')
        vmin=vals.min();vmax=vals.max()
        scales[col]=(float(vmin),float(vmax),plt.get_cmap(CONTINUOUS[key])) if pd.notna(vmin) else None
amr_class_colors={c:deterministic_color('amrclass:'+c,0.76,0.80) for c in classes}

def color(col,kind,key,value):
    if kind=='category':
        return ({'species':sp_colors,'source':SOURCE_COLORS,'host':host_colors,'country':country_colors}[key]).get(str(value),NA)
    if pd.isna(value):return NA
    if kind=='amrclass':return amr_class_colors[key] if int(value)>0 else ABSENT
    if kind=='binary':return BINARY[key] if int(value)>0 else ABSENT
    setting=scales[col]
    if setting is None:return NA
    low,high,cmap=setting
    p=(float(value)-low)/(high-low) if high>low else 0.5
    return cmap(max(0,min(1,p)))

# Assign species colors only to clades entirely composed of one species.
sp_of={tip:master.iloc[i]['Tree_Species'] for i,tip in enumerate(tips)}
monos={}
for node in tree.find_clades(order='postorder'):
    if node.is_terminal():monos[node]=sp_of[node]
    else:
        s={monos[c] for c in node.clades}
        monos[node]=next(iter(s)) if len(s)==1 else None

def clade_color(node):return sp_colors.get(monos[node],NEUTRAL) if monos[node] else NEUTRAL

depths=tree.depths()
maxdepth=max(depths[t] for t in tips)
if maxdepth<=0:raise ValueError('No positive branch distances')
n=len(tips)
ys={t:n-i-0.5 for i,t in enumerate(tips)}
for node in tree.get_nonterminals(order='postorder'):
    ys[node]=sum(ys[c] for c in node.clades)/len(node.clades)
segments=defaultdict(list)
for parent in tree.find_clades(order='preorder'):
    px=depths[parent]/maxdepth
    if parent.clades:
        cy=[ys[c] for c in parent.clades]
        segments[clade_color(parent)].append(((px,min(cy)),(px,max(cy))))
        for ch in parent.clades:
            segments[clade_color(ch)].append(((px,ys[ch]),(depths[ch]/maxdepth,ys[ch])))

# Avoid pixel explosion; 600 DPI, 24x16 inches = 14400x9600.
fig=plt.figure(figsize=(24,16),facecolor='white')
tree_ax=fig.add_axes([0.035,0.095,0.275,0.80])
heat_ax=fig.add_axes([0.316,0.095,0.390,0.80])
leg_ax=fig.add_axes([0.725,0.065,0.260,0.87]);leg_ax.set_axis_off()
for hexcolor,line in segments.items():
    tree_ax.add_collection(LineCollection(line,colors=hexcolor,linewidths=0.34,rasterized=True))
tree_ax.set_xlim(-0.012,1.01);tree_ax.set_ylim(0,n);tree_ax.set_yticks([])
tree_ax.tick_params(axis='x',labelsize=7)
tree_ax.set_xlabel('Relative Mash/FastME branch length',fontsize=9)
for side in ['top','right','left']:tree_ax.spines[side].set_visible(False)
tree_ax.set_title('Citrobacter genomic-distance tree',fontsize=12,fontweight='bold',pad=12)

print('Rendering metadata heatmap...',flush=True)
mat=np.empty((n,len(TRACKS),4),dtype=np.float32)
for j,(col,label,kind,key) in enumerate(TRACKS):
    for i,v in enumerate(master[col].tolist()):mat[n-i-1,j]=to_rgba(color(col,kind,key,v))
heat_ax.imshow(mat,origin='lower',interpolation='nearest',aspect='auto',extent=(0,len(TRACKS),0,n),rasterized=True)
heat_ax.set_xticks(np.arange(len(TRACKS))+.5)
heat_ax.set_xticklabels([label for col,label,kind,key in TRACKS],rotation=90,fontsize=5.5,ha='center',va='bottom',rotation_mode='anchor')
heat_ax.xaxis.tick_top();heat_ax.tick_params(axis='x',length=0,pad=4)
heat_ax.set_ylim(0,n);heat_ax.set_xlim(0,len(TRACKS));heat_ax.set_yticks([])
heat_ax.set_title(f'Metadata and all {len(classes)} detected AMR classes',fontsize=12,fontweight='bold',pad=12)
# Visual boundaries between logical track groups.
for x in [4,7,9,9+len(classes),13+len(classes)]:
    heat_ax.axvline(x,color='black',alpha=.55,lw=.8)

# Comprehensive color legend, using compact columns inside the right panel.
leg_ax.text(0,1.0,'COLOR LEGEND',fontsize=11,fontweight='bold',va='top',transform=leg_ax.transAxes)
legend_items=[]
for title,vals,colors in [('SPECIES',spec_vals,sp_colors),('ONE HEALTH',list(SOURCE_COLORS),SOURCE_COLORS),
                         ('COUNTRY',country_vals,country_colors),('HOST',host_vals,host_colors),
                         ('AMR CLASS (PRESENT)',classes,amr_class_colors),('REPLICON FAMILY',list(BINARY),BINARY)]:
    legend_items.append((title,None))
    for v in vals:legend_items.append((str(v),colors[v]))
# Split long legends across three narrow columns and shrink text if necessary.
ncol=3
nrow=int(np.ceil(len(legend_items)/ncol))
font=5.5 if nrow<=90 else max(3.4,5.5*90/nrow)
for idx,(label,c) in enumerate(legend_items):
    column=idx//nrow;row=idx%nrow
    x=column/3+.005;y=.964-(row+.5)*.77/nrow
    if c is None:
        leg_ax.text(x,y,label,fontsize=font+.4,fontweight='bold',va='center',transform=leg_ax.transAxes)
    else:
        leg_ax.add_patch(plt.Rectangle((x,y-.002),.014,.007,transform=leg_ax.transAxes,color=c,ec='none'))
        leg_ax.text(x+.018,y,label[:36],fontsize=font,va='center',transform=leg_ax.transAxes)

# Quantitative scale labels and actual continuous gradient swatches.
continuous_items=[(label,scales[col]) for col,label,kind,key in TRACKS if kind=='continuous']
leg_ax.text(.01,.181,'CONTINUOUS SCALE KEYS',fontsize=7.5,fontweight='bold',transform=leg_ax.transAxes)
for idx,(label,scale) in enumerate(continuous_items):
    column=idx//5;row=idx%5
    x=.01+column*.50;y=.155-row*.032
    if scale:
        lo,hi,cmap=scale
        leg_ax.text(x,y+.014,label,fontsize=6.1,transform=leg_ax.transAxes)
        leg_ax.imshow(np.linspace(0,1,100)[None,:],extent=(x,x+.30,y,y+.008),
                      cmap=cmap,aspect='auto',origin='lower',transform=leg_ax.transAxes,interpolation='nearest')
        leg_ax.text(x,y-.009,f'{lo:g}',fontsize=5.3,transform=leg_ax.transAxes)
        leg_ax.text(x+.30,y-.009,f'{hi:g}',fontsize=5.3,ha='right',transform=leg_ax.transAxes)
leg_ax.text(.01,.002,'Gray = missing/absent; complete unshortened colors in Excel.',fontsize=5.8,transform=leg_ax.transAxes)
fig.text(.035,.035,'Branch color = species-exclusive descent; mixed-species branches are gray. Binary classes indicate detected genes, not phenotypic resistance.',fontsize=8)
print('Writing JPEG...',flush=True)
fig.savefig(JPG,dpi=600,format='jpeg',pil_kwargs={'quality':90,'optimize':True},facecolor='white')
plt.close(fig)

# Full, untruncated category names and all exact metadata exported here.
legend=[]
for typ,vals,colors in [('Species',spec_vals,sp_colors),('One Health',list(SOURCE_COLORS),SOURCE_COLORS),
                         ('Country',country_vals,country_colors),('Host',host_vals,host_colors),
                         ('AMR class',classes,amr_class_colors),('Replicon family',list(BINARY),BINARY)]:
    for v in vals:legend.append({'Category':typ,'Label':v,'Color_HEX':colors[v]})
track_info=[]
for j,(col,label,kind,key) in enumerate(TRACKS,1):
    setting=scales.get(col)
    track_info.append({'Position':j,'Column':col,'Label':label,'Data_Type':kind,'Minimum':setting[0] if setting else None,'Maximum':setting[1] if setting else None,'Colormap':setting[2].name if setting else None})
master.insert(1,'Tree_Tip_Order',range(1,n+1))
print('Writing source Excel...',flush=True)
with pd.ExcelWriter(XLSX,engine='openpyxl') as writer:
    # Complete original metadata with host and country preserved, plus all class flags.
    master.to_excel(writer,sheet_name='ALL_METADATA_AND_AMR_CLASSES',index=False)
    pd.DataFrame(legend).to_excel(writer,sheet_name='COMPLETE_COLOR_LEGEND',index=False)
    pd.DataFrame(track_info).to_excel(writer,sheet_name='TRACK_ORDER_AND_SCALES',index=False)
    pd.DataFrame({'AMR_Class':classes,'Genomes_Positive':[int(class_counts[c]) for c in classes], 'Color_HEX':[amr_class_colors[c] for c in classes]}).to_excel(writer,sheet_name='AMR_CLASS_COUNTS',index=False)
    for ws in writer.sheets.values():
        ws.freeze_panes='B2'
        ws.auto_filter.ref=ws.dimensions
print('DONE:',JPG,'\nSOURCE:',XLSX,flush=True)
print('Genomes:',n,'Total tracks:',len(TRACKS),'AMR classes:',len(classes),'Countries:',len(country_vals),'Hosts:',len(host_vals),flush=True)
