#!/usr/bin/env python3
"""Citrobacter: complete acquired ARG protein-variation figure atlas.
Uses existing locally generated master/alignment workbooks; no remote download.
"""
from pathlib import Path
from collections import Counter
import re, math, textwrap
import numpy as np
import pandas as pd
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.collections import LineCollection
from matplotlib.colors import to_rgba
from matplotlib.patches import Rectangle
from Bio import Phylo
from PIL import Image

ROOT=(Path.home() / 'Desktop' / 'Citrobacter_NCBI')
BASE=ROOT/'12_LAST_RESORT_AMR_SNP'
OUT=BASE/'08_COMPLETE_ACQUIRED_ARG_ATLAS'
OUT.mkdir(parents=True, exist_ok=True)
MASTER=ROOT/'07_FINAL_INTEGRATED_MASTER/Citrobacter_FINAL_ONE_HEALTH_GENOMIC_MASTER_WITH_MLST_CGMLST.xlsx'
ARG=BASE/'04_ACQUIRED_ARG_EVOLUTION/Citrobacter_2129_ACQUIRED_LAST_RESORT_ARG_EVOLUTION_MASTER.xlsx'
TREE=ROOT/'05_PHYLOGENY/Citrobacter_2129_FINAL_TREE.nwk'
VALID=BASE/'04_ACQUIRED_ARG_EVOLUTION/Citrobacter_UNNAMED_ARG_PROTEIN_VALIDATION.xlsx'
XLSX=OUT/'Citrobacter_COMPLETE_2129_ACQUIRED_ARG_ATLAS_MASTER.xlsx'
DPI=600
ACC_RE=re.compile(r'GC[AF]_\d+\.\d+', re.I)
OH_COL={'Human':'#E69F00','Animal':'#56B4E9','Environment':'#009E73','Other':'#8E99A3','Missing':'#DFE3E9'}
FAMILY_COL={'NDM':'#0072B2','KPC':'#D55E00','IMP':'#6A51A3','VIM':'#009E73','OXA48':'#CC79A7','GES':'#A56A19','MCR1':'#0072B2','MCR3':'#009E73','MCR8':'#D55E00','MCR10':'#9467BD','TMEXC':'#389AAB','TMEXD':'#BF6A9A','TOPRJ':'#A96B2A'}
plt.rcParams.update({'font.family':'DejaVu Sans','pdf.fonttype':42,'ps.fonttype':42,'axes.linewidth':.65,'font.size':9})

def acc(v):
 m=ACC_RE.search(str(v));return m.group().upper() if m else None

def clean(v):
 s=str(v).strip() if pd.notna(v) else 'Missing'
 return 'Missing' if s.lower() in ('','nan','n/a','unknown','missing','none','not available','not provided') else s

def norm(v): return re.sub('[^a-z0-9]','',str(v).lower())
def find_col(df,opts):
 d={norm(c):c for c in df.columns}
 return next((d[norm(c)] for c in opts if norm(c) in d),None)

def oh(v):
 s=clean(v).lower()
 if 'human'==s:return 'Human'
 if 'animal'==s:return 'Animal'
 if s in ('environment','environmental'):return 'Environment'
 if s=='missing':return 'Missing'
 return 'Other'

def palette(names):
 names=sorted(set(names)); cmap=plt.get_cmap('tab20')
 return {v:('#DCE1E6' if v=='Missing' else cmap((i%20)/19)) for i,v in enumerate(names)}

def jpeg(fig,path):
 fig.savefig(path,dpi=DPI,format='jpg',facecolor='white',pil_kwargs={'quality':88,'optimize':True,'dpi':(DPI,DPI)})
 if path.stat().st_size>25*1048576:
  with Image.open(path) as im:
   rgb=im.convert('RGB')
   for q in (78,68,58,48,38):
    rgb.save(path,'JPEG',quality=q,optimize=True,dpi=(DPI,DPI))
    if path.stat().st_size<=25*1048576:break

def save(fig,stem):
 jpg=OUT/(stem+'_600DPI.jpg');pdf=OUT/(stem+'.pdf')
 if jpg.exists() or pdf.exists():raise RuntimeError('Existing outputs preserved: '+stem+' (rename old files or use a new output folder)')
 jpeg(fig,jpg)
 fig.savefig(pdf,dpi=300,format='pdf',facecolor='white')
 plt.close(fig)
 print('  ',jpg.name,'%.2f MB'%(jpg.stat().st_size/1048576),flush=True)

def axis_legend(ax,sections):
 ax.set_xlim(0,1);ax.set_ylim(0,1);ax.axis('off')
 lines=[]
 for title,entries in sections:
  lines.append(('heading',title,None))
  lines += [('item',label,color) for label,color in entries]
  lines.append(('space','',None))
 percol=math.ceil(len(lines)/2)
 step=.94/max(1,percol)
 for index,(typ,label,color) in enumerate(lines):
  c=index//percol; r=index%percol; x=.012+c*.495; y=.978-r*step
  if typ=='heading': ax.text(x,y,label,fontsize=9,weight='bold',va='top')
  elif typ=='item':
   ax.add_patch(Rectangle((x,y-step*.44),.017,step*.44,facecolor=color,edgecolor='none'))
   ax.text(x+.023,y,str(label),va='top',fontsize=7.3)


def tree_segments(tree,chosen,depth):
 selected=set(chosen);ordered=[t for t in tree.get_terminals() if t in selected]
 Y={t:float(i) for i,t in enumerate(ordered)};N={};segments=[]
 for node in tree.find_clades(order='postorder'):
  if node.is_terminal():N[node]=int(node in selected);continue
  ch=[c for c in node.clades if N.get(c,0)]
  N[node]=sum(N[c] for c in ch)
  if not ch:continue
  ys=[Y[c] for c in ch];Y[node]=float(np.average(ys,weights=[N[c] for c in ch]))
  if len(ch)>1:segments.append([(depth[node],min(ys)),(depth[node],max(ys))])
  for c in ch:segments.append([(depth[node],Y[c]),(depth[c],Y[c])])
 return ordered,segments

print('=== COMPLETE ACQUIRED ARG FIGURE ATLAS ===',flush=True)
for p in (MASTER,ARG,TREE,VALID):
 if not p.exists():raise FileNotFoundError(p)
master=pd.read_excel(MASTER,sheet_name='FINAL_INTEGRATED_MASTER')
ID=find_col(master,['Assembly_Accession']);SP=find_col(master,['Species']);CO=find_col(master,['Country']);OH=find_col(master,['One_Health_Category','One_Health_Source']);ISO=find_col(master,['Isolation_Source'])
assert all((ID,SP,CO,OH)), 'Essential master metadata column missing'
master['_Genome']=master[ID].map(acc)
assert len(master)==2129 and master['_Genome'].nunique()==2129
meta=master.set_index('_Genome',drop=False)
proteins=pd.read_excel(ARG,sheet_name='ARG_PROTEIN_COMPARISONS')
events=pd.read_excel(ARG,sheet_name='AA_CHANGES_AND_INDELS')
refs=pd.read_excel(ARG,sheet_name='REFERENCE_MANIFEST')
validation=pd.read_excel(VALID,sheet_name='PROTEIN_VALIDATION')
for df in (proteins,events,validation):df['Genome']=df['Genome'].map(acc)
assert len(proteins)==1356, 'Unexpected input protein count; inspect upstream changes'
assert proteins['Protein_ID'].notna().all(), 'Missing protein IDs'
if proteins['Protein_ID'].duplicated().any():
 raise RuntimeError('Protein IDs are not unique, cannot calculate copy-level substitution frequencies')
tree=Phylo.read(str(TREE),'newick');tips=tree.get_terminals()
assert len(tips)==2129 and set(acc(t.name) for t in tips)==set(meta.index)
depth=tree.depths()
if max(depth.values())<=0:depth=tree.depths(unit_branch_lengths=True)
# Assessable protein-copy denominators and unique amino-acid-change observations.
good=proteins[proteins['QC_Status'].eq('FULL_LENGTH_COMPARABLE')].copy()
sub=events[events['Event'].eq('SUBSTITUTION') & events['Protein_QC'].eq('FULL_LENGTH_COMPARABLE')].copy()
sub=sub.drop_duplicates(['Protein_ID','Family','Gene_Allele','Change'])
allele_copy=proteins.groupby(['Family','Gene_Allele'])['Protein_ID'].nunique().rename('Protein_Copies')
allele_genomes=proteins.groupby(['Family','Gene_Allele'])['Genome'].nunique().rename('Genome_Count')
allele_eligible=good.groupby(['Family','Gene_Allele'])['Protein_ID'].nunique().rename('Comparable_Protein_Copies')
allele= pd.concat([allele_genomes,allele_copy,allele_eligible],axis=1).fillna(0).reset_index()
allele['Comparable_Protein_Copies']=allele['Comparable_Protein_Copies'].astype(int)
allele['QC_Review_Copies']=allele['Protein_Copies']-allele['Comparable_Protein_Copies']
counts=(sub.groupby(['Family','Gene_Allele','Change'])['Protein_ID'].nunique().rename('Copies_With_Change').reset_index())
counts=counts.merge(allele[['Family','Gene_Allele','Comparable_Protein_Copies']],on=['Family','Gene_Allele'],how='left')
counts['Percent_Copies_With_Change']=np.where(counts['Comparable_Protein_Copies']>0,100*counts['Copies_With_Change']/counts['Comparable_Protein_Copies'],np.nan)
refdict=dict(zip(refs['Family'],refs['Reference_Allele']))
allele['Reference_Allele']=allele['Family'].map(refdict)
counts['Reference_Allele']=counts['Family'].map(refdict)
source_rows=[]; index_rows=[]

for fam in sorted(proteins['Family'].dropna().unique()):
 fprot=proteins[proteins['Family']==fam].copy(); genomes=set(fprot['Genome']);selected=[t for t in tips if acc(t.name) in genomes]
 ordered,segments=tree_segments(tree,selected,depth); genorder=[acc(t.name) for t in ordered]
 if len(genorder)!=len(genomes):raise RuntimeError('Family/tree genomes mismatch '+fam)
 fa=allele[allele['Family']==fam].sort_values(['Genome_Count','Gene_Allele'],ascending=[False,True])
 fc=counts[counts['Family']==fam]
 countries={g:clean(meta.at[g,CO]) for g in genorder};species={g:clean(meta.at[g,SP]) for g in genorder};one={g:oh(meta.at[g,OH]) for g in genorder};sources={g:clean(meta.at[g,ISO]) if ISO else 'Missing' for g in genorder}
 cps=palette(countries.values());sps=palette(species.values());ohp={k:OH_COL[k] for k in sorted(set(one.values()))}
 alleles={g:sorted(set(fprot.loc[fprot['Genome']==g,'Gene_Allele'])) for g in genorder}
 ap=palette(fa['Gene_Allele']);ap['Multiple alleles']='#7A5597'
 qcs={g:'Comparable' if fprot.loc[fprot['Genome']==g,'QC_Status'].eq('FULL_LENGTH_COMPARABLE').all() else 'QC review' for g in genorder}
 tracks=np.zeros((len(genorder),5,4),dtype=float)
 for i,g in enumerate(genorder):
  an=alleles[g][0] if len(alleles[g])==1 else 'Multiple alleles'
  cols=[sps[species[g]],cps[countries[g]],ohp[one[g]],ap[an],('#0072B2' if qcs[g]=='Comparable' else '#D55E00')]
  tracks[i]=[to_rgba(c) for c in cols]
  source_rows.append({'Family':fam,'Genome':g,'Tree_Tip_Order':i+1,'Species':species[g],'Country':countries[g],'One_Health_Category':one[g],'Original_Isolation_Source':sources[g],'Exact_Alleles':'; '.join(alleles[g]),'Protein_Copies':len(fprot[fprot['Genome']==g]),'Protein_QC':qcs[g]})
 # Metadata legend displays ALL country, species, allele categories, but raw isolation sources in Excel (long descriptions not suited to colour legends).
 sections=[('ONE HEALTH',list(ohp.items())),('SPECIES',list(sps.items())),('COUNTRY — ALL',list(cps.items())),('ARG ALLELE — ALL',list(ap.items())),('PROTEIN QC',[('Comparable','#0072B2'),('Requires review','#D55E00')])]
 legend_entry_count=sum(len(e)+2 for _,e in sections)
 # Scale right-side legend height without changing alignment. physical heights vary by family.
 figH=max(11.0,math.ceil(legend_entry_count/2)*.21/.83+1)
 figW=18
 fig=plt.figure(figsize=(figW,figH),facecolor='white')
 fig.text(.045,.975,f'Acquired {fam} protein diversity in Citrobacter',fontsize=16,weight='bold',va='top')
 fig.text(.045,.951,f'{len(genorder)} carrier genomes  |  {len(fprot)} protein copies  |  {len(fa)} reported allele labels  |  reference: {refdict.get(fam,"unavailable")}',fontsize=9,va='top')
 ax=fig.add_axes([.045,.105,.39,.79]);ax.add_collection(LineCollection(segments,colors='#4C5B69',linewidths=.5,rasterized=True))
 mx=max(depth[t] for t in ordered);ax.set_xlim(-.01*mx,1.025*mx);ax.set_ylim(len(ordered)-.5,-.5);ax.set_yticks([]);ax.set_xlabel('Whole-genome Mash/FastME distance')
 for s in ('left','right','top'):ax.spines[s].set_visible(False)
 hm=fig.add_axes([.445,.105,.125,.79]);hm.imshow(tracks,aspect='auto',interpolation='nearest',origin='upper',rasterized=True);hm.set_xticks(range(5));hm.set_xticklabels(['Species','Country','One Health','Allele','QC'],rotation=60,ha='left',fontsize=8);hm.xaxis.tick_top();hm.tick_params(axis='x',length=0);hm.set_yticks([])
 for s in hm.spines.values():s.set_visible(False)
 leg=fig.add_axes([.60,.085,.38,.83]);axis_legend(leg,sections)
 fig.text(.045,.03,'Each row corresponds to one genome; metadata are aligned with the original Mash/FastME tree. Exact protein-copy variation appears on the accompanying allele pages.',fontsize=8)
 save(fig,f'{fam}_01_PHYLOGENY_METADATA')
 # Every allele gets its own horizontal block, all substitutions shown as explicit text; paginate 4 allele rows per figure.
 records=[]
 for r in fa.itertuples(index=False):
  part=fc[fc['Gene_Allele']==r.Gene_Allele].sort_values(['Copies_With_Change','Change'],ascending=[False,True]);texts=[f'{a.Change}: {int(a.Copies_With_Change)}/{int(a.Comparable_Protein_Copies)} copies ({a.Percent_Copies_With_Change:.1f}%)' for a in part.itertuples(index=False)]
  if not texts:texts=['No AA substitutions among full-length comparable copies' if r.Comparable_Protein_Copies else 'No full-length comparable proteins; no substitution inference']
  # Explicit, full, nontruncated event list, one per string line; wrap lines only for width.
  lines=[]
  for t in texts:lines.extend(textwrap.wrap(t,110,break_long_words=False) or [t])
  records.append((r,lines))
 pages=[records[i:i+4] for i in range(0,len(records),4)]
 for pnum,page in enumerate(pages,1):
  units=sum(max(3,len(lines)+2) for _,lines in page)
  H=max(8.5,2.0+units*.27)
  fig=plt.figure(figsize=(16,H),facecolor='white')
  fig.text(.045,.975,f'{fam} allele frequencies and exact amino-acid substitutions',size=15,weight='bold',va='top')
  fig.text(.045,.947,f'Reference {refdict.get(fam,"not available")}  |  page {pnum}/{len(pages)}  |  protein positions are reference-relative',fontsize=9,va='top')
  ax=fig.add_axes([.05,.105,.90,.78]);ax.set_xlim(0,1);ax.set_ylim(0,units+1);ax.axis('off')
  y=units+.75
  for r,lines in page:
   ax.axhline(y+.10,xmin=0,xmax=1,color='#CBD5E1',lw=.9)
   ax.text(.0,y,f'{r.Gene_Allele}  |  genomes: {int(r.Genome_Count)}  |  protein copies: {int(r.Protein_Copies)}  |  comparable: {int(r.Comparable_Protein_Copies)}  |  QC review: {int(r.QC_Review_Copies)}',fontsize=10,weight='bold',va='top')
   y-=1
   for line in lines:
    ax.text(.018,y,line,fontsize=9,va='top',fontfamily='DejaVu Sans Mono');y-=1
   y-=1.25
  fig.text(.05,.03,'Protein-copy counts use full-length QC-passing proteins as denominators. Reference-relative differences are not proof of novel resistance mutations or altered MIC.',fontsize=8)
  save(fig,f'{fam}_{pnum+1:02d}_ALLELE_AA_DETAILS')
 index_rows.append({'Family':fam,'Genome_Count':len(genorder),'Protein_Copy_Count':len(fprot),'Allele_Labels':len(fa),'Distinct_Allele_AA_Change_Records':len(fc),'Detail_Pages':len(pages)})
 print(f'{fam}: {len(genorder)} genomes, {len(fprot)} copies, {len(fa)} alleles, {len(fc)} allele-AA combinations, {len(pages)} detail page(s)',flush=True)

if XLSX.exists():raise RuntimeError('Excel output exists; previous results preserved')
whole=master.copy()
for fam in sorted(proteins['Family'].dropna().unique()):
 d=proteins[proteins['Family']==fam].groupby('Genome')['Gene_Allele'].agg(lambda x:'; '.join(sorted(set(x.astype(str))))).to_dict()
 whole[f'{fam}_Acquired_ARG_Alleles']=whole['_Genome'].map(d)
 whole[f'{fam}_Detected']=whole['_Genome'].isin(d)
assert len(whole)==2129
with pd.ExcelWriter(XLSX,engine='openpyxl') as writer:
 whole.to_excel(writer,sheet_name='COMPLETE_2129_GENOME_MASTER',index=False)
 pd.DataFrame(index_rows).to_excel(writer,sheet_name='FIGURE_ATLAS_INDEX',index=False)
 pd.DataFrame(source_rows).to_excel(writer,sheet_name='PHYLOGENY_GENOME_METADATA',index=False)
 allele.to_excel(writer,sheet_name='EVERY_ALLELE_COUNTS_QC',index=False)
 counts.to_excel(writer,sheet_name='EVERY_AA_CHANGE_COPY_COUNTS',index=False)
 proteins.to_excel(writer,sheet_name='ALL_1356_PROTEINS',index=False)
 events.to_excel(writer,sheet_name='ALL_2193_ALIGNMENT_EVENTS',index=False)
 validation.to_excel(writer,sheet_name='UNNAMED_NDM_VIM_VALIDATION',index=False)
 refs.to_excel(writer,sheet_name='REFERENCE_MANIFEST',index=False)
 pd.DataFrame([{'Note':'All values calculated from local study-derived reference proteins. Exact official allele identity and phenotype effect are not experimentally confirmed. Genome counts can overlap among alleles. Unnamed/truncated proteins must not be assigned a named allele based only on partial sequence identity.'}]).to_excel(writer,sheet_name='METHODS_AND_LIMITATIONS',index=False)
print('DONE: all ARG families; atlas pages and complete 2129-genome workbook:',XLSX,flush=True)
