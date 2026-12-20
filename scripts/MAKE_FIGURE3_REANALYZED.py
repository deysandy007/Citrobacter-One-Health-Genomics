#!/usr/bin/env python3
"""Citrobacter Figure 3, PADLOC-defensome, co-occurrence and regression.
Written to be runnable via Windows `py` after setting MASTER and OUT.
"""
from pathlib import Path
import re, warnings
from itertools import combinations
import numpy as np
import pandas as pd
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.colors import LinearSegmentedColormap, TwoSlopeNorm
from matplotlib.patches import Patch, Wedge, Circle
from scipy.stats import mannwhitneyu, fisher_exact
from statsmodels.stats.multitest import multipletests
import statsmodels.api as sm

# --------- EDIT PATHS FOR WINDOWS ONLY IF NECESSARY ----------
MASTER=(Path.home() / 'Citrobacter' / 'CITROBACTER_COMPACT_SUPPLEMENTARY/Citrobacter_FINAL_ONE_HEALTH_GENOMIC_MASTER_WITH_MLST_CGMLST.xlsx')
OUT=(Path.home() / 'Citrobacter' / 'CITROBACTER_ONE_HEALTH_MAIN_FIGURES/FIGURE_03_REANALYZED_PUBLICATION')
# When validating in a non-Windows environment, override these from caller.
DPI=600
MIN_N=10
SRC=['Human','Animal','Environment','Food']
COL={'Human':'#E69F00','Animal':'#56B4E9','Environment':'#009E73','Food':'#8D9399'}
SYS_N=16
BUBBLE_SYSTEMS=10
GENES={'NDM':r'^blaNDM(?:-|$)','KPC':r'^blaKPC(?:-|$)',
'OXA-48-like':r'^blaOXA-(?:48|181|232|244|162|204|370|436|484)(?:$|[^0-9])',
'CTX-M':r'^blaCTX-M(?:-|$)','qnrB':r'^qnrB(?:-|\d|$)'}
plt.rcParams.update({'font.family':'DejaVu Sans','font.size':11,'axes.spines.top':False,
'axes.spines.right':False,'axes.grid':False,'pdf.fonttype':42,'savefig.facecolor':'white'})

def folder(name):
 p=OUT/name;p.mkdir(exist_ok=True,parents=True);return p

def save(fig,which,name):
 f=folder(which); fig.savefig(f/(name+'_600DPI.jpg'),dpi=DPI,facecolor='white',
              pil_kwargs={'quality':91,'subsampling':0})
 fig.savefig(f/(name+'.pdf'),facecolor='white');plt.close(fig)
 print('SAVED',name,flush=True)

def label(s):return str(s).replace('Citrobacter ','C. ')

def adjust(df,p='p',q='q'):
 df=df.copy();df[q]=np.nan
 good=df[p].notna()
 if good.any():df.loc[good,q]=multipletests(df.loc[good,p],method='fdr_bh')[1]
 return df

def load():
 needed=['Assembly_Accession','Species','Final_One_Health_Source','FINAL_INCLUDE','AMR_Unique_Gene_Count','Genome_Length','BioProject','Final_Country','PADLOC_Defense_System_Count']
 m=pd.read_excel(MASTER,sheet_name='FINAL_INTEGRATED_MASTER',usecols=needed)
 m=m.loc[m.FINAL_INCLUDE.astype(str).str.lower().isin(['true','1','yes'])].copy()
 m=m.rename(columns={'Final_One_Health_Source':'Source','AMR_Unique_Gene_Count':'AMR','Genome_Length':'Genome_bp'})
 m['Source']=m.Source.astype(str).str.strip();m['Species']=m.Species.fillna('Citrobacter sp.').astype(str)
 for c in ('AMR','Genome_bp'):m[c]=pd.to_numeric(m[c],errors='coerce')
 assert m.Assembly_Accession.is_unique and m.Source.isin(SRC).all()
 raw=pd.read_excel(MASTER,sheet_name='PADLOC_ALL_DETECTIONS',usecols=['Assembly_Accession','seqid','system.number','system'])
 raw=raw[raw.Assembly_Accession.isin(m.Assembly_Accession)].copy()
 raw['system']=raw.system.fillna('').astype(str).str.strip()
 loci=raw[raw.system.ne('')].drop_duplicates(['Assembly_Accession','seqid','system.number','system']).copy()
 inferred=loci.groupby('Assembly_Accession').size().reindex(m.Assembly_Accession,fill_value=0).to_numpy()
 recorded=pd.to_numeric(m.PADLOC_Defense_System_Count,errors='raise').to_numpy()
 if not np.array_equal(inferred,recorded):
  raise ValueError('PADLOC unique-system reconstruction does not match master. Audit system.number and contig IDs.')
 known=loci[~loci.system.str.startswith('PDC-',na=False)].copy()
 instances=known.groupby('Assembly_Accession').size()
 m['Defense']=m.Assembly_Accession.map(instances).fillna(0).astype(int)
 m['PDC_count']=m.PADLOC_Defense_System_Count-m.Defense
 present=known[['Assembly_Accession','system']].drop_duplicates()
 top=present.system.value_counts().head(SYS_N).index.tolist()
 amr=pd.read_excel(MASTER,sheet_name='AMRFINDER_ALL_DETECTIONS',usecols=['Assembly_Accession','Type','Element symbol'])
 amr=amr[amr.Type.astype(str).str.upper().eq('AMR') & amr.Assembly_Accession.isin(m.Assembly_Accession)].copy()
 symbols=amr['Element symbol'].fillna('').astype(str)
 for name,pattern in GENES.items():
  positive=set(amr.loc[symbols.str.contains(pattern,case=False,regex=True),'Assembly_Accession'])
  m[name]=m.Assembly_Accession.isin(positive).astype(int)
 for name in top:
  positive=set(present.loc[present.system.eq(name),'Assembly_Accession'])
  m['SYS_'+name]=m.Assembly_Accession.isin(positive).astype(int)
 m.to_csv(folder('00_AUDIT')/'genome_level_derived_metrics.csv',index=False)
 pd.DataFrame({'System':known.system.value_counts().index,'SystemInstances':known.system.value_counts().values}).to_csv(folder('00_AUDIT')/'defense_system_instance_counts.csv',index=False)
 return m,present,top

def fig_a(m,top):
 sp=m.Species.value_counts().index.tolist(); ns=m.Species.value_counts().reindex(sp)
 dat=np.zeros((len(sp),len(top)))
 for i,s in enumerate(sp):
  sub=m[m.Species.eq(s)]
  for j,t in enumerate(top):dat[i,j]=100*sub['SYS_'+t].mean()
 pd.DataFrame(dat,index=sp,columns=top).to_csv(folder('FIGURE_3A_ALL_SPECIES_HEATMAP')/'species_system_prevalence_percent.csv')
 fig=plt.figure(figsize=(20,11.8));ax=fig.add_axes([.20,.22,.60,.66]);axn=fig.add_axes([.83,.22,.11,.66],sharey=ax)
 cmap=LinearSegmentedColormap.from_list('defence',['#F8FAFA','#C8E4E2','#72C3B7','#178D87','#123F66'])
 image=ax.imshow(dat,cmap=cmap,vmin=0,vmax=100,aspect='auto',interpolation='nearest')
 ax.set_yticks(range(len(sp)));ax.set_yticklabels([label(x) for x in sp],fontsize=11)
 ax.set_xticks(range(len(top)));ax.set_xticklabels(top,rotation=48,ha='right',fontsize=10)
 ax.tick_params(length=0);ax.set_ylabel('Citrobacter species',fontsize=12)
 axn.barh(range(len(sp)),ns.values,height=.62,color='#60798B');axn.set_xlim(0,ns.max()*1.26)
 axn.set_yticks([]);axn.tick_params(left=False,bottom=False);axn.set_xlabel('Genomes (n)',fontsize=11)
 for i,n in enumerate(ns.values):axn.text(n+ns.max()*.025,i,str(n),va='center',fontsize=9)
 for spine in axn.spines.values():spine.set_visible(False)
 cax=fig.add_axes([.956,.32,.012,.45]);fig.colorbar(image,cax=cax,label='Genome prevalence (%)')
 fig.text(.07,.955,'a',fontsize=24,fontweight='bold');fig.text(.105,.955,'Species-wide antiphage defense repertoire',fontsize=19,fontweight='bold')
 fig.text(.50,.055,'All 20 taxonomic labels shown  |  Genomic prevalence of non-PDC PADLOC system labels  |  Candidate PDC calls retained in audit',ha='center',fontsize=11)
 save(fig,'FIGURE_3A_ALL_SPECIES_HEATMAP','FIG3A_All_20_Species_Heatmap')

def fig_b(m,top):
    # Exactly ONE integrated Figure 3B. Species = rows; systems = columns;
    # pie sectors = source composition of positive genomes. All species retained.
    sp=m.Species.value_counts().index.tolist()
    systems=top[:BUBBLE_SYSTEMS]
    records=[]
    for species in sp:
        g=m[m.Species.eq(species)]
        for system in systems:
            positives=g[g['SYS_'+system].eq(1)]
            row={'Species':species,'System':system,'N':len(g),'Positive':len(positives),
                 'Percent':100*len(positives)/len(g)}
            row.update({src:int(positives.Source.eq(src).sum()) for src in SRC})
            records.append(row)
    tab=pd.DataFrame(records)
    tab.to_csv(folder('FIGURE_3B_ONE_INTEGRATED_BUBBLE')/'species_defense_source_pie_counts.csv',index=False)
    fig,ax=plt.subplots(figsize=(17,18))
    fig.subplots_adjust(left=.22,right=.96,top=.91,bottom=.14)
    dx=1.35;dy=1.08
    for i,s in enumerate(sp):
        for j,system in enumerate(systems):
            r=tab[(tab.Species==s)&(tab.System==system)].iloc[0]
            cx,cy=j*dx,i*dy
            k=int(r.Positive);p=float(r.Percent)
            if not k:
                ax.plot(cx,cy,marker='.',markersize=4,color='#C7D0D6');continue
            radius=max(.055,.39*np.sqrt(p/100))
            start=90
            for source in SRC:
                ksrc=int(r[source]);
                if not ksrc:continue
                sweep=360*ksrc/k
                ax.add_patch(Wedge((cx,cy),radius,start,start+sweep,facecolor=COL[source],edgecolor='white',lw=.45))
                start+=sweep
            ax.add_patch(Circle((cx,cy),radius,fill=False,edgecolor='#334854',lw=.6))
    ax.set_aspect('equal');ax.set_xlim(-.65,(len(systems)-1)*dx+.65)
    ax.set_ylim((len(sp)-1)*dy+.6,-.7)
    ax.set_yticks(np.arange(len(sp))*dy)
    ax.set_yticklabels([f'{label(s)} (n={(m.Species==s).sum()})' for s in sp],fontsize=10.7)
    ax.set_xticks(np.arange(len(systems))*dx);ax.set_xticklabels(systems,rotation=35,ha='left',fontsize=11)
    ax.xaxis.tick_top();ax.tick_params(length=0,pad=9)
    for spine in ax.spines.values():spine.set_visible(False)
    fig.text(.045,.975,'b',fontsize=24,fontweight='bold')
    fig.text(.08,.975,'Defense-system prevalence and One Health origin',fontsize=19,fontweight='bold')
    fig.legend(handles=[Patch(facecolor=COL[source],label=source) for source in SRC],
               loc='lower center',ncol=4,frameon=False,bbox_to_anchor=(.58,.07),fontsize=12)
    fig.text(.55,.043,'Circle area = system prevalence within species  |  Pie sectors = sources among positive genomes  |  Exact counts in data table',
             fontsize=10.5,ha='center')
    save(fig,'FIGURE_3B_ONE_INTEGRATED_BUBBLE','FIG3B_One_Integrated_Source_Pie_Bubble')

def source_tests(m):
 records=[]
 for sp,sub in m.groupby('Species'):
  groups={s:sub.loc[sub.Source.eq(s),'Defense'].to_numpy() for s in SRC[:3] if sub.Source.eq(s).sum()>=MIN_N}
  for a,b in combinations(groups,2):
   x,y=groups[a],groups[b];u,p=mannwhitneyu(x,y,alternative='two-sided',method='asymptotic')
   records.append([sp,a,b,len(x),len(y),np.median(x),np.median(y),p,2*u/(len(x)*len(y))-1])
 df=pd.DataFrame(records,columns=['Species','A','B','nA','nB','MedianA','MedianB','p','Rank_biserial']);return adjust(df)

def fig_c(m):
 sp=m.Species.value_counts().index.tolist();tests=source_tests(m)
 tests.to_csv(folder('FIGURE_3C_ALL_SPECIES_BURDEN')/'source_comparison_BH.csv',index=False)
 summaries=m.groupby(['Species','Source']).Defense.agg(['size','median',lambda x:x.quantile(.25),lambda x:x.quantile(.75),'mean']).reset_index()
 summaries.columns=['Species','Source','N','Median','Q1','Q3','Mean'];summaries.to_csv(folder('FIGURE_3C_ALL_SPECIES_BURDEN')/'median_IQR_mean_all_species.csv',index=False)
 fig,ax=plt.subplots(figsize=(13.5,13.5));fig.subplots_adjust(left=.23,right=.95,bottom=.13,top=.88)
 offsets={'Human':-.30,'Animal':-.10,'Environment':.10,'Food':.30}
 for i,s in enumerate(sp):
  for source in SRC:
   sub=m[m.Species.eq(s)&m.Source.eq(source)]
   if len(sub)==0:continue
   x=i+offsets[source];q1,q2,q3=np.quantile(sub.Defense,[.25,.5,.75]);
   ax.plot([q1,q3],[x,x],color=COL[source],lw=2.3,solid_capstyle='round')
   ax.scatter(q2,x,s=52 if len(sub)>=MIN_N else 27,color=COL[source] if len(sub)>=MIN_N else 'white',edgecolor=COL[source],linewidth=1,zorder=4)
 ax.set_yticks(range(len(sp)));ax.set_yticklabels([f'{label(s)} (n={(m.Species==s).sum()})' for s in sp],fontsize=11)
 ax.set_ylim(len(sp)-.6,-.6);ax.set_xlim(left=0);ax.tick_params(axis='y',length=0);ax.set_xlabel('Predicted non-PDC defense-system instances per genome',fontsize=12)
 fig.text(.045,.965,'c',fontsize=24,fontweight='bold');fig.text(.084,.965,'Defense burden by species and One Health origin',fontsize=19,fontweight='bold')
 fig.legend(handles=[Patch(facecolor=COL[s],label=s) for s in SRC],loc='lower center',ncol=4,frameon=False,bbox_to_anchor=(.57,.063),fontsize=12)
 fig.text(.55,.037,'Point = median  |  Horizontal interval = IQR (Q1–Q3)  |  Hollow point = n < 10 (descriptive only)',fontsize=10.5,ha='center')
 save(fig,'FIGURE_3C_ALL_SPECIES_BURDEN','FIG3C_All_Species_Defense_Burden_IQR')
 # Dedicated source-comparison violins, only where at least 2 eligible sources, no arbitrary species restriction.
 eligible=[]
 for spx,g in m.groupby('Species'):
  if sum(g.Source.eq(s).sum()>=MIN_N for s in SRC[:3])>=2:eligible.append(spx)
 for spx in eligible:
  g=m[m.Species.eq(spx)];sources=[s for s in SRC[:3] if g.Source.eq(s).sum()>=MIN_N]
  data=[g.loc[g.Source.eq(s),'Defense'].to_numpy(float) for s in sources]
  fig,ax=plt.subplots(figsize=(11,8));fig.subplots_adjust(left=.15,right=.96,top=.83,bottom=.23)
  p=ax.violinplot(data,positions=np.arange(1,len(sources)+1),widths=.58,showmeans=False,showmedians=False,showextrema=False)
  for body,source in zip(p['bodies'],sources):body.set_facecolor(COL[source]);body.set_edgecolor(COL[source]);body.set_alpha(.75)
  for i,(source,v) in enumerate(zip(sources,data),1):
   q1,md,q3=np.percentile(v,[25,50,75]);ax.plot([i,i],[q1,q3],color='#1B2C35',lw=4);ax.plot([i-.14,i+.14],[md,md],color='#1B2C35',lw=2.2)
  ax.set_xticks(range(1,len(sources)+1),[f'{s}\nn={len(v)} | median={np.median(v):g}' for s,v in zip(sources,data)],fontsize=11)
  ax.set_xlim(.5,len(sources)+.5);ax.set_ylabel('Predicted defense systems per genome');ax.set_title(label(spx),fontweight='bold',fontstyle='italic',fontsize=17)
  # Present exact pairwise adjusted values outside plot, in a separate legend file, not crammed into main image.
  r=tests[tests.Species.eq(spx)]
  comparison='  |  '.join(f'{v.A[0]}–{v.B[0]} q={v.q:.2g}' for v in r.itertuples())
  fig.text(.51,.07,'Within-species tests (BH adjusted): '+comparison,ha='center',fontsize=11)
  save(fig,'FIGURE_3C_ALL_SPECIES_BURDEN/INDIVIDUAL_SOURCE_VIOLINS',re.sub('[^A-Za-z0-9]+','_',spx)+'_violin')

def cooccurrence(m,top):
 # Fisher exact tests within each species; tests only if BOTH classes of both binary variables are >= 10.
 tests=[]
 for sp,sub in m.groupby('Species'):
  n=len(sub)
  if n<MIN_N:continue
  for sysname in top[:10]:
   x=sub['SYS_'+sysname].to_numpy(int);nx=int(x.sum())
   if min(nx,n-nx)<MIN_N:continue
   for gene in GENES:
    y=sub[gene].to_numpy(int);ny=int(y.sum())
    if min(ny,n-ny)<MIN_N:continue
    a=int(((x==1)&(y==1)).sum());b=int(((x==1)&(y==0)).sum())
    c=int(((x==0)&(y==1)).sum());d=int(((x==0)&(y==0)).sum())
    OR,p=fisher_exact([[a,b],[c,d]],alternative='two-sided')
    tests.append([sp,sysname,gene,n,nx,ny,a,b,c,d,OR,p])
 df=pd.DataFrame(tests,columns=['Species','System','AMR_family','N','Defense_positive','AMR_positive','Both','Defense_only','AMR_only','Neither','Odds_ratio','p'])
 return adjust(df)

def fig_d(m,top):
 out=folder('FIGURE_3D_SPECIES_COOCCURRENCE');dat=cooccurrence(m,top);dat.to_csv(out/'species_gene_family_fisher_BH.csv',index=False)
 # All species are tested; graph most informative species by qualified pair counts.
 if dat.empty:
  fig,ax=plt.subplots(figsize=(12,5));ax.axis('off');ax.text(.5,.5,'No pairs meet the prespecified ≥10 positive and ≥10 negative genome criteria.',ha='center',fontsize=14)
  save(fig,'FIGURE_3D_SPECIES_COOCCURRENCE','FIG3D_Qualified_Cooccurrence');return
 sp_order=m.Species.value_counts().index.tolist()
 show=[s for s in sp_order if s in set(dat.Species)][:6]
 systems=top[:10]; genes=list(GENES)
 fig,axes=plt.subplots(len(show),1,figsize=(14,3.15*len(show)),squeeze=False)
 fig.subplots_adjust(left=.19,right=.94,bottom=.09,top=.92,hspace=.75)
 norm=TwoSlopeNorm(vmin=-3,vcenter=0,vmax=3);cmap=plt.get_cmap('RdBu_r')
 for ax,sp in zip(axes[:,0],show):
  sub=dat[dat.Species.eq(sp)].set_index(['System','AMR_family'])
  for yi,sysname in enumerate(systems):
   for xi,gene in enumerate(genes):
    if (sysname,gene) not in sub.index:continue
    r=sub.loc[(sysname,gene)]; logor=np.log2(max(float(r.Odds_ratio),1e-6))
    # Use circle size to encode absolute odds ratio effect, hue for sign.
    ax.scatter(xi,yi,s=40+250*min(abs(logor),3)/3,color=cmap(norm(np.clip(logor,-3,3))),edgecolor='#293D47',lw=.6)
    if r.q<.05:ax.text(xi,yi,'*',ha='center',va='center',fontsize=12,fontweight='bold',color='white' if abs(logor)>1.3 else '#111111')
  ax.set_xlim(-.6,len(genes)-.4);ax.set_ylim(len(systems)-.5,-.6)
  ax.set_yticks(range(len(systems)));ax.set_yticklabels(systems,fontsize=9.2)
  ax.set_xticks(range(len(genes)));ax.set_xticklabels(genes,fontsize=11,fontweight='bold');ax.tick_params(length=0)
  ax.set_title(f'{label(sp)} (n={(m.Species==sp).sum()})',loc='left',fontsize=13,fontweight='bold')
 for a in axes[:,0]:
  for spine in a.spines.values():spine.set_visible(False)
 fig.text(.045,.975,'d',fontsize=23,fontweight='bold');fig.text(.080,.975,'Within-species defense–AMR gene-family co-occurrence',fontsize=19,fontweight='bold')
 fig.text(.51,.027,'Circle colour: log2 odds ratio  |  Circle area: effect magnitude  |  *: BH q < 0.05  |  Blank: insufficient counts',ha='center',fontsize=10.5)
 smappable=plt.cm.ScalarMappable(norm=norm,cmap=cmap);cb=fig.colorbar(smappable,ax=axes[:,0].tolist(),fraction=.013,pad=.01,shrink=.5);cb.set_label('log2 odds ratio (clipped at ±3)')
 save(fig,'FIGURE_3D_SPECIES_COOCCURRENCE','FIG3D_Cooccurrence_Fisher_BH')

def regress(m):
 # Poisson generalized linear model with HC3 robust uncertainty (log link).
 # Outcome = counts of non-PDC defense instances, predictor = AMR annotation count,
 # genome-size offset in Mb; eligible source dummies included when source counts >=10.
 rows=[];fit_predictions={}
 for sp,g in m.groupby('Species'):
  g=g.copy().dropna(subset=['AMR','Defense','Genome_bp'])
  n=len(g)
  if n<MIN_N:continue
  if g.AMR.nunique()<2 or g.Defense.nunique()<2:continue
  g=g[g.Genome_bp.gt(0)]
  if len(g)<MIN_N:continue
  # For n<25 only the main predictor: do not fit overparameterized sparse models.
  X=pd.DataFrame({'AMR':g.AMR.astype(float)},index=g.index)
  if len(g)>=25:
   eligible_sources=[s for s in SRC if g.Source.eq(s).sum()>=MIN_N]
   for s in eligible_sources[1:]:X['Source_'+s]=(g.Source==s).astype(float)
  X=sm.add_constant(X,has_constant='add')
  y=g.Defense.astype(float)
  offset=np.log(g.Genome_bp.astype(float)/1e6)
  try:
   res=sm.GLM(y,X,family=sm.families.Poisson(),offset=offset).fit(cov_type='HC3',maxiter=150)
   b=float(res.params['AMR']);se=float(res.bse['AMR']);p=float(res.pvalues['AMR'])
   ci=(b-1.96*se,b+1.96*se)
   rows.append([sp,len(g),b,np.exp(b),np.exp(ci[0]),np.exp(ci[1]),p,(res.pearson_chi2/max(res.df_resid,1)),len(X.columns)-1])
   xx=np.linspace(g.AMR.min(),g.AMR.max(),70)
   predX=pd.DataFrame(0.,index=range(len(xx)),columns=X.columns);predX['const']=1.;predX['AMR']=xx
   # Covariates stay at reference category, offset at median genome size.
   pred=res.get_prediction(predX,offset=np.full(len(xx),np.log(g.Genome_bp.median()/1e6))).summary_frame()
   fit_predictions[sp]=(xx,pred['mean'].to_numpy(),pred['mean_ci_lower'].to_numpy(),pred['mean_ci_upper'].to_numpy())
  except Exception as e: print('REGRESSION SKIPPED',sp,str(e))
 reg=pd.DataFrame(rows,columns=['Species','N','Beta_log','Rate_ratio_per_AMR','RR_lower95','RR_upper95','p','Pearson_dispersion','Predictor_count'])
 if not reg.empty:reg=adjust(reg)
 return reg,fit_predictions

def fig_e(m):
 out=folder('FIGURE_3E_SPECIES_REGRESSION');reg,fit=regress(m)
 reg.to_csv(out/'species_specific_poisson_robust_regression_BH.csv',index=False)
 if reg.empty:raise RuntimeError('No estimable within-species regression')
 reg=reg.set_index('Species').reindex(m.Species.value_counts().index).dropna(subset=['Rate_ratio_per_AMR']).reset_index()
 fig,(ax,axs)=plt.subplots(1,2,figsize=(20,11),gridspec_kw={'width_ratios':[.88,1.2]});fig.subplots_adjust(left=.18,right=.97,top=.90,bottom=.12,wspace=.24)
 for i,r in enumerate(reg.itertuples()):
  color='#147B82' if r.q<.05 else '#91A1AB'
  ax.plot([r.RR_lower95,r.RR_upper95],[i,i],color=color,lw=2.4,solid_capstyle='round')
  ax.scatter([r.Rate_ratio_per_AMR],[i],color=color,s=54,zorder=3,edgecolor='white',linewidth=.5)
 ax.axvline(1,color='#6A777F',ls='--',lw=1)
 ax.set_yticks(range(len(reg)));ax.set_yticklabels([f'{label(r.Species)} (n={r.N})' for r in reg.itertuples()],fontsize=11)
 ax.set_ylim(len(reg)-.5,-.7);ax.set_xlabel('Rate ratio per additional AMR annotation (95% CI)');ax.set_xscale('log')
 ax.set_title('Species-specific adjusted regression',loc='left',fontsize=14,fontweight='bold')
 # Main fitted curves on top 5 abundant estimable species; all species have forest estimates.
 main_sp=[s for s in m.Species.value_counts().index if s in fit][:5]
 for j,s in enumerate(main_sp):
  g=m[m.Species.eq(s)];x,y,ylo,yhi=fit[s]
  col=['#0C827A','#D99400','#2D9FD0','#9A6790','#53657C'][j]
  axs.plot(x,y,color=col,lw=2.1,label=label(s));axs.fill_between(x,ylo,yhi,color=col,alpha=.095)
 axs.set_xlabel('Distinct AMR gene-symbol annotations per genome');axs.set_ylabel('Fitted predicted defense-system count')
 axs.set_title('Fitted count regressions with 95% CIs',loc='left',fontsize=14,fontweight='bold')
 axs.legend(frameon=False,fontsize=10,loc='upper left',ncol=1)
 fig.text(.045,.976,'e',fontsize=24,fontweight='bold');fig.text(.08,.976,'Within-species regression of antiphage defense burden on AMR burden',fontsize=18,fontweight='bold')
 fig.text(.53,.041,'Poisson GLM, HC3-robust 95% CIs, genome-size offset; available source indicators included when estimable. All species with n ≥ 10 screened.',ha='center',fontsize=10.2)
 save(fig,'FIGURE_3E_SPECIES_REGRESSION','FIG3E_Regression_Forest_and_Fitted_Curves')
 # Individual regression panels for EVERY modelled species, not only the five main curves.
 for s in reg.Species:
  g=m[m.Species.eq(s)];x,y,lo,hi=fit[s]
  fig,ax=plt.subplots(figsize=(9,7));fig.subplots_adjust(left=.15,right=.95,top=.88,bottom=.17)
  rng=np.random.default_rng(20261107)
  ax.scatter(g.AMR+rng.uniform(-.15,.15,len(g)),g.Defense+rng.uniform(-.15,.15,len(g)),
             alpha=.22,s=13,color='#3C8F9D',edgecolor='none')
  ax.plot(x,y,color='#C1443E',lw=2.5);ax.fill_between(x,lo,hi,color='#C1443E',alpha=.14)
  r=reg[reg.Species.eq(s)].iloc[0];ax.set_title(f'{label(s)} | n={len(g)} | RR={r.Rate_ratio_per_AMR:.3f}, BH q={r.q:.3g}',fontsize=13)
  ax.set_xlabel('Distinct AMR annotations/genome');ax.set_ylabel('Predicted non-PDC defense instances/genome')
  safe=re.sub('[^A-Za-z0-9]+','_',s)
  save(fig,'FIGURE_3E_SPECIES_REGRESSION/INDIVIDUAL_SPECIES',safe+'_fitted_regression')

def main():
 if not MASTER.exists():raise FileNotFoundError(MASTER)
 OUT.mkdir(parents=True,exist_ok=True)
 m,pres,top=load()
 print('N genomes',len(m),'N species',m.Species.nunique(),'Median defense',m.Defense.median(),flush=True)
 fig_a(m,top);fig_b(m,top);fig_c(m);fig_d(m,top);fig_e(m)
 print('ALL FIVE FIGURE 3 PANELS GENERATED IN',OUT)
if __name__=='__main__':main()
