#!/usr/bin/env python3
"""Create four separate large Citrobacter One Health figures from the final master sheet."""
from pathlib import Path
from urllib.request import Request, urlopen
import os, sys, logging, warnings
import numpy as np
import pandas as pd
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.patches import Wedge, Circle, Patch
from matplotlib.lines import Line2D
from matplotlib.ticker import MaxNLocator
from matplotlib.colors import LinearSegmentedColormap
import geopandas as gpd
import pycountry
from shapely.geometry import Point

MASTER = (Path.home() / 'Citrobacter' / 'CITROBACTER_COMPACT_SUPPLEMENTARY/Citrobacter_FINAL_ONE_HEALTH_GENOMIC_MASTER_WITH_MLST_CGMLST.xlsx')
ROOT = (Path.home() / 'Citrobacter' / 'CITROBACTER_ONE_HEALTH_MAIN_FIGURES')
# For verification on another computer: set CITRO_MASTER and CITRO_OUT environment variables.
MASTER = Path(os.environ.get('CITRO_MASTER', str(MASTER)))
ROOT = Path(os.environ.get('CITRO_OUT', str(ROOT)))
CACHE = ROOT / '00_MAP_BASEDATA'
SOURCES = ['Human','Animal','Environment','Food']
C = {'Human':'#E69F00', 'Animal':'#56B4E9', 'Environment':'#009E73', 'Food':'#7F868D'}
COUNTRY_ALIASES = {'USA':'United States','United States of America':'United States',
                   'Czech Republic':'Czechia','UK':'United Kingdom','Russian Federation':'Russia',
                   'Viet Nam':'Vietnam','Republic of Korea':'South Korea'}
ISO_ALIASES={'Russia':'RUS','South Korea':'KOR','Taiwan':'TWN','Hong Kong':'HKG',
             'New Caledonia':'NCL','Tanzania':'TZA','Czechia':'CZE'}
TOP_COUNTRIES=18
TOP_SPECIES=12
MAP_URLS = [
  'https://raw.githubusercontent.com/nvkelso/natural-earth-vector/master/geojson/ne_110m_admin_0_countries.geojson',
  'https://raw.githubusercontent.com/nvkelso/natural-earth-vector/master/geojson/ne_50m_admin_0_countries.geojson',
]

def setup():
    ROOT.mkdir(parents=True, exist_ok=True)
    CACHE.mkdir(parents=True, exist_ok=True)
    logging.basicConfig(level=logging.INFO, format='%(message)s', handlers=[
        logging.StreamHandler(sys.stdout),logging.FileHandler(ROOT/'ALL_4_FIGURES_run.log',mode='w',encoding='utf-8')])
    plt.rcParams.update({'font.family':'DejaVu Sans','font.size':13,'axes.titlesize':18,
        'axes.labelsize':14,'xtick.labelsize':12,'ytick.labelsize':12,
        'figure.facecolor':'white','savefig.facecolor':'white',
        'axes.spines.top':False,'axes.spines.right':False})

def save(fig, folder, basename):
    dest=ROOT/folder
    dest.mkdir(parents=True,exist_ok=True)
    output=dest/(basename+'_600DPI.jpg')
    dpi=int(os.environ.get('CITRO_DPI','600'))
    fig.savefig(output, dpi=dpi, bbox_inches='tight', facecolor='white', pil_kwargs={'quality':93,'subsampling':0})
    plt.close(fig)
    logging.info('SAVED %s (%0.1f MB)',output,output.stat().st_size/1e6)

def clean(df):
    include=df['FINAL_INCLUDE'].astype(str).str.strip().str.lower().isin(('true','yes','1'))
    df=df.loc[include].copy()
    if df['Assembly_Accession'].duplicated().any():
        raise ValueError('Duplicate assembly accessions in included master; please audit first')
    df['Source']=df['Final_One_Health_Source'].astype('string').str.strip()
    unexpected=sorted(set(df['Source'].dropna())-set(SOURCES))
    if unexpected: raise ValueError(f'Unrecognized source categories: {unexpected}')
    df['Country']=df['Final_Country'].astype('string').str.strip().replace(COUNTRY_ALIASES)
    df['Species']=df['Species'].fillna('Unassigned Citrobacter').astype(str).str.strip()
    df['Year']=pd.to_numeric(df['Final_Collection_Year'],errors='coerce')
    logging.info('Included genomes: %s | source counts: %s',len(df),df.Source.value_counts().to_dict())
    logging.info('Countries standardized: %s | species labels: %s', df.Country.nunique(), df.Species.nunique())
    logging.info('Years: %s–%s; missing years: %s', df.Year.min(), df.Year.max(),df.Year.isna().sum())
    return df

def iso3(country):
    country=str(country)
    if country in ISO_ALIASES:return ISO_ALIASES[country]
    try:return pycountry.countries.lookup(country).alpha_3
    except LookupError:return None

def get_world():
    local=CACHE/'naturalearth_admin0.geojson'
    if not local.exists():
        errors=[]
        for url in MAP_URLS:
            try:
                logging.info('Downloading Natural Earth country boundaries: %s',url)
                req=Request(url,headers={'User-Agent':'Mozilla/5.0 (Scientific Figure Generation)'})
                with urlopen(req,timeout=40) as response:
                    payload=response.read()
                if len(payload)<100000:raise RuntimeError('Unexpectedly small geography download')
                local.write_bytes(payload)
                break
            except Exception as exc:errors.append(str(exc))
        if not local.exists():
            raise RuntimeError('World-map base geography could not be downloaded. Connect to the internet and rerun. '+ ' ; '.join(errors))
    try:
        world=gpd.read_file(local)
    except Exception as exc:
        local.unlink(missing_ok=True)
        raise RuntimeError('Downloaded world map could not be read; rerun to download again') from exc
    namecol=next((x for x in ['ADMIN','NAME','name','SOVEREIGNT'] if x in world.columns),None)
    if namecol is None:raise ValueError('Natural Earth country name field missing')
    codecol=next((x for x in ['ADM0_A3','ISO_A3','SOV_A3','iso_a3'] if x in world.columns),None)
    if codecol is None:raise ValueError('Natural Earth ISO code field missing')
    world=world[[namecol,codecol,'geometry']].rename(columns={namecol:'Map_Name',codecol:'ISO3'})
    world=world[(world.geometry.notna()) & (~world.Map_Name.astype(str).str.contains('Antarctica',case=False))].copy()
    world=world.to_crs('EPSG:4326')
    return world

def country_positions(df, world):
    lookup={str(v):geom for v,geom in zip(world.ISO3,world.geometry)}
    rows=[]
    for country in sorted(df.Country.dropna().unique()):
        code=iso3(country)
        geom=lookup.get(code)
        if geom is None:
            rows.append((country,code,np.nan,np.nan,'UNMATCHED'))
            continue
        if geom.geom_type=='MultiPolygon':
            geom=max(geom.geoms,key=lambda p:p.area)
        p=geom.representative_point()
        rows.append((country,code,float(p.x),float(p.y),'MATCHED'))
    positions=pd.DataFrame(rows,columns=['Country','ISO3','Longitude','Latitude','Map_Status'])
    # Tiny states absent from Natural Earth at 110m; mark instead of silently losing.
    # Fixed standard geographic reference points are used only for mapping these territories.
    special={'Singapore':(103.8198,1.3521),'Hong Kong':(114.1694,22.3193),
             'New Caledonia':(165.6180,-20.9043),'Taiwan':(120.9605,23.6978),
             'France':(2.2137,46.2276),'Norway':(8.4689,60.4720),'Turkey':(35.2433,38.9637)}
    for name,(x,y) in special.items():
        m=(positions.Country==name)&(positions.Map_Status=='UNMATCHED')
        if m.any():
            positions.loc[m,['Longitude','Latitude','Map_Status']]=[x,y,'REFERENCE_POINT']
    return positions

def draw_base(ax,world,extent=None):
    world.plot(ax=ax,facecolor='#F2F5F7',edgecolor='#BCC6CE',linewidth=.40,zorder=1)
    ax.set_xlim(-175,190);ax.set_ylim(-58,83)
    if extent: ax.set_xlim(extent[0],extent[1]);ax.set_ylim(extent[2],extent[3])
    ax.set_aspect('auto');ax.set_axis_off()

def draw_pies(ax, points, sizefactor=1, minradius=0.9, maxradius=8, alpha=.95):
    for _,row in points.sort_values('N').iterrows():
        x,y=row.Longitude,row.Latitude
        if not np.isfinite(x) or not np.isfinite(y): continue
        r=(0.72+0.33*np.sqrt(row.N))*sizefactor
        r=np.clip(r,minradius,maxradius)
        theta=90.0
        for s in SOURCES:
            n=row[s]
            if n<=0: continue
            sweep=360.0*n/row.N
            w=Wedge((x,y),r,theta,theta+sweep,facecolor=C[s],edgecolor='white',linewidth=.22,alpha=alpha,zorder=6)
            ax.add_patch(w)
            theta+=sweep
        ax.add_patch(Circle((x,y),r,fill=False,edgecolor='#263744',linewidth=.38,zorder=7))

def fig1(df):
    folder='FIGURE_01_WORLD_MAP'
    (ROOT/folder).mkdir(parents=True,exist_ok=True)
    world=get_world()
    positions=country_positions(df,world)
    counts=pd.crosstab(df.Country,df.Source).reindex(columns=SOURCES,fill_value=0)
    counts['N']=counts.sum(axis=1)
    pts=counts.reset_index().merge(positions,on='Country',how='left')
    pts.to_csv(ROOT/folder/'FIG01_country_map_audit.csv',index=False)
    missing=pts.loc[~pts.Map_Status.isin(['MATCHED','REFERENCE_POINT']),'Country'].tolist()
    if missing:
        logging.warning('Map unmatched countries: %s',missing)
        raise RuntimeError('Some countries are not geolocated. See FIG01_country_map_audit.csv; fix before publication.')
    fig=plt.figure(figsize=(22,11.8),layout=None)
    ax=fig.add_axes([.035,.12,.94,.73])
    draw_base(ax,world)
    draw_pies(ax,pts,sizefactor=.85,maxradius=8.5)
    fig.text(.04,.94,'Global distribution of Citrobacter genomes across One Health sources',fontsize=23,fontweight='bold')
    fig.text(.04,.895,f'{len(df):,} genomes  |  {df.Country.nunique()} standardized countries  |  Each pie: source composition; circle area scales with genome count',fontsize=14,color='#46505A')
    handles=[Patch(facecolor=C[s],label=s) for s in SOURCES]
    fig.legend(handles=handles,loc='lower center',bbox_to_anchor=(.47,.045),ncol=4,frameon=False,fontsize=15)
    # Sizes are proportional to sqrt(N), so area reflects counts approximately.
    ax.text(.99,.02,'Countries are represented by approximate geographic locations;\nlarge pies can overlap in densely sampled regions.',transform=ax.transAxes,
            ha='right',va='bottom',fontsize=11,color='#46505A')
    save(fig,folder,'FIG01_Global_Map_OneHealth_Pie_Bubbles')
    # A second large Europe-focused map to resolve dense country labels/overlaps.
    fig2,ax2=plt.subplots(figsize=(17,13))
    draw_base(ax2,world,extent=(-13,38,34,72))
    euro=pts[pts.Longitude.between(-13,38)&pts.Latitude.between(34,72)]
    draw_pies(ax2,euro,sizefactor=.26,minradius=.25,maxradius=2.0)
    ax2.set_title('Geographic detail: European Citrobacter genome collection',loc='left',pad=18,fontsize=22,fontweight='bold')
    fig2.legend(handles=handles,loc='lower center',bbox_to_anchor=(.50,.04),ncol=4,frameon=False,fontsize=14)
    save(fig2,folder,'FIG01_Supplementary_Europe_Inset')

def fig2(df):
    folder='FIGURE_02_COUNTRY_SOURCE_COMPOSITION'
    (ROOT/folder).mkdir(parents=True,exist_ok=True)
    tab=pd.crosstab(df.Country,df.Source).reindex(columns=SOURCES,fill_value=0)
    tab['Total']=tab.sum(axis=1)
    tab=tab.sort_values('Total',ascending=False)
    tab.to_csv(ROOT/folder/'FIG02_country_by_source_counts.csv')
    t=tab.head(TOP_COUNTRIES).iloc[::-1]
    fig,ax=plt.subplots(figsize=(17,13))
    left=np.zeros(len(t))
    for s in SOURCES:
        vals=t[s].values
        ax.barh(np.arange(len(t)),vals,left=left,color=C[s],height=.74,edgecolor='white',linewidth=.7,label=s)
        left+=vals
    mx=t.Total.max()
    for i,n in enumerate(t.Total):ax.text(n+mx*.016,i,f'{n:,}',va='center',fontweight='bold',fontsize=12)
    ax.set_yticks(np.arange(len(t)),labels=t.index,fontsize=13)
    ax.set_xlim(0,mx*1.13)
    ax.set_xlabel('Number of publicly available genomes',fontweight='bold')
    ax.set_title('Country-level distribution of Citrobacter genomes by One Health source',loc='left',fontsize=21,pad=16,fontweight='bold')
    ax.grid(axis='x',alpha=.16);ax.set_axisbelow(True)
    ax.legend(loc='lower right',ncol=2,frameon=False,fontsize=13)
    fig.subplots_adjust(left=.22,right=.96,top=.92,bottom=.08)
    save(fig,folder,'FIG02_Country_OneHealth_Stacked_Counts')
    # Percentage alternative, retained for figure selection.
    t_pct=t[SOURCES].div(t.Total,axis=0)*100
    fig,ax=plt.subplots(figsize=(17,13));left=np.zeros(len(t))
    for s in SOURCES:
        ax.barh(np.arange(len(t)),t_pct[s],left=left,color=C[s],height=.74,edgecolor='white',linewidth=.7,label=s)
        left+=t_pct[s].values
    ax.set_yticks(np.arange(len(t)),labels=[f'{c}  (n={int(n)})' for c,n in zip(t.index,t.Total)],fontsize=12)
    ax.set_xlim(0,100);ax.set_xlabel('Share of genomes within each country (%)',fontweight='bold')
    ax.set_title('Country-level One Health source composition (within-country proportions)',loc='left',fontsize=21,pad=16,fontweight='bold')
    ax.legend(ncol=4,loc='lower center',bbox_to_anchor=(.5,-.09),frameon=False)
    ax.grid(axis='x',alpha=.18);ax.set_axisbelow(True)
    fig.subplots_adjust(left=.26,right=.97,top=.92,bottom=.13)
    save(fig,folder,'FIG02_Alternative_Country_OneHealth_Percentages')

def fig3(df):
    folder='FIGURE_03_SPECIES_DISTRIBUTION'
    (ROOT/folder).mkdir(parents=True,exist_ok=True)
    selected_species=df.Species.value_counts().head(TOP_SPECIES).index.tolist()
    selected_countries=df.Country.value_counts().head(TOP_COUNTRIES).index.tolist()
    species_colors=plt.get_cmap('tab20').colors
    color_dict={s:species_colors[i] for i,s in enumerate(selected_species)}
    tab=pd.crosstab(df.Species,df.Country)
    sub=tab.reindex(index=selected_species,columns=selected_countries,fill_value=0)
    sub.to_csv(ROOT/folder/'FIG03_species_by_country_counts.csv')
    # Bubble area gives counts; bubble color distinguishes species.
    fig,ax=plt.subplots(figsize=(21,12.5))
    nmax=max(1,int(sub.values.max()))
    for iy,s in enumerate(selected_species):
        vals=sub.loc[s].values.astype(float)
        sel=vals>0
        if not np.any(sel):continue
        xx=np.arange(len(selected_countries))[sel]
        yy=np.full(len(xx),iy)
        sizes=60+1550*np.sqrt(vals[sel]/nmax)
        ax.scatter(xx,yy,s=sizes,c=[color_dict[s]],alpha=.88,edgecolor='white',linewidth=.65,zorder=3)
        for x,n in zip(xx,vals[sel]):
            if n>=5:ax.text(x,iy,str(int(n)),ha='center',va='center',fontsize=9,fontweight='bold',color='#20242A',zorder=4)
    ax.set_xticks(range(len(selected_countries)),selected_countries,rotation=48,ha='right',fontsize=12)
    ax.set_yticks(range(len(selected_species)),selected_species,fontsize=12,fontstyle='italic')
    ax.set_ylim(len(selected_species)-.7,-.7)
    ax.set_xlim(-.7,len(selected_countries)-.3)
    ax.set_axisbelow(True);ax.grid(color='#E4EAF0',lw=.7)
    ax.set_title('Geographical distribution of major Citrobacter species',loc='left',fontsize=22,pad=17,fontweight='bold')
    ax.text(0,1.015,'Bubble area indicates genome count; species are assigned distinct colours. Numbers displayed for cells with ≥5 genomes.',
            transform=ax.transAxes,fontsize=12,color='#46505A')
    for val in [10,100,500]:
        ax.scatter([],[],s=60+1550*np.sqrt(val/nmax),c='#8794A1',alpha=.6,edgecolor='white',label=f'{val} genomes')
    ax.legend(title='Bubble size',loc='upper left',bbox_to_anchor=(1.005,1.005),frameon=False,labelspacing=2,fontsize=12)
    fig.subplots_adjust(left=.19,right=.85,bottom=.22,top=.88)
    save(fig,folder,'FIG03_Species_by_Country_Bubble_Matrix')
    # Alternative: species-source count matrix, with source colours.
    cross=pd.crosstab(df.Species,df.Source).reindex(index=selected_species,columns=SOURCES,fill_value=0)
    cross.to_csv(ROOT/folder/'FIG03_species_by_source_counts.csv')
    fig,ax=plt.subplots(figsize=(15,12))
    y=np.arange(len(cross));left=np.zeros(len(cross))
    for s in SOURCES:
        vals=cross[s].values
        ax.barh(y,vals,left=left,color=C[s],height=.72,edgecolor='white',label=s)
        left+=vals
    ax.set_yticks(y,cross.index,fontsize=13,fontstyle='italic')
    ax.invert_yaxis();ax.set_xlabel('Number of genomes',fontweight='bold')
    ax.set_title('Major Citrobacter species across One Health sources',fontsize=21,loc='left',fontweight='bold',pad=18)
    ax.legend(frameon=False,ncol=4,loc='lower center',bbox_to_anchor=(.50,-.12))
    ax.grid(axis='x',alpha=.15);ax.set_axisbelow(True)
    fig.subplots_adjust(left=.27,right=.97,top=.91,bottom=.15)
    save(fig,folder,'FIG03_Alternative_Species_by_Source')

def fig4(df):
    folder='FIGURE_04_TEMPORAL_TRENDS'
    (ROOT/folder).mkdir(parents=True,exist_ok=True)
    dy=df.dropna(subset=['Year']).copy()
    dy['Year']=dy.Year.astype(int)
    if len(dy)==0:raise ValueError('No valid collection-year data')
    tab=pd.crosstab(dy.Year,dy.Source).reindex(columns=SOURCES,fill_value=0)
    years=np.arange(int(tab.index.min()),int(tab.index.max())+1)
    tab=tab.reindex(years,fill_value=0)
    tab.index.name='Collection_Year'
    tab.to_csv(ROOT/folder/'FIG04_year_source_counts.csv')
    fig,ax=plt.subplots(figsize=(20,10))
    for s in SOURCES:
        ax.plot(years,tab[s].values,color=C[s],lw=3.2,marker='o',markersize=4.5,label=s)
    ax.set_title('Temporal distribution of sampled Citrobacter genomes by One Health source',fontsize=22,fontweight='bold',loc='left',pad=20)
    ax.set_xlabel('Year of sample collection',fontweight='bold')
    ax.set_ylabel('Number of available genomes',fontweight='bold')
    ax.set_xlim(years.min(),years.max())
    ax.grid(axis='y',alpha=.17)
    ax.legend(frameon=False,ncol=4,fontsize=15,loc='upper left')
    ax.xaxis.set_major_locator(MaxNLocator(nbins=12,integer=True))
    fig.subplots_adjust(left=.09,right=.98,top=.88,bottom=.13)
    save(fig,folder,'FIG04_Yearly_Source_Counts')
    # Alternative: yearwise species mix, avoiding any suggestion of incidence.
    top=df.Species.value_counts().head(5).index.tolist()
    d=dy.copy();d['Species_group']=np.where(d.Species.isin(top),d.Species,'Other Citrobacter')
    st=pd.crosstab(d.Year,d.Species_group).reindex(years,fill_value=0)
    species_order=top+['Other Citrobacter']
    st=st.reindex(columns=species_order,fill_value=0)
    st.index.name='Collection_Year'
    st.to_csv(ROOT/folder/'FIG04_year_species_counts.csv')
    fig,ax=plt.subplots(figsize=(20,10))
    pal=['#0072B2','#009E73','#E69F00','#D55E00','#56B4E9','#A4A4A4']
    ax.stackplot(years,[st[s].values for s in species_order],labels=species_order,colors=pal,alpha=.9)
    ax.set_title('Temporal composition of the major Citrobacter species',fontsize=22,fontweight='bold',loc='left',pad=20)
    ax.set_xlabel('Year of sample collection',fontweight='bold');ax.set_ylabel('Number of available genomes',fontweight='bold')
    ax.set_xlim(years.min(),years.max());ax.grid(axis='y',alpha=.15)
    ax.xaxis.set_major_locator(MaxNLocator(nbins=12,integer=True))
    ax.legend(loc='upper left',frameon=False,ncol=2,fontsize=12)
    fig.subplots_adjust(left=.09,right=.98,top=.88,bottom=.13)
    save(fig,folder,'FIG04_Alternative_Yearly_Species_Stackplot')

def main():
    setup()
    logging.info('INPUT: %s',MASTER)
    logging.info('OUTPUT ROOT: %s',ROOT)
    if not MASTER.exists():raise FileNotFoundError(MASTER)
    use=['Assembly_Accession','FINAL_INCLUDE','Final_Country','Final_Collection_Year','Final_One_Health_Source','Species']
    df=pd.read_excel(MASTER,sheet_name='FINAL_INTEGRATED_MASTER',usecols=use)
    df=clean(df)
    with pd.ExcelWriter(ROOT/'FIGURES_01_TO_04_DATA_AUDIT.xlsx') as wr:
        df[['Assembly_Accession','Country','Species','Source','Year']].to_excel(wr,sheet_name='Included_Genomes',index=False)
        df.Source.value_counts().rename('Genomes').to_excel(wr,sheet_name='Sources')
        df.Country.value_counts().rename('Genomes').to_excel(wr,sheet_name='Countries')
        df.Species.value_counts().rename('Genomes').to_excel(wr,sheet_name='Species')
    for title,func in [('FIGURE 1: WORLD MAP',fig1),('FIGURE 2: COUNTRY-SOURCE',fig2),('FIGURE 3: SPECIES',fig3),('FIGURE 4: TEMPORAL',fig4)]:
        logging.info('\n%s',title)
        func(df)
    logging.info('\nSUCCESS: All four figure groups created. Originals unchanged.')
    logging.info('IMPORTANT: Public genome counts are sampling availability, not clinical incidence or prevalence.')
if __name__=='__main__':
    main()
