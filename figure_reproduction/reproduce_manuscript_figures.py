from pathlib import Path
import argparse, json
import numpy as np
import pandas as pd
from scipy import stats
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.colors import TwoSlopeNorm

ROOT=Path(__file__).resolve().parent
DATA=ROOT/'data'
BLUE='#064cf5'; RED='#f01620'; GRAY='#8b8b8b'; BLACK='#111111'
plt.rcParams.update({'font.family':'sans-serif','font.sans-serif':['Arial','Liberation Sans','DejaVu Sans'],'font.size':12,'axes.titlesize':15,
 'axes.labelsize':12,'axes.linewidth':1.1,'xtick.labelsize':11,'ytick.labelsize':11,'legend.fontsize':10,'axes.spines.top':False,'axes.spines.right':False,
 'legend.frameon':False,'figure.facecolor':'white','pdf.fonttype':42,'svg.fonttype':'none'})
def csv(name): return pd.read_csv(DATA/(name+'.csv'))
def panel(ax,letter,title):
    ax.set_title(f'({letter})  {title}',loc='left',fontweight='bold',pad=12)
def ci(x):
    x=np.asarray(x,float); m=x.mean(); h=stats.t.ppf(.975,len(x)-1)*stats.sem(x)
    return m,m-h,m+h
def summary(x):
    x=np.asarray(x,float); m,l,h=ci(x); return {'n':len(x),'mean':m,'sd':x.std(ddof=1),'ci95':[l,h],'p':stats.ttest_1samp(x,0).pvalue,'dz':m/x.std(ddof=1)}
def holm(p):
    p=np.asarray(p); i=np.argsort(p); out=np.empty(len(p));out[i]=np.minimum(1,np.maximum.accumulate(p[i]*(len(p)-np.arange(len(p)))));return out
def meanmark(ax,x,y):
    m,l,h=ci(y);ax.errorbar(x,m,yerr=[[m-l],[h-m]],fmt='o',mfc='white',mec=BLACK,color=BLACK,capsize=4,zorder=6)
def paired(ax,a,b,ylabel):
    for x,y in zip(a,b):ax.plot([0,1],[x,y],color=GRAY,lw=1,alpha=.8)
    ax.scatter(np.zeros(len(a)),a,color=BLUE,s=22,zorder=3);ax.scatter(np.ones(len(b)),b,color=RED,s=22,zorder=3)
    ax.plot([0,1],[np.mean(a),np.mean(b)],color=BLACK,lw=1.5)
    meanmark(ax,0,a);meanmark(ax,1,b);ax.set(xticks=[0,1],xticklabels=['Non-HCS','HCS'],ylabel=ylabel,xlim=(-.3,1.3))
def violin(ax, groups, labels, ylabel):
    parts=ax.violinplot(groups,showextrema=False,widths=.62)
    for body in parts['bodies']:body.set_facecolor('#c3ced9');body.set_edgecolor(GRAY);body.set_alpha(.65)
    for k,v in enumerate(groups,1):
        v=np.asarray(v);j=np.linspace(-.12,.12,len(v))
        ax.scatter(k+j,v,c=np.where(v<0,BLUE,RED),s=25,zorder=4);meanmark(ax,k+.24,v)
    ax.axhline(0,color=GRAY,ls='--',lw=1);ax.set(xticks=range(1,len(groups)+1),xticklabels=labels,ylabel=ylabel,xlim=(.5,len(groups)+.5))
def matrix(d, ids, col):
    assert len(ids)==len(set(ids)); index={v:i for i,v in enumerate(ids)};m=np.full((len(ids),len(ids)),np.nan)
    seen=set()
    for a,b,w in d[['Contact_i','Contact_j',col]].itertuples(index=False,name=None):
        i,j=index[a],index[b]; key=tuple(sorted((i,j)))
        assert i!=j and key not in seen and np.isfinite(w)
        seen.add(key);m[i,j]=m[j,i]=w
    assert len(seen)==len(ids)*(len(ids)-1)//2
    return m
def save(fig,name):
    for ext in FORMATS:fig.savefig(OUT/f'{name}.{ext}',dpi=DPI,bbox_inches='tight',pad_inches=.12)
    plt.close(fig)
def axes_grid(*args,**kwargs):return plt.subplots(*args,layout='constrained',**kwargs)
from matplotlib.patches import Ellipse, FancyBboxPatch
from matplotlib.lines import Line2D
from matplotlib.ticker import MultipleLocator, FormatStrFormatter
from matplotlib import colormaps

def pformat(p):
    if p>=.001:return f'{p:.3f}'
    x=int(np.floor(np.log10(p)));return rf'${p/10**x:.2f}\times10^{{{x}}}$'
def top(ax,label,title):
    ax.axis('off');ax.text(0,.60,f'({label})  {title}',transform=ax.transAxes,fontsize=15,fontweight='bold',ha='left',va='center')
def multiaxes(fig,cell,label,title,ratios):
    sg=cell.subgridspec(2,len(ratios),height_ratios=[.14,1],width_ratios=ratios)
    top(fig.add_subplot(sg[0,:]),label,title)
    return sg
def points(ax,x,y,color):
    ax.scatter(x,y,color=color,s=37,zorder=5)
def mark(ax,x,v):
    m,l,h=ci(v);ax.errorbar(x,m,yerr=[[m-l],[h-m]],fmt='o',mfc='white',mec='black',mew=1.3,ms=7,color='black',capsize=5,zorder=8,lw=1.4)
def fullviolin(ax,vals,positions,colors):
    parts=ax.violinplot(vals,positions=positions,widths=.64,showextrema=False,points=160)
    for k,(body,c,v,x) in enumerate(zip(parts['bodies'],colors,vals,positions)):
        body.set_facecolor(c);body.set_edgecolor(c);body.set_alpha(.19)
        offset=np.sin(np.arange(len(v))*2.4)*.12
        points(ax,x+offset,v,c);mark(ax,x,v)
    ax.axhline(0,color=GRAY,ls='--',lw=1.2)
def raincloud(ax,v,side='left',negative_blue=False):
    v=np.asarray(v,float);y=np.linspace(v.min(),v.max(),160);density=stats.gaussian_kde(v)(y);density=density/density.max()*.42
    sign=-1 if side=='left' else 1
    ax.fill_betweenx(y,0,sign*density,color=RED,alpha=.18)
    ax.plot(sign*density,y,color=RED,alpha=.50,lw=1)
    jitter=np.sin(np.arange(len(v))*2.4)*.13-sign*.13
    points(ax,jitter,v,np.where(v<0,BLUE,RED) if negative_blue else RED)
    mark(ax,1.05,v);ax.axhline(0,color=GRAY,ls='--',lw=1.1)
    ax.set(xticks=[0,1.05],xticklabels=[f'Patients\n($n$ = {len(v)})','Mean\n(95% CI)'],xlim=(-.55,1.8))
def graph(ax,positions,edges,colors,sizes=None):
    pos=np.asarray(positions);sizes=np.full(len(pos),100) if sizes is None else sizes
    for i,j,w,c in edges:ax.plot(pos[[i,j],0],pos[[i,j],1],lw=w,color=c,zorder=1)
    ax.scatter(pos[:,0],pos[:,1],s=sizes,c=colors,edgecolors='white',linewidths=.55,zorder=2)
    ax.set_aspect('equal');ax.axis('off')
def paired_style(ax,a,b,ylabel,limit=None):
    a,b=np.asarray(a),np.asarray(b)
    for x,y in zip(a,b):ax.plot([0,1],[x,y],color='#929292',lw=.9,zorder=1)
    points(ax,np.zeros(len(a)),a,BLUE);points(ax,np.ones(len(b)),b,RED)
    mark(ax,0,a);mark(ax,1,b)
    ax.text(-.12,a.mean(),f'{a.mean():.2f}%',color=BLUE,fontweight='bold',ha='right',va='center',fontsize=13)
    ax.text(1.12,b.mean(),f'{b.mean():.2f}%',color=RED,fontweight='bold',ha='left',va='center',fontsize=13)
    ax.set(xticks=[0,1],xticklabels=['Non-HCS','HCS'],ylabel=ylabel,xlim=(-.65,1.65))
    if limit:ax.set_ylim(*limit)

def fig2():
    x=pd.read_excel(DATA/'Figure_2A_Data_Fixed.xlsx',sheet_name=None)
    t=x['01_Temporal_Data'].copy()
    assert t.groupby('Patient').size().eq(32).all() and t.Patient.nunique()==15
    assert t.groupby('Patient').Time_h.nunique().eq(32).all()
    t=t.sort_values(['Patient','Time_h']);t['bin']=t.groupby('Patient').cumcount();t['center']=-7.875+.25*t.bin
    for s in ['Control','Preictal']:
        n=t['N_valid_'+s];h=t['N_HCS_'+s]
        assert ((n>0)&(n<=1500)&(h>=0)&(h<=n)&(n%1==0)&(h%1==0)).all()
        t['HCS_'+s]=100*h/n
        assert t['Entropy_'+s].between(0,1).all()
    tab=csv('table2_contrasts');a,b,c=[tab.iloc[:,i].to_numpy(float) for i in (1,2,3)]
    comp=t.groupby('Patient').agg({'HCS_Control':'mean','HCS_Preictal':'mean','Entropy_Control':'mean','Entropy_Preictal':'mean'})
    last=t[t.bin>=24].groupby('Patient')[['Entropy_Control','Entropy_Preictal']].mean()
    e=pd.DataFrame({'hcs':comp.HCS_Preictal-comp.HCS_Control,'e8':comp.Entropy_Preictal-comp.Entropy_Control,'e2':last.Entropy_Preictal-last.Entropy_Control}).loc[tab.Patient]
    AUDIT['figure2']={'table2':{k:summary(v) for k,v in zip(['hcs','e8','e2'],[a,b,c])},'excel':{k:summary(e[k]) for k in e},'max_abs_patient_difference':dict(zip(e.columns,np.max(np.abs(e.values-np.column_stack([a,b,c])),axis=0)))}
    hp=holm([summary(v)['p'] for v in [a,b,c]]);he=holm([summary(e[k])['p'] for k in e])
    AUDIT['figure2']['table2_holm']=hp.tolist();AUDIT['figure2']['excel_holm']=he.tolist()
    def trajectory(ax,var,prob=False,legend=False):
        scale=.01 if prob and var=='HCS' else 1
        for s,color,name in [('Control',BLUE,'Day before seizure'),('Preictal',RED,'Seizure day')]:
            z=t.groupby('center')[var+'_'+s];m=z.mean()*scale;h=stats.t.ppf(.975,14)*z.sem()*scale
            ax.plot(m.index,m,color=color,label=name,lw=1.65);ax.fill_between(m.index,m-h,m+h,color=color,alpha=.17,lw=0)
        ax.set(xlim=(-8,0),xlabel='Time before seizure onset (h)',ylabel='Centrality entropy' if var=='Entropy' else ('HCS probability' if prob else 'HCS probability (%)'),xticks=np.arange(-8,1))
        if var=='Entropy':ax.text(.03,.04,rf'ΔEntropy (8 h) = {e.e8.mean():.3f}, $p$ = {summary(e.e8)["p"]:.3f}'+'\n'+rf'ΔEntropy (2 h) = {e.e2.mean():.3f}, $p_{{Holm}}$ = {pformat(he[2])}',transform=ax.transAxes,va='bottom',fontsize=10)
        else:ax.text(.03,.96,rf'ΔHCS (8 h) = +{e.hcs.mean():.2f} pp'+'\n'+rf'{(e.hcs>0).sum()}/15 positive, $p_{{Holm}}$ = {pformat(he[0])}',transform=ax.transAxes,va='top',fontsize=10)
        # Keep the real trajectories (including negative HCS slope); no smoothing.
        ax.margins(y=.22)
        if legend:ax.legend(loc='lower left',bbox_to_anchor=(0,.20 if var=='Entropy' else 0))
    f=plt.figure(figsize=(14.2,9),layout='constrained');g=f.add_gridspec(2,2,width_ratios=[1,1.23])
    ax=f.add_subplot(g[0,0]);panel(ax,'a','Centrality entropy');trajectory(ax,'Entropy')
    sg=g[0,1].subgridspec(3,4,height_ratios=[.16,1,.15],width_ratios=[1.55,1,1,.08]);top(f.add_subplot(sg[0,:]),'b','Network-state characterization in P1')
    ax=f.add_subplot(sg[1,0]);d=x['03_Node_Centrality'];ids=sorted(d.Contact_ID.unique(),key=lambda s:int(s[1:]));mat=x['05_Connectivity'];means=[]
    for state,weight,color in [('S2','Weight_nonHCS',BLUE),('S3','Weight_HCS',RED)]:
        q=d[d.State_ID==state].set_index('Contact_ID').loc[ids];ax.plot(np.arange(1,len(ids)+1),q.Eigenvector_centrality,color=color,lw=1.15,label=state+(' (non-HCS)' if state=='S2' else ' (HCS)'))
        m=matrix(mat,ids,weight);means.append(float(np.nanmean(m)))
        axm=f.add_subplot(sg[1,1 if state=='S2' else 2]);np.fill_diagonal(m,0);im=axm.imshow(m,cmap='viridis',vmin=0,vmax=1,interpolation='nearest');axm.set_title(state+'\n'+('(non-HCS)' if state=='S2' else '(HCS)'),fontweight='bold',fontsize=12);axm.set_xticks([]);axm.set_yticks([])
    f.colorbar(im,cax=f.add_subplot(sg[1,3]));ax.set(xlabel='Contact (1–96)',ylabel='Centrality');ax.legend(loc='upper right',fontsize=8)
    footer=f.add_subplot(sg[2,:]);footer.axis('off');footer.text(.5,.5,f'Mean connectivity: S2 {means[0]:.5f}   S3 {means[1]:.5f}   Ratio {means[1]/means[0]:.2f}×',ha='center',va='center',fontsize=10)
    ax=f.add_subplot(g[1,0]);panel(ax,'c','Entropy–HCS relationship');r,p=stats.pearsonr(b,a);xx=np.linspace(b.min(),b.max());ax.plot(xx,np.polyval(np.polyfit(b,a,1),xx),ls='--',color='black',lw=1.2);points(ax,b,a,np.where(a<0,RED,BLUE))
    for name,xv,yv in zip(tab.Patient,b,a):
        if yv<0:ax.annotate(name,(xv,yv),xytext=(-5,8),textcoords='offset points',ha='right')
    ax.set(xlabel='ΔEntropy (8 h)',ylabel='ΔHCS probability (pp)');ax.text(.97,.97,rf'$r$ = {r:.3f}'+'\n'+rf'$p$ = {pformat(p)}',transform=ax.transAxes,ha='right',va='top');ax.text(.03,.04,'$n$ = 15 patients\nTable 2 contrasts',transform=ax.transAxes,fontsize=10)
    ax=f.add_subplot(g[1,1]);panel(ax,'d','HCS probability');trajectory(ax,'HCS');ax.legend(loc='lower left')
    save(f,'Figure_2A')
    f,ax=axes_grid(2,2,figsize=(13,9.4));panel(ax[0,0],'a','Cohort-level centrality entropy');trajectory(ax[0,0],'Entropy',legend=True);panel(ax[0,1],'b','Cohort-level HCS probability');trajectory(ax[0,1],'HCS',True,True)
    z=ax[1,0];panel(z,'c','Distribution of entropy contrasts');fullviolin(z,[b,c],[1,2],[BLUE,RED]);z.set(xticks=[1,2],xticklabels=['Full 8 h','Final 2 h'],ylabel='Δ centrality entropy',xlim=(.4,2.6));z.text(1,-.27,f'Mean = {b.mean():.4f}\n$p$ = {summary(b)["p"]:.3f}',ha='center',va='top',fontsize=11);z.text(2,-.27,rf'Mean = {c.mean():.4f}'+'\n'+rf'$p_{{Holm}}$ = {pformat(hp[2])}',ha='center',va='top',fontsize=11);z.set_ylim(-.32,.19)
    z=ax[1,1];panel(z,'d','Distribution of HCS contrasts');fullviolin(z,[a],[1],[RED]);z.set(xticks=[],ylabel='Δ HCS probability (pp)',xlim=(.5,2.6),ylim=(-10,21));m,l,h=ci(a);z.text(1.48,9,rf'Δ = +{m:.2f} pp'+'\n'+f'95% CI [{l:.2f}, {h:.2f}]\n{(a>0).sum()}/15 positive\n'+rf'$p_{{Holm}}$ = {pformat(hp[0])}',va='center',fontsize=11)
    save(f,'Figure_2B')

def fig3():
    d=csv('table3_interactions');v=d.iloc[:,1].to_numpy()*1000;AUDIT['figure3']=summary(v/1000)
    f=plt.figure(figsize=(14,9),layout='constrained');g=f.add_gridspec(2,2)
    sg=multiaxes(f,g[0,0],'a','SOZ-related functional network organization',[1,1,.07])
    pos=np.array([[-.6,.2],[-.98,-.3],[-.2,-.48],[.15,.06],[-.6,.95],[.55,.9],[1,.2],[.8,-.65],[.25,-.85],[-.75,-.95],[-1.15,.55]])
    links=[(0,1),(0,2),(0,3),(0,4),(0,10),(1,2),(1,9),(1,10),(2,3),(2,9),(2,8),(3,4),(3,5),(3,6),(3,8),(4,5),(4,10),(5,6),(5,7),(6,7),(7,8),(8,9)]
    ed=[(i,j,1.2,GRAY) for i,j in links];colors=[RED]*4+[BLUE]*7
    a=f.add_subplot(sg[1,0]);graph(a,pos,ed,colors);a.add_patch(Ellipse((-.40,-.15),1.5,1.2,fill=True,facecolor='#ffdddd',alpha=.4,edgecolor=RED,linestyle='--',zorder=0));a.text(.5,.03,'SOZ (n = 4)  ·  non-SOZ (n = 7)\nSchematic',transform=a.transAxes,ha='center',fontsize=10)
    # explicitly illustrative block matrix, not patient data
    m=np.full((11,11),.18);m[:4,:4]=.8;m[4:,4:]=.34;np.fill_diagonal(m,0)
    a=f.add_subplot(sg[1,1]);im=a.imshow(m,cmap='viridis',vmin=0,vmax=1,interpolation='nearest');a.axhline(3.5,color='white');a.axvline(3.5,color='white');a.set(xticks=[1.5,7],xticklabels=['SOZ','Non-SOZ'],yticks=[],xlabel='Illustrative matrix');a.xaxis.tick_top();f.colorbar(im,cax=f.add_subplot(sg[1,2]))
    sg=multiaxes(f,g[0,1],'b','State-dependent nodal recruitment',[1,1])
    for k in range(2):
        a=f.add_subplot(sg[1,k]);graph(a,pos,ed,colors,[250 if k and i<4 else 100 for i in range(len(pos))]);a.set_title(['Non-HCS','HCS'][k],fontweight='bold');a.text(.5,.02,'Schematic',ha='center',transform=a.transAxes,fontsize=10)
    a=f.add_subplot(g[1,0]);panel(a,'c','SOZ-by-state interaction');raincloud(a,v,negative_blue=True);a.set_ylabel('Interaction (×$10^{-3}$)');m,l,h=ci(v);a.text(.98,.97,f'Mean = +{m:.2f} × $10^{{-3}}$\n95% CI [{l:.2f}, {h:.2f}]\n$p$ = {summary(v)["p"]:.4f}',transform=a.transAxes,ha='right',va='top');a.set_ylim(-1,3.2)
    a=f.add_subplot(g[1,1]);panel(a,'d','Interindividual interaction profile');a.axhspan(l,h,color=RED,alpha=.13,label=f'95% CI [{l:.2f}, {h:.2f}]');a.axhline(m,color=RED,ls='--',label=f'Cohort mean ({m:.2f})');a.axhline(0,color=GRAY,ls='--');a.vlines(range(len(v)),0,v,color=np.where(v<0,BLUE,RED),lw=1.6);points(a,np.arange(len(v)),v,np.where(v<0,BLUE,RED));a.set(xticks=range(len(v)),xticklabels=d.Patient,ylabel='Interaction (×$10^{-3}$)',ylim=(-1,3.2));a.legend(loc='upper right',fontsize=10);save(f,'Figure_3')

def fig4():
    w=csv('table4_p1_windows');d=csv('table4_cohort');h=d['HCS (%)'].to_numpy();n=d['Non-HCS (%)'].to_numpy();AUDIT['figure4']=summary(h-n)
    f=plt.figure(figsize=(14,10),layout='constrained');g=f.add_gridspec(2,2)
    sg=multiaxes(f,g[0,0],'a','State-dependent edge organization',[1,1])
    centers=[(-.7,.65),(.7,.65),(0,-.63)];cl=[RED,BLUE,'#08af17'];p=np.vstack([np.array([[-.21,-.16],[.18,-.19],[.20,.20],[-.18,.19]])+c for c in centers])
    for k in range(2):
        a=f.add_subplot(sg[1,k]);ed=[(i,j,1.25,cl[i//4]) for i in range(12) for j in range(i+1,12) if i//4==j//4];ed += [(i,j,2.7 if k else .7,'#777777') for i,j in ([(1,4),(2,6),(0,8),(3,9),(5,10),(7,11)] if k else [(1,4),(3,9),(7,11)])]
        graph(a,p,ed,np.repeat(cl,4),[55]*12)
        for i,center in enumerate(centers):a.add_patch(Ellipse(center,.78,.66,color=cl[i],alpha=.10,zorder=0));a.text(center[0],center[1]+.46,list('FNO')[i],color=cl[i],weight='bold',ha='center')
        a.set_title(['Non-HCS','HCS'][k],weight='bold');a.text(.5,-.04,'Schematic',ha='center',transform=a.transAxes,fontsize=10)
    sg=multiaxes(f,g[0,1],'b','Edge-class redistribution in P1',[1,1,.07]);order=['FF','FN','NN','FO','NO','OO']
    for k,state in enumerate(['non-HCS','HCS']):
        a=f.add_subplot(sg[1,k]);rows=w[w.iloc[:,0].str.startswith(state)];q=rows[order].sum()/rows.Total.sum();m=np.array([[q.FF,q.FN,q.FO],[q.FN,q.NN,q.NO],[q.FO,q.NO,q.OO]])
        im=a.imshow(m,cmap='viridis',vmin=0,vmax=.4);a.set(xticks=range(3),yticks=range(3),xticklabels=list('FNO'),yticklabels=list('FNO'),xlabel='Module',ylabel='Module' if k==0 else '');a.set_title(state,weight='bold');a.xaxis.tick_top()
        for i in range(3):
            for j in range(3):a.text(j,i,f'{100*m[i,j]:.1f}%',ha='center',va='center',color='white' if m[i,j]<.23 else 'black',fontsize=10)
    f.colorbar(im,cax=f.add_subplot(sg[1,2]))
    a=f.add_subplot(g[1,0]);panel(a,'c','Cross-module edge proportions');paired_style(a,n,h,'Cross-module edges (%)',(0,70));a.set_xlabel('$n$ = 8 patients')
    a=f.add_subplot(g[1,1]);panel(a,'d','Patient-level cross-module increase');raincloud(a,h-n,side='right');a.set_ylabel('Δ Cross-module edges (percentage points)');m,l,z=ci(h-n);a.set_ylim(-10,50);a.text(.98,.98,f'Δ = +{m:.2f} pp\n95% CI [{l:.2f}, {z:.2f}]\n'+rf'$t(7)$ = {stats.ttest_1samp(h-n,0).statistic:.2f}'+'\n'+rf'$p$ = {summary(h-n)["p"]:.4f}',ha='right',va='top',transform=a.transAxes,fontsize=11);save(f,'Figure_4')

def parse_ci(s):return list(map(float,str(s).replace('−','-').strip('[]').split(',')))
def fig5():
    x=pd.read_excel(DATA/'Figure_5_Experimental.xlsx',sheet_name=None);d=x['03_Edge_Centrality'];meta=x['02_Contact_Metadata'].sort_values(['Group','Contact_Index']);ids=meta.Contact_ID.tolist()
    n=matrix(d,ids,'CL_nonHCS');h=matrix(d,ids,'CL_HCS');delta=h-n;u=delta[np.triu_indices(len(ids),1)];AUDIT['figure5']={'fraction_increase':float((u>0).mean()),'fraction_decrease':float((u<0).mean())}
    f=plt.figure(figsize=(15,10.5),layout='constrained');g=f.add_gridspec(2,6,height_ratios=[1,1])
    sg=multiaxes(f,g[0,:2],'a','Topology at fixed mean\nconnectivity',[1,1]);pos=np.array([[0,1],[-1,0],[0,-1],[1,0]]);weights=x['01_Network_Model'].iloc[:6]
    for k,col in enumerate(['Network_A','Network_B']):
        a=f.add_subplot(sg[1,k]);ed=[]
        for e,w in weights[['Edge',col]].itertuples(index=False,name=None):
            i,j=[int(z)-1 for z in e.split('-')];ed.append((i,j,2.8 if w>.3 else 1.1,RED if w>.3 else GRAY))
            m=(pos[i]+pos[j])/2
            # Offset labels from central crossing to prevent overlap.
            if (i,j)==(0,2):m+=np.array([.20,.24])
            if (i,j)==(1,3):m+=np.array([-.22,-.20])
            a.text(*m,f'{w:.2f}',fontsize=10,color=RED if w>.3 else BLACK,ha='center',va='center',bbox={'facecolor':'white','edgecolor':'none','pad':.3},zorder=4)
        graph(a,pos,ed,['#9bd4eb']*4,[240]*4)
        for i,(px,py) in enumerate(pos):a.text(px,py,str(i+1),ha='center',va='center',fontsize=11,zorder=5)
        a.set_title(col.replace('_',' ')+'\n'+r'$\bar{w}=0.25$',fontsize=12,fontweight='bold')
    bounds=np.cumsum(meta.Group.value_counts(sort=False).values);mid=(np.r_[0,bounds[:-1]]+bounds-1)/2
    sg=multiaxes(f,g[0,2:4],'b','Functional edge-centrality\norganization (closeness, P1)',[1,1])
    axes=[]
    for k,(m,title) in enumerate([(n,'Non-HCS'),(h,'HCS')]):
        a=f.add_subplot(sg[1,k]);axes.append(a);im=a.imshow(m,cmap='viridis',vmin=0,vmax=max(1.2,np.nanmax(h),np.nanmax(n)),interpolation='nearest');a.set_title(title,fontweight='bold',fontsize=12);a.set(xticks=mid,xticklabels=list('FNO'),yticks=mid,yticklabels=list('FNO') if k==0 else [],xlabel='Contacts',ylabel='Contacts' if k==0 else '')
        for b in bounds[:-1]:a.axvline(b-.5,color='white',lw=.7);a.axhline(b-.5,color='white',lw=.7)
    f.colorbar(im,ax=axes,orientation='horizontal',shrink=.92,pad=.12,label='Closeness centrality (edge)')
    a=f.add_subplot(g[0,4:]);panel(a,'c','Differential edge centrality\n(HCS − non-HCS)');lim=max(1.1,np.nanmax(np.abs(delta)));im=a.imshow(delta,cmap='RdBu_r',norm=TwoSlopeNorm(vcenter=0,vmin=-lim,vmax=lim),interpolation='nearest');a.set(xticks=mid,xticklabels=list('FNO'),yticks=mid,yticklabels=list('FNO'),xlabel='Contacts',ylabel='Contacts');a.xaxis.tick_top();a.xaxis.set_label_position('bottom')
    for b in bounds[:-1]:a.axvline(b-.5,color='white',lw=.7);a.axhline(b-.5,color='white',lw=.7)
    f.colorbar(im,ax=a,shrink=.65);a.text(.03,-.24,f'Increase: {(u>0).mean():.1%}',color=RED,transform=a.transAxes,weight='bold',fontsize=11);a.text(.97,-.24,f'Decrease: {(u<0).mean():.1%}',color=BLUE,transform=a.transAxes,ha='right',weight='bold',fontsize=11)
    # Figure 5 has five panels in the actual Word manuscript. Use reported Table 5A
    # values consistently; independently recompute the individual contrasts in the audit.
    a=f.add_subplot(g[1,:3]);panel(a,'d','Effects beyond mean connectivity');q=csv('table5_effects');orig=q.iloc[:,1].to_numpy();res=q.iloc[:,2].to_numpy();ints=np.array([parse_ci(z) for z in q.iloc[:,3]]);y=np.arange(4)
    a.hlines(y,res,orig,color=GRAY,lw=1.3);points(a,orig,y,BLUE);a.errorbar(res,y,xerr=[res-ints[:,0],ints[:,1]-res],fmt='o',color=RED,ms=6,capsize=3,lw=1.2)
    a.set(yticks=y,yticklabels=['Nearest-neighbor','Eigenvector','Closeness','Betweenness'],xlabel="Cohen’s $d_z$",xlim=(-.2,2.9));a.invert_yaxis();a.axvline(0,color=GRAY,ls='--',lw=.8)
    for i,pv in enumerate(q.iloc[:,4]):a.text(2.13,i,rf'$p$ = {pformat(float(pv))}',va='center',fontsize=10)
    a.set_ylim(3.45,-.8)
    a.legend(handles=[Line2D([],[],marker='o',color=BLUE,ls='none',label='Original'),Line2D([],[],marker='o',color=RED,ls='none',label='Residual (95% CI)')],loc='upper center',ncol=2,fontsize=10)
    raw=x['04_Effect_Sizes'].iloc[8:,:4].copy();raw.columns=['Patient','Metric','Original','Residual'];raw[['Original','Residual']]=raw[['Original','Residual']].astype(float);AUDIT['figure5']['effect_recomputed']={name:{col:summary(z[col]) for col in ('Original','Residual')} for name,z in raw.groupby('Metric')}
    a=f.add_subplot(g[1,3:]);panel(a,'e','SOZ-linked influential edges (closeness)');soz=csv('table5_soz');p=soz['Non-HCS %'];q=soz['HCS %'];paired_style(a,p,q,'SOZ-linked influential edges (%)',(0,100));m,l,hi=ci(q-p);a.text(.03,.97,f'Δ = +{m:.1f} pp, 95% CI [{l:.2f}, {hi:.2f}]\n'+rf'$p$ = {pformat(summary(q-p)["p"])}',transform=a.transAxes,va='top',fontsize=11);AUDIT['figure5']['soz_difference']=summary(q-p)
    AUDIT['figure5']['warning']='Panel d uses reported Table 5A effects. Raw contrasts differ. Permutation summary is not a panel in the final manuscript and is not replotted.'
    save(f,'Figure_5')

def forest(ax,labels,points_,intervals,highlight=None):
    y=np.arange(len(points_));p=np.array(points_,float);q=np.array(intervals,float);ax.axvline(0,color='black',ls='--',lw=1)
    for i in y:
        color=RED if i==highlight else GRAY;ax.errorbar(p[i],i,xerr=[[p[i]-q[i,0]],[q[i,1]-p[i]]],fmt='o',color=color,capsize=4,ms=7,lw=1.3)
    ax.set(yticks=y,yticklabels=labels,xlabel='Δ AUC (95% CI)');ax.invert_yaxis()
def fig6():
    d=csv('table6_models');s=csv('table6_sensitivity');f=plt.figure(figsize=(13,9.3),layout='constrained');g=f.add_gridspec(2,2,width_ratios=[1,1])
    a=f.add_subplot(g[0,0]);panel(a,'a','Edge-centric feature integration');a.axis('off')
    a.text(.24,.87,'Baseline features\n(M2)',color=BLUE,weight='bold',transform=a.transAxes,ha='center',fontsize=14);a.text(.77,.87,'Edge features\n(Δ path-based)',color=RED,weight='bold',transform=a.transAxes,ha='center',fontsize=14)
    a.text(.09,.64,'• Mean connectivity\n• HCS probability\n• Entropy',transform=a.transAxes,fontsize=13,va='center');a.text(.62,.64,'• Closeness\n• Betweenness',transform=a.transAxes,fontsize=13,va='center')
    for xx in [.25,.75]:a.annotate('',xy=(.5,.39),xytext=(xx,.53),xycoords='axes fraction',arrowprops={'arrowstyle':'-','color':'black','connectionstyle':'angle,angleA=-90,angleB=0,rad=8'})
    a.annotate('',xy=(.5,.27),xytext=(.5,.40),xycoords='axes fraction',arrowprops={'arrowstyle':'->','color':'black'})
    a.add_patch(FancyBboxPatch((.16,.07),.68,.20,boxstyle='round,pad=.02',fc='#eeeeee',ec='none',transform=a.transAxes));a.text(.5,.17,'M5 — Path-based model\n(M2 + Closeness + Betweenness)',transform=a.transAxes,ha='center',va='center',fontsize=12,weight='bold')
    a=f.add_subplot(g[0,1]);panel(a,'b','Model discrimination (LOPO)');v=d.AUC.to_numpy();colors=[BLUE if i==2 else RED if i==5 else GRAY for i in range(7)];a.vlines(range(7),.65,v,color=colors,lw=1.5);points(a,np.arange(7),v,colors)
    for i,z in enumerate(v):a.text(i,z+.009,f'{z:.2f}',ha='center',fontsize=11)
    a.set(xticks=range(7),xticklabels=d.Model,ylabel='LOPO AUC',ylim=(.645,.855),xlabel='$n$ = 15 patients');a.yaxis.set_major_locator(MultipleLocator(.05))
    sg=g[1,0].subgridspec(3,1,height_ratios=[.13,.65,1.45]);top(f.add_subplot(sg[0]),'c','Chronological calibration');a=f.add_subplot(sg[1]);a.broken_barh([(-56,24)],(.13,.38),facecolors='#d2d2d2');a.broken_barh([(-32,8)],(.13,.38),facecolors=BLUE);a.broken_barh([(-8,8)],(.13,.38),facecolors=RED)
    for xx,label,color in [(-44,'Calibration',BLACK),(-28,'Control','white'),(-4,'Preictal','white')]:a.text(xx,.32,label,color=color,ha='center',va='center',fontsize=10)
    a.annotate('Past-only calibration',xy=(-44,.85),ha='center',fontsize=10);a.annotate('',xy=(-56,.70),xytext=(-32,.70),arrowprops={'arrowstyle':'<->','lw':1})
    a.set(xlim=(-56,0),ylim=(0,1),xticks=[-56,-32,-24,-8,0],yticks=[],xlabel='Time (h)');a.spines['left'].set_visible(False)
    a=f.add_subplot(sg[2]);p=[s.iloc[0,1],s.iloc[-1,1]];q=[s.iloc[0,2],s.iloc[-1,2]]
    for values,color,model,dy in [(p,BLUE,'M2',-.012),(q,RED,'M5',.012)]:
        a.plot([0,1],values,'o-',c=color,lw=1.7,ms=7)
        for j,value in enumerate(values):a.text(j,value+dy,f'{value:.2f}',color=color,fontweight='bold',ha='center',fontsize=12)
        a.text(.5,np.mean(values)+.008,model,color=color,weight='bold',ha='center')
    a.set(xticks=[0,1],xticklabels=['Reference\n(full data)','Past-only\n(chronological)'],ylabel='LOPO AUC',xlim=(-.25,1.25),ylim=(.70,.85))
    a=f.add_subplot(g[1,1]);panel(a,'d','Incremental discriminative gains');rows=d.iloc[4:];forest(a,[z+' vs M2' for z in rows.Model]+['M5 vs M2\n(past-only)'],list(rows.iloc[:,3].astype(float))+[s.iloc[-1,3]],[parse_ci(z) for z in rows.iloc[:,4]]+[parse_ci(s.iloc[-1,4])],1);a.set_xlim(-.022,.108);a.xaxis.set_major_locator(MultipleLocator(.02));save(f,'Figure_6')
    f,a=axes_grid(figsize=(9,6));panel(a,'a','Sensitivity of M5 vs M2');forest(a,s.Configuration.tolist(),s.iloc[:,3],[parse_ci(z) for z in s.iloc[:,4]],0);save(f,'Figure_6_sensitivity')

if __name__=='__main__':
    ap=argparse.ArgumentParser(description='Manuscript-style quantitative figures from supplied Excel and manuscript tables')
    ap.add_argument('--data',type=Path,default=ROOT/'data');ap.add_argument('--out',type=Path,default=ROOT/'figures_manuscript_style');ap.add_argument('--dpi',type=int,default=600);ap.add_argument('--formats',nargs='+',choices=['png','pdf','svg'],default=['png','pdf','svg']);ap.add_argument('--figure',choices=['2','3','4','5','6','all'],default='all')
    args=ap.parse_args();DATA=args.data;OUT=args.out;OUT.mkdir(parents=True,exist_ok=True);DPI=args.dpi;FORMATS=args.formats;AUDIT={}
    funcs={'2':fig2,'3':fig3,'4':fig4,'5':fig5,'6':fig6}
    for k,fn in funcs.items():
        if args.figure in ('all',k):fn()
    (OUT/('audit.json' if args.figure=='all' else f'audit_figure_{args.figure}.json')).write_text(json.dumps(AUDIT,indent=2,default=lambda x:float(x)),encoding='utf-8')
