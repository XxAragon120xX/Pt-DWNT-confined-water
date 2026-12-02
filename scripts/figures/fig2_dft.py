import sys, numpy as np, matplotlib; matplotlib.use('Agg'); import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
sys.path.insert(0,'analysis'); import qe_geom as q
plt.rcParams.update({'font.family':'serif','font.size':10,'axes.linewidth':0.8,'mathtext.fontset':'dejavuserif'})
D='data/NTBrelax/'
P0=q.in_positions(D+'relax_DWNT_large.in'); P1=q.last_positions(D+'relax_DWNT_large_step55.out')
inner=np.zeros(116,bool); inner[:55]=True
c0=P0[:,:2].mean(0); c1=P1[:,:2].mean(0)
X0=P0[:,:2]-c0; X1=P1[:,:2]-c1
r0=np.hypot(*X0.T); r1=np.hypot(*X1.T); th1=np.arctan2(X1[:,1],X1[:,0])
dr=r1-r0
CI,CO='#1f5fbf','#d1621b'
fig=plt.figure(figsize=(11,7.6))
gs=fig.add_gridspec(2,3,width_ratios=[1,1,0.05],height_ratios=[1,0.82],hspace=0.38,wspace=0.32)
# (a) initial
for k,(X,title) in enumerate(((X0,'(a) Initial: concentric circles'),(X1,'(b) DFT-optimized (PBE)'))):
    ax=fig.add_subplot(gs[0,k]); ax.set_aspect('equal')
    if k==0:
        ax.scatter(*X[inner].T,s=34,c=CI,edgecolor='white',lw=0.4,zorder=3)
        ax.scatter(*X[~inner].T,s=34,c=CO,edgecolor='white',lw=0.4,zorder=3,marker='s')
        ax.text(0,4,'r$_{in}$ = 24.65 Å\nr$_{out}$ = 27.34 Å\n55 + 61 Pt',ha='center',va='center',fontsize=9,color='0.25')
    else:
        th=np.linspace(0,2*np.pi,400)
        for R,c in ((24.651,CI),(27.34,CO)): ax.plot(R*np.cos(th),R*np.sin(th),color=c,lw=0.8,ls=':',alpha=0.7,zorder=1)
        from matplotlib.colors import TwoSlopeNorm; nrm=TwoSlopeNorm(vmin=dr.min(),vcenter=0,vmax=max(dr.max(),0.3))
        sc=ax.scatter(*X[inner].T,s=36,c=dr[inner],cmap='RdBu_r',norm=nrm,edgecolor=CI,lw=1.0,zorder=3,marker='o')
        ax.scatter(*X[~inner].T,s=40,c=dr[~inner],cmap='RdBu_r',norm=nrm,edgecolor=CO,lw=1.0,zorder=3,marker='s')
        cax=fig.add_subplot(gs[0,2]); cb=fig.colorbar(sc,cax=cax); cb.set_label('Radial displacement Δr (Å)  (− = inward)')
        ax.text(0,0,'dotted: initial circles',ha='center',va='center',fontsize=8.5,color='0.35')
    ax.set_xlim(-31,31); ax.set_ylim(-31,31); ax.set_xlabel('x (Å)'); ax.set_ylabel('y (Å)')
    ax.set_title(title,loc='left',fontsize=10.5)
    if k==0:
        ax.legend(handles=[Line2D([],[],marker='o',ls='',color=CI,label='inner wall (55 Pt)'),Line2D([],[],marker='s',ls='',color=CO,label='outer wall (61 Pt)')],
                  frameon=False,fontsize=8,loc='center',bbox_to_anchor=(0.5,0.3),ncol=1)
# (c) r(theta) unwrapped
ax=fig.add_subplot(gs[1,0])
for m,c,R0,lab,mk in ((inner,CI,24.651,'inner',"o"),(~inner,CO,27.34,'outer',"s")):
    o=np.argsort(th1[m]); t=np.degrees(th1[m][o]); r=r1[m][o]
    ax.axhline(R0,color=c,ls=':',lw=0.9)
    # n=6 Fourier amplitude
    M=np.c_[np.ones(m.sum()),np.cos(6*th1[m]),np.sin(6*th1[m])]; cf=np.linalg.lstsq(M,r1[m],rcond=None)[0]; A6=np.hypot(cf[1],cf[2])
    ax.plot(t,r,color=c,lw=1.2,marker=mk,ms=3.2,label=f'{lab}: ⟨r⟩ = {r1[m].mean():.2f} Å, σ$_r$ = {r1[m].std():.2f} Å, A$_6$ = {A6:.2f} Å')
ax.set_xlim(-180,180); ax.set_xticks(range(-180,181,60)); ax.set_xlabel('Azimuthal angle θ (°)'); ax.set_ylabel('r (Å)')
ax.set_title('(c) Radial profile: six-fold faceting',loc='left',fontsize=10.5); ax.legend(frameon=False,fontsize=7.8,loc='upper left')
ax.set_ylim(20.4,30.2)
# (d) Pt-Pt distances
ax=fig.add_subplot(gs[1,1])
def dists(P,c=2.399):
    out=[]
    for k in (-1,0,1):
        d=np.linalg.norm(P[:,None,:]-P[None,:,:]+np.array([0,0,k*c]),axis=-1); out.append(d)
    d=np.min(out,0); d[np.eye(len(P),dtype=bool)]=99
    return d
d0=dists(P0); d1=dists(P1)
# in-plane first neighbours (exclude the axial image at 2.399)
def inplane(P):
    d=np.linalg.norm(P[:,None,:2]-P[None,:,:2],axis=-1); d[np.eye(len(P),dtype=bool)]=99; return d
e=np.arange(2.3,3.2,0.02)
for P,c,lab,al in ((P0,'0.55','initial',0.55),(P1,'#1f5fbf','DFT-optimized',0.8)):
    d=inplane(P); v=d[d<3.1]
    ax.hist(v,bins=e,color=c,alpha=al,label=f'{lab} (in-plane NN < 3.1 Å)')
ax.set_ylim(0,260); ax.axvline(2.399,color='0.15',ls='--',lw=1); ax.text(2.41,150,'axial period\n2.399 Å\n(fixed cell)',fontsize=8)
ax.axvline(2.775,color='#2e8b57',ls='-',lw=1.2); ax.text(2.835,150,'bulk Pt NN\n2.775 Å (exp.)',fontsize=8,color='#2e8b57')
ax.set_xlabel('Pt–Pt distance (Å)'); ax.set_ylabel('count (pairs)'); ax.legend(frameon=False,fontsize=8,loc='upper right')
ax.set_title('(d) Pt–Pt nearest-neighbour distances',loc='left',fontsize=10.5)
fig.savefig('analysis/Fig2_DFT_estructura.png',dpi=300,bbox_inches='tight')
print('inner <r>',r1[inner].mean(),'outer',r1[~inner].mean(),'dr range',dr.min(),dr.max())
