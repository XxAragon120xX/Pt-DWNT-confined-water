import json, numpy as np, matplotlib; matplotlib.use('Agg'); import matplotlib.pyplot as plt
plt.rcParams.update({'font.family':'serif','font.size':10,'axes.linewidth':0.8,'mathtext.fontset':'dejavuserif'})
C={'H2O':'#1f5fbf','H3O':'#d1621b','OH':'#2e8b57'}; LAB={'H2O':'H$_2$O','H3O':'H$_3$O$^+$','OH':'OH$^-$'}
d=np.load('tablas/msd_T1.npz'); t=d['t']
# ---------------- Figure 3 ----------------
fig,ax=plt.subplots(1,2,figsize=(10.5,4.0))
a=ax[0]; W=d['H2O']; mz=W[:,0].mean(0); mxy=W[:,1].mean(0); m3=mz+mxy; s=slice(1,None)
a.loglog(t[s],mz[s],color=C['H2O'],lw=2,label='axial, MSD$_z$')
a.loglog(t[s],mxy[s],color=C['H2O'],lw=2,ls='--',label='radial, MSD$_{xy}$')
a.loglog(t[s],m3[s],color='0.35',lw=1.5,ls=':',label='total 3D MSD')
a.loglog(t[s],2*0.236*t[s],color='0.6',lw=1,ls='-.',label='bulk, $2D_{\\rm bulk}t$')
a.set_xlabel('t (ps)'); a.set_ylabel('MSD (Å$^2$)'); a.legend(frameon=False,fontsize=8,loc='upper left')
a.set_title('(a) Water: axial vs radial displacement',loc='left',fontsize=10.5); a.set_xlim(4,3000)
b=ax[1]
for sp in ('H2O','H3O','OH'):
    M=d[sp][:,0]; m=M.mean(0); sd=M.std(0)
    b.fill_between(t,m-sd,m+sd,color=C[sp],alpha=0.18,lw=0); b.plot(t,m,color=C[sp],lw=2,label=LAB[sp])
b.set_xlabel('t (ps)'); b.set_ylabel('MSD$_z$ (Å$^2$)'); b.set_xlim(0,t[-1]); b.set_ylim(0,None)
b.legend(frameon=False,fontsize=9,loc='upper left'); b.set_title('(b) Axial MSD of confined species',loc='left',fontsize=10.5)
fig.tight_layout(); fig.savefig('figs_final/Fig3_MSD.png',dpi=300)
# ---------------- Figure 4 ----------------
D=json.load(open('tablas/dz_all.json')); D.update(json.load(open('tablas/dz_v00.json')))
conds=[('Vm05','−0.5'),('V00','0.0'),('Vp05','+0.5'),('Vp10','+1.0')]
fig,ax=plt.subplots(figsize=(6,4.2)); rng=np.random.default_rng(1)
for j,(sp,key,mk,dx) in enumerate((('H2O','H2O','o',-0.12),('H3O','H3O+','s',0.0),('OH','OH-','^',0.12))):
    means=[];sds=[]
    for i,(c,lab) in enumerate(conds):
        v=np.array([x[key]['Dz_comcorr'] for n,x in D.items() if n.startswith('T4_'+c+'_rep') and key in x])
        ax.scatter(np.full(len(v),i+dx)+rng.uniform(-0.03,0.03,len(v)),v,s=14,color=C[sp],alpha=0.45,marker=mk,lw=0)
        means.append(v.mean()); sds.append(v.std(ddof=1))
    ax.errorbar(np.arange(4)+dx,means,yerr=sds,color=C[sp],marker=mk,ms=7,lw=1.5,capsize=3,label=LAB[sp],mfc='white',mew=1.5)
ax.set_xticks(range(4)); ax.set_xticklabels([f'{l}\n({q})' for (c,l),q in zip(conds,['−0.5','0','+0.5','+1.0'])])
ax.set_xticklabels(['−0.5 V\n−0.5 μC cm$^{-2}$','0 V\n0','+0.5 V\n+0.5 μC cm$^{-2}$','+1.0 V\n+1.0 μC cm$^{-2}$'],fontsize=8.5)
ax.set_ylabel('$D_z$ (10$^{-10}$ m$^2$ s$^{-1}$)'); ax.set_ylim(0,30); ax.axhline(23.6,color='0.6',ls='--',lw=0.8); ax.text(3.35,24.0,'bulk H$_2$O',fontsize=8,color='0.4',ha='right')
ax.legend(frameon=False,fontsize=9,loc='lower left',ncol=3); ax.set_xlabel('Nominal surface-charge condition')
fig.tight_layout(); fig.savefig('figs_final/Fig4_carga.png',dpi=300)
print('ok')
