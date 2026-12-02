import sys, numpy as np, matplotlib; matplotlib.use('Agg'); import matplotlib.pyplot as plt
sys.path.insert(0,'analysis'); from readdata import read_atoms
from matplotlib.path import Path
plt.rcParams.update({'font.family':'serif','font.size':10,'axes.linewidth':0.8})
R=np.load('analysis/potential_real.npy',allow_pickle=True).item()
a=read_atoms('data/electrode/equilibrated.lammps'); pt=a[a[:,2]==3][:,4:7]; ow=a[a[:,2]==1][:,4:7]
cx,cy=pt[:,0].mean(),pt[:,1].mean(); K=14.399645; q=0.002132; Lz=69.571
fig,ax=plt.subplots(1,2,figsize=(10.5,4.3),gridspec_kw={'width_ratios':[1.2,1]})
A=ax[0]
A.axhspan(-25.85,25.85,color='0.92',zorder=0); A.text(0.5,-45,'±k$_B$T/e (300 K)',color='0.35',fontsize=8)
rs,I35,P35=R[('facet',35.0)]; _,I1,P1=R[('facet',1.2)]; _,IV,PV=R[('vertex',35.0)]; rv=R[('vertex',35.0)][0]
m=rs<=18.5; mv=rv<=21.5
A.plot(rs[m],P35[m],color='#d1621b',lw=2,ls='--',label='As simulated: PPPM + neutralizing background')
A.plot(rs[m],I35[m],color='#1f5fbf',lw=2,label='Charged tube only, toward facet')
A.plot(rv[mv],IV[mv],color='#1f5fbf',lw=1.5,ls=':',label='Charged tube only, toward vertex')
A.plot(rs[m],I1[m],color='#2e8b57',lw=2,ls='-.',label='Charged tube only, facet, z = 1.2 Å (duplicated Pt ring)')
A.set_xlim(0,21.5); A.set_ylim(-60,420)
A.set_xlabel('Distance from tube axis, r (Å)'); A.set_ylabel('φ(r) − φ(0)  (mV)')
A.legend(frameon=False,fontsize=7.6,loc='upper left'); A.set_title('(a) q$_{Pt}$ = +0.002132 e  (nominal "+0.5 V")',fontsize=10,loc='left')
# (b) z-averaged potential of the charged tube, real geometry, line-charge columns
cols,cnt=np.unique(np.round(pt[:,:2],3),axis=0,return_counts=True)
g=np.linspace(-26,26,321); X,Y=np.meshgrid(g+cx,g+cy); phi=np.zeros_like(X)
for (x0,y0),n in zip(cols,cnt): phi+=-2*K*(q*n/Lz)*np.log(np.hypot(X-x0,Y-y0)+1e-9)
phi-=phi[160,160]; phi*=1e3
rr=np.hypot(cols[:,0]-cx,cols[:,1]-cy); th=np.arctan2(cols[:,1]-cy,cols[:,0]-cx)
inner=rr<np.median(rr); o=np.argsort(th[inner]); poly=cols[inner][o]
mask=~Path(poly).contains_points(np.c_[X.ravel(),Y.ravel()]).reshape(X.shape); phi[mask]=np.nan
B=ax[1]; im=B.pcolormesh(X-cx,Y-cy,phi,cmap='RdBu_r',vmin=-40,vmax=40,shading='auto')
B.scatter(cols[:,0]-cx,cols[:,1]-cy,s=5,c='0.3'); B.set_aspect('equal'); B.set_xlim(-29,29); B.set_ylim(-29,29)
B.set_xlabel('x (Å)'); B.set_ylabel('y (Å)'); B.set_title('(b) Charged tube only, z-averaged (MD geometry)',fontsize=10,loc='left')
cb=fig.colorbar(im,ax=B,shrink=0.85); cb.set_label('φ − φ(0)  (mV)')
fig.tight_layout(); fig.savefig('analysis/Fig_potencial_tubo_real.png',dpi=300)
