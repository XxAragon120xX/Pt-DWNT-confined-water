import numpy as np, matplotlib; matplotlib.use('Agg'); import matplotlib.pyplot as plt
plt.rcParams.update({'font.family':'serif','font.size':10,'axes.linewidth':0.8,'mathtext.fontset':'dejavuserif'})
B='tip4p/res_V00_rep%d/'; reps=(1,2,3); rb=0.03343; dz=0.1; Lz=69.571; P=2.399
R=np.array([np.loadtxt(B%i+'rho_r_H2O.dat') for i in reps]); r=R[0,:,0]; rho=R[:,:,1]/rb
H=np.mean([np.load(B%i+'rz_map_H2O.npy') for i in reps],0)   # (r bins, z bins), already /rho_bulk
Hs=[np.load(B%i+'rz_map_H2O.npy') for i in reps]
rr=np.arange(H.shape[0])*0.25+0.125; zz=(np.arange(H.shape[1])+0.5)*dz
C='#1f5fbf'; O='#d1621b'
fig=plt.figure(figsize=(11,3.9)); gs=fig.add_gridspec(1,3,width_ratios=[1,1.25,1],wspace=0.42)
# (a) radial profile
a=fig.add_subplot(gs[0]); m=rho.mean(0); s=rho.std(0)
a.fill_between(r,m-s,m+s,color=C,alpha=0.25,lw=0); a.plot(r,m,color=C,lw=1.8,label='TIP4P/2005 (3 runs)')
Dd=np.loadtxt('drudeFijo/res/rho_r_H2O.dat'); a.plot(Dd[:,0],Dd[:,1]/rb,color=O,lw=1.5,ls='--',label='SWM4-NDP (Drude)')
a.axhline(1,color='0.5',lw=0.7,ls=':')
for x,lab in ((21.5,'facet'),(24.4,'vertex')):
    a.axvline(x,color='0.35',lw=0.8,ls='--'); a.text(x+0.15,1.72,lab,fontsize=8,color='0.3',rotation=90,va='top')
a.set_xlim(8,25.5); a.set_ylim(0,1.8); a.set_xlabel('r (Å)'); a.set_ylabel(r'$\rho_{\rm O}(r)/\rho_{\rm bulk}$')
a.set_title('(a) Radial density',loc='left',fontsize=10.5); a.legend(frameon=False,fontsize=8,loc='lower left')
a.text(18.9,1.66,'contact\nlayer',fontsize=8,ha='center',color=C)
# (b) r-z map (window of 6 Pt periods)
b=fig.add_subplot(gs[1]); z0=10*P; z1=16*P; mz=(zz>=z0)&(zz<=z1)
im=b.pcolormesh(zz[mz],rr,H[:,mz],cmap='viridis',vmin=0,vmax=2.5,shading='auto')
for k in range(10,17): b.axvline(k*P,color='white',lw=0.6,ls=':',alpha=0.8)
b.set_ylim(10,22.5); b.set_xlim(z0,z1); b.set_xlabel('z (Å)'); b.set_ylabel('r (Å)')
b.set_title('(b) Axial–radial density; dotted: Pt layers',loc='left',fontsize=10.5)
cb=fig.colorbar(im,ax=b,pad=0.02); cb.set_label(r'$\rho_{\rm O}(r,z)/\rho_{\rm bulk}$')
# (c) Fourier amplitude at Pt period vs r (1 A shells)
c=fig.add_subplot(gs[2]); k=int(round(Lz/P)); edges=np.arange(8,22.5,1.0); cen=0.5*(edges[1:]+edges[:-1])
amps=[]
for Hi in Hs:
    row=[]
    for lo,hi in zip(edges[:-1],edges[1:]):
        sel=(rr>=lo)&(rr<hi); w=(2*np.pi*rr*0.25)[sel][:,None]; p=(Hi[sel]*w).sum(0)
        if p.mean()<=0: row.append(np.nan); continue
        p=p/p.mean(); row.append(100*np.abs(np.fft.rfft(p-1))[k]*2/len(p))
    amps.append(row)
amps=np.array(amps)
c.errorbar(cen,np.nanmean(amps,0),yerr=np.nanstd(amps,0),color=C,marker='o',ms=4,lw=1.5,capsize=2,label='TIP4P/2005')
HD=np.load('drudeFijo/res/rz_map_H2O.npy'); rrD=np.arange(HD.shape[0])*0.25+0.125; rowD=[]
for lo,hi in zip(edges[:-1],edges[1:]):
    sel=(rrD>=lo)&(rrD<hi); w=(2*np.pi*rrD*0.25)[sel][:,None]; p=(HD[sel]*w).sum(0); p=p/p.mean(); rowD.append(100*np.abs(np.fft.rfft(p-1))[k]*2/len(p))
c.plot(cen,rowD,color=O,marker='s',ms=4,lw=1.3,ls='--',label='SWM4-NDP (Drude)'); c.legend(frameon=False,fontsize=8,loc='upper left')
c.set_yscale('log'); c.set_xlabel('r (Å), 1 Å shells'); c.set_ylabel('Amplitude at 2.399 Å (%)')
c.set_title('(c) Axial registry with the Pt lattice',loc='left',fontsize=10.5); c.set_xlim(8,22.5)
fig.savefig('figs_final/Fig6_estructura.png',dpi=300,bbox_inches='tight')
print(np.round(np.nanmean(amps,0),2), cen)
