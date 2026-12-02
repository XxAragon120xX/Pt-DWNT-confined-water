import sys, numpy as np
sys.path.insert(0,'analysis'); sys.path.insert(0,'b1')
from readdata import read_atoms
import potential as pot
a=read_atoms('data/electrode/equilibrated.lammps')
pt=a[a[:,2]==3][:,4:7]; ow=a[a[:,2]==1][:,4:7]
pot.Lx=pot.Ly=80.0; pot.Lz=69.571
cx,cy=pt[:,0].mean(),pt[:,1].mean()
q=0.002132
# directions: toward a vertex (max r of inner ring) and toward a facet (min r)
r=np.hypot(pt[:,0]-cx,pt[:,1]-cy); th=np.arctan2(pt[:,1]-cy,pt[:,0]-cx)
ang_v=th[np.argmax(np.where(r<24.5,r,0))]; ang_f=th[np.argmin(r)]
rmax_w=np.hypot(ow[:,0]-cx,ow[:,1]-cy).max()
res={}
for lab,ang,rend in (('vertex',ang_v,23.5),('facet',ang_f,20.0)):
    rs=np.linspace(0,rend,48)
    for z0 in (1.2,35.0):
        pr=np.c_[cx+rs*np.cos(ang),cy+rs*np.sin(ang),np.full_like(rs,z0)]
        A=pot.direct(pt,q,pr); B=pot.ewald(pt,q,pr)
        A-=A[0]; B-=B[0]; res[(lab,z0)]=(rs,A*1e3,B*1e3)
        print(f"{lab:6s} z={z0:5.1f}: isolated Δφ(0→{rend}Å)={A[-1]*1e3:7.2f} mV  max|E|={np.abs(np.gradient(A,rs)).max()*1e3:6.2f} mV/Å | PPPM Δφ={B[-1]*1e3:7.1f} mV",flush=True)
np.save('analysis/potential_real.npy',res,allow_pickle=True)
print('N_Pt',len(pt),'Q',q*len(pt),'water O max r',rmax_w)
