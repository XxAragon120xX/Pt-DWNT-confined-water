import sys, numpy as np
sys.path.insert(0,'analysis'); import qe_geom as q
D='data/NTBrelax/'; out='pymol/'
P0=q.in_positions(D+'relax_DWNT_large.in'); P1=q.last_positions(D+'relax_DWNT_large_step55.out')
inner=np.zeros(116,bool); inner[:55]=True
c0=P0[:,:2].mean(0); c1=P1[:,:2].mean(0)
r0=np.hypot(*(P0[:,:2]-c0).T); r1=np.hypot(*(P1[:,:2]-c1).T); dr=r1-r0
NL=30; c=2.399
def write(P,cen,b,fn):
    with open(out+fn,'w') as f:
        f.write("REMARK  Pt-DWNT, %d layers, B-factor = radial displacement (A)\n"%NL)
        n=0
        for L in range(NL):
            for i,p in enumerate(P):
                n+=1; ch='A' if inner[i] else 'B'; x,y=p[:2]-cen; z=p[2]+L*c-(NL-1)*c/2
                f.write("HETATM%5d  PT  PT  %s%4d    %8.3f%8.3f%8.3f  1.00%6.2f          PT\n"%(n%100000,ch,L+1,x,y,z,b[i]))
        f.write("END\n")
write(P0,c0,np.zeros(116),'PtDWNT_inicial.pdb'); write(P1,c1,dr,'PtDWNT_DFT.pdb')
print('dr range',dr.min(),dr.max())
