"""LAMMPS data (atom_style full) -> PDB for PyMOL. Types: 1 Ow,2 Hw,3 Pt,4 O(H3O+),5 H(H3O+),6 O(OH-),7 H(OH-).
Pt duplicates removed; molecules made whole across PBC; tube centred at x=y=0."""
import sys, numpy as np
sys.path.insert(0,'analysis'); from readdata import read_atoms
src, dst = sys.argv[1], sys.argv[2]
a=read_atoms(src)
L=np.array([80.0,80.0,69.571])
shift=float(sys.argv[3]) if len(sys.argv)>3 else 0.0   # periodic shift along z (A), multiple of 2.399 keeps Pt layers aligned
a[:,6]=np.mod(a[:,6]+shift,L[2])
pt=a[a[:,2]==3]; cx,cy=pt[:,4].mean(),pt[:,5].mean()
# drop duplicated Pt
_,keep=np.unique(np.round(np.c_[pt[:,4:6],np.mod(np.round(pt[:,6],2),69.57)],2),axis=0,return_index=True); pt=pt[np.sort(keep)]
rest=a[a[:,2]!=3]
# make molecules whole relative to their O
X=rest[:,4:7].copy(); mol=rest[:,1].astype(int); typ=rest[:,2].astype(int)
for m in np.unique(mol):
    idx=np.where(mol==m)[0]; o=idx[np.isin(typ[idx],[1,4,6])][0]
    d=X[idx]-X[o]; X[idx]=X[o]+d-L*np.round(d/L)
rest[:,4:7]=X
names={1:('OW','HOH','O'),2:('HW','HOH','H'),3:('PT','PT','PT'),4:('OH3','H3O','O'),5:('HH3','H3O','H'),6:('OOH','OHX','O'),7:('HOH','OHX','H')}
allat=np.vstack([pt,rest]); n=0
with open(dst,'w') as f:
    for row in allat:
        n+=1; t=int(row[2]); nm,rn,el=names[t]; x,y,z=row[4]-cx,row[5]-cy,row[6]
        resi=int(row[1]) if t!=3 else 0
        f.write("HETATM%5d %-4s %3s %s%4d    %8.3f%8.3f%8.3f  1.00  0.00          %2s\n"%(n%100000,nm,rn,'P' if t==3 else 'W',resi%10000,x,y,z,el))
    f.write("END\n")
print(dst,'atoms',n,'Pt',len(pt))
