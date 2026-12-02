import numpy as np
def read_atoms(path):
    L=open(path).read().splitlines()
    i=[k for k,l in enumerate(L) if l.strip().startswith('Atoms')][0]+2; rows=[]
    while i<len(L) and L[i].strip():
        rows.append(L[i].split()[:7]); i+=1
    a=np.array(rows,float)
    return a  # id mol type q x y z
