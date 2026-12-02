import numpy as np, re, sys
def last_positions(out):
    L=open(out).read().splitlines(); idx=[i for i,l in enumerate(L) if l.startswith('ATOMIC_POSITIONS')]
    return idx and np.array([list(map(float,L[j].split()[1:4])) for j in range(idx[-1]+1,idx[-1]+1+nat(out))])
def nat(f):
    m=re.search(r'number of atoms/cell\s*=\s*(\d+)',open(f).read()) or re.search(r'nat\s*=\s*(\d+)',open(f).read()); return int(m.group(1))
def in_positions(inp):
    L=open(inp).read().splitlines(); i=[k for k,l in enumerate(L) if l.startswith('ATOMIC_POSITIONS')][0]
    return np.array([list(map(float,L[j].split()[1:4])) for j in range(i+1,i+1+nat(inp))])
def describe(P,lab,c=2.399):
    cx,cy=P[:,0].mean(),P[:,1].mean(); r=np.hypot(P[:,0]-cx,P[:,1]-cy)
    # split rings by kmeans 1D on r (2 rings)
    thr=np.sort(r)[np.argmax(np.diff(np.sort(r)))]  # largest gap
    out=[]
    for name,m in (('inner',r<=thr),('outer',r>thr)):
        Q=P[m]; rr=r[m]
        d=np.linalg.norm(Q[:,None,:2]-Q[None,:,:2],axis=-1)+np.eye(len(Q))*99
        nn=d.min(1)
        out.append(f"  {name}: n={m.sum()} <r>={rr.mean():.3f} sigma_r={rr.std():.3f} rmin={rr.min():.2f} rmax={rr.max():.2f}  in-ring NN={nn.mean():.3f}±{nn.std():.3f} Å")
    # interwall: for inner atoms, nearest outer atom distance (3D incl. z images)
    I=P[r<=thr];O=P[r>thr]
    best=[]
    for p in I:
        dd=[np.linalg.norm(p-O+np.array([0,0,k*c]),axis=1).min() for k in (-1,0,1)]; best.append(min(dd))
    print(lab); print('\n'.join(out)); print(f"  z spread={P[:,2].std():.4f} Å; axial NN (own image)={c:.3f} Å; inner->outer nearest Pt-Pt={np.mean(best):.3f}±{np.std(best):.3f} Å")
if __name__=='__main__':
    describe(in_positions(sys.argv[1]),'INITIAL ('+sys.argv[1]+')')
    describe(last_positions(sys.argv[2]),'FINAL ('+sys.argv[2]+')')
