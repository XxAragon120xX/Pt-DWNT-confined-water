import sys, numpy as np
f=open(sys.argv[1]); X=[]; steps=[]
while True:
    l=f.readline()
    if not l: break
    if not l.startswith('ITEM: TIMESTEP'): continue
    s=int(f.readline()); f.readline(); n=int(f.readline()); [f.readline() for _ in range(4)]; f.readline()
    a=np.array([f.readline().split() for _ in range(n)],float); a=a[np.argsort(a[:,0])]
    if steps and s<=steps[-1]: continue
    X.append(a[:,2:5]); steps.append(s)
X=np.array(X); steps=np.array(steps); dt=(steps[1]-steps[0])*0.5/1000; T=len(X); t=np.arange(T)*dt
X=X-X.mean(1,keepdims=True)   # remove COM drift
print('frames',T,'dt ps',dt,'length ps',t[-1])
def msd_fft(x):
    T=x.shape[0]; n=2*T; F=np.fft.rfft(x,n=n,axis=0); S=np.fft.irfft(F*F.conj(),n=n,axis=0)[:T].real/(T-np.arange(T))[:,None]
    D=x**2; Q=2*D.sum(0); out=np.zeros_like(S)
    for m in range(T):
        Q=Q-(D[m-1] if m else 0)-(D[T-m] if m else 0); out[m]=Q/(T-m)
    return out-2*S
M=[msd_fft(X[:,:,k]).mean(1) for k in range(3)]
s=(t>=20)&(t<=500)
Dk=[np.polyfit(t[s],m[s],1)[0]/2*100 for m in M]
print('D per axis x,y,z:',[round(d,2) for d in Dk],' D_3D = %.2f ± %.2f (sd between axes/sqrt3)'%(np.mean(Dk),np.std(Dk,ddof=1)/np.sqrt(3)))
# block error: 4 blocks of 250 ps, fit 10-125 ps
blk=[]
nb=T//4
for b in range(4):
    Y=X[b*nb:(b+1)*nb]; tb=np.arange(nb)*dt; sb=(tb>=10)&(tb<=125)
    blk.append(np.mean([np.polyfit(tb[sb],msd_fft(Y[:,:,k]).mean(1)[sb],1)[0]/2*100 for k in range(3)]))
print('blocks (250 ps):',[round(b,2) for b in blk],'mean %.2f sem %.2f'%(np.mean(blk),np.std(blk,ddof=1)/2))
# Yeh-Hummer finite size correction would need viscosity; report box only
