import sys, numpy as np
sys.argv=[sys.argv[0]]+sys.argv[1:]
exec(open('contraiones_dz.py').read().split("dt = (steps")[0].replace("X, typ, L, steps = read(sys.argv[1])",""))
for s,cat,an,cut in (('acido',4,9,3.6),('basico',8,6,3.2)):
    X,typ,L,steps=read(sys.argv[1].format(s=s))
    d=X[:,typ==cat][:,:,None,:]-X[:,typ==an][:,None,:,:]; d-=L*np.round(d/L); dm=np.sqrt((d**2).sum(-1)).min(2)
    P=(dm<cut)
    blocks=[P[i:i+250].mean() for i in range(0,len(P),250)]
    print(s,'paired fraction per 500 ps:',' '.join(f'{b:.2f}' for b in blocks))
    print(s,'per cation paired fraction:',' '.join(f'{v:.2f}' for v in P.mean(0)))
