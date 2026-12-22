# n=4,r=1 (a1-coefficient is nonzero there) and the total Hessian of the non-full sextic in CP^3
import time; from hess import *
Z=[0]*7
def Cs(k): return [[3-k,0,0,k,0,0,0],[0,0,5-k,0,0,k-2,0],[0,0,0,6-k,0,0,k-3],Z]
jobs=[('n4 quintic a1=5 a2=8',[[1,.3,0,0,0,.2],[0,2.2,0,.5,0,0],[0,0,3.1,0,.4,0],[0,0,0,3,.6,0],[0,0,0,0,1.8,1.1]],58,(3,4,5)),
 ('n4 quintic 1 ram a1=5 a2=7',[[1,0,.3,0,0,.2],[0,0,3.1,0,.4,0],[0,0,0,3,.6,0],[0,0,0,0,2.2,.3],[0,0,0,0,0,1]],52,(3,4,5)),
 ('nonfull CP3 kappa=4',Cs(4),42,(5,6)),('nonfull CP3 kappa=4.5',Cs(4.5),38,(5,6))]
for nm,C,P,Ls in jobs:
  for L in Ls:
    V,F=ico(L); W,m=weights(V,F); s,mn=psi(C,V); t=time.time(); H=hessian(s,W); b=2*(s.shape[1]-1)
    S=sp.diags(1/np.sqrt(np.repeat(m,b)))
    e=sl.eigsh((S@H@S).tocsc(),k=P+10,sigma=-0.0137,which='LM',return_eigenvectors=False); e=e[np.argsort(abs(e))]
    print(nm,'predicted',P,'L',L,'%.0fs'%(time.time()-t),'\n  |ev| #%d..%d'%(P-3,P+6),np.round(e[P-4:P+6],4),flush=True)
