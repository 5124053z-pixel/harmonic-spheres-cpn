import sys,time; from hess import *
def C(k): return [[3-k,0,0,k,0,0,0],[0,0,5-k,0,0,k-2,0],[0,0,0,6-k,0,0,k-3]]
for L in (5,6,7):
    V,F=ico(L); W,m=weights(V,F)
    for k in (4,4.2,4.5,3.7):
        s,mn=psi(C(k),V); t=time.time(); e=spec(hessian(s,W,True),m,10,-0.011)
        print('L',L,'kappa',k,'min|g|%.1e'%mn,np.round(e,5),'%.0fs'%(time.time()-t),flush=True)
