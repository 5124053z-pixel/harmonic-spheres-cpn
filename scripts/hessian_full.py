# total nullity of first Gauss transform (r=1), n=3: predicted 2*(2*a2+7) by the theorem
import sys,time; from hess import *
import sympy as sy
def a2(C):
    z=sy.symbols('z'); C=[[sy.nsimplify(x) for x in r] for r in C]; f=[sum(c*z**i for i,c in enumerate(r)) for r in C]
    M=[sy.expand(f[i]*sy.diff(f[j],z)-f[j]*sy.diff(f[i],z)) for i in range(len(f)) for j in range(i)]
    M=[m for m in M if m!=0]; g=0
    for m in M: g=sy.gcd(g,m)
    return max(sy.degree(m,z) for m in M)-sy.degree(g,z)
ex={
 'quartic_unram':[[1,0,.3,0,0],[0,2,0,.5,0],[0,0,2.4,0,.4],[0,0,0,1.5,1.2]],
 'quartic_1ram':[[1,0,.3,0,.2],[0,0,2.2,.4,0],[0,0,0,2,.5],[0,0,0,0,1]],
 'quartic_2ram':[[1,0,0,0,0],[0,0,2.4,0,0],[0,0,0,0,1],[0,0,.6,0,0]],
}
del ex['quartic_2ram']
ex['quintic_unram']=[[1,.3,0,0,0,.2],[0,2.2,0,.5,0,0],[0,0,3.1,0,.4,0],[0,0,0,2.5,2,1]]
Ls=[int(x) for x in sys.argv[1].split(',')]
for nm in sys.argv[2:]:
  C=ex[nm]; A=a2(C); d=len(C[0])-1; N=2*A+7
  for L in Ls:
    V,F=ico(L); W,m=weights(V,F); s,mn=psi(C,V); t=time.time(); H=hessian(s,W)
    S=sp.diags(1/np.sqrt(np.repeat(m,6))); B=(S@H@S).tocsc()
    # eigenvalues nearest to 0
    e=sl.eigsh(B,k=2*N+10,sigma=-0.0137,which='LM',return_eigenvectors=False)
    e=e[np.argsort(abs(e))]
    print(nm,'a1',d,'a2',A,'predicted',2*N,'L',L,'min|g|%.1e'%mn,'%.0fs'%(time.time()-t))
    print('   |ev| sorted #%d..%d:'%(2*N-3,2*N+6),np.round(e[2*N-4:2*N+6],4),' max of first %d: %.4f'%(2*N,abs(e[:2*N]).max()),flush=True)
