# dim of kernel of the linearized equation dW_r in W_{r+1} for harmonic maps S^2 -> CP^{N-1}, exact over F_p
import sys, random
from flint import nmod_poly, nmod_mat
p=2147483629
P=lambda c: nmod_poly([int(x)%p for x in c],p)
O=P([0])
def null_basis(M,N):
    """minimal basis of the saturated module {v in F_p[z]^N : M v = 0}, rows M given as lists of polys"""
    basis=[]
    from flint import nmod_mat
    rk=pmrank(M,N); need=N-rk; D=0; md=max((x.degree() for r in M for x in r),default=0)
    while len(basis)<need:
        rows=[]
        for r in M:
            for k in range(D+md+1):
                rows.append([int(r[j][k-e]) if 0<=k-e<=r[j].degree() else 0 for j in range(N) for e in range(D+1)])
        K=nullsp(rows,N*(D+1))
        old=[[ (int(b[j][e-s]) if 0<=e-s<=b[j].degree() else 0) for j in range(N) for e in range(D+1)] for b in basis for s in range(D-deg(b)+1)]
        r0=rank(old,N*(D+1))
        for v in K:
            r1=rank(old+[v],N*(D+1))
            if r1>r0:
                old.append(v); r0=r1; basis.append([P(v[j*(D+1):(j+1)*(D+1)]) for j in range(N)])
        D+=1
    return basis
def deg(b): return max(x.degree() for x in b)
def rank(rows,n):
    if not rows: return 0
    return nmod_mat(len(rows),n,[int(x)%p for r in rows for x in r],p).rank()
def nullsp(rows,n):
    X,nu=nmod_mat(len(rows),n,[int(x)%p for r in rows for x in r],p).nullspace()
    return [[int(X[i,j]) for i in range(n)] for j in range(nu)]
def pmrank(M,N):
    a=random.randrange(p); return rank([[int(x(a)) for x in r] for r in M],N)
def express(v,B,N):
    """v = sum c_i B_i with polynomial c_i (B basis of a saturated module)"""
    dv=max(deg(v),0); un=[(i,e) for i in range(len(B)) for e in range(max(dv-deg(B[i])+1,0))]
    rows=[]
    for j in range(N):
        for k in range(dv+1):
            rows.append([int(B[i][j][k-e]) if 0<=k-e<=B[i][j].degree() else 0 for i,e in un]+[-(int(v[j][k]) if k<=v[j].degree() else 0)])
    K=nullsp(rows,len(un)+1); K=[x for x in K if x[-1]]; assert len(K)==1,len(K)
    t=pow(K[0][-1],-1,p); c=[[0]*(dv+1) for _ in B]
    for (i,e),x in zip(un,K[0]): c[i][e]=x*t%p
    return [P(x) for x in c]
der=lambda v:[x.derivative() for x in v]
def osc(f,r):
    M=[f]
    for _ in range(r-1): M.append(der(M[-1]))
    return M[:r]
def kernel(f,r):
    N=len(f)
    A0=null_basis(osc(f,r),N); A1=null_basis(osc(f,r+1),N)     # annihilators of W_r, W_{r+1}
    W0=null_basis(A0,N); W1=null_basis(A1,N)
    a,b=sum(map(deg,W0)),sum(map(deg,W1)); n=N-1
    S=[express(s,W1,N) for s in W0]; Pm=[express(der(s),W1,N) if any(x!=O for x in der(s)) else [O]*len(W1) for s in W0]
    T=[express(l,A0,N) for l in A1]; Q=[express(der(l),A0,N) if any(x!=O for x in der(l)) else [O]*len(A0) for l in A1]
    idx={};
    for i,t in enumerate(W1):
        for k,l in enumerate(A1):
            for e in range(deg(t)+deg(l)+1): idx['x',i,k,e]=len(idx)
    for j,s in enumerate(W0):
        for m,l in enumerate(A0):
            for e in range(deg(s)+deg(l)+1): idx['y',j,m,e]=len(idx)
    nv=len(idx); eqA={}; eqD={}
    def add(E,key,pol,var,dvar,sgn,diff=False):
        for e in range(dvar+1):
            for q in range(pol.degree()+1):
                c=int(pol[q])*sgn; k=e+q
                if diff: c*=k; k-=1
                if c%p and k>=0:
                    row=E.setdefault(key+(k,),{}); v=idx[var+(e,)]; row[v]=(row.get(v,0)+c)%p
    for j,s in enumerate(W0):
        for k,l in enumerate(A1):
            for i,t in enumerate(W1):
                D=deg(t)+deg(l)
                add(eqA,(j,k),S[j][i],('x',i,k),D,1); add(eqD,(j,k),Pm[j][i],('x',i,k),D,1); add(eqD,(j,k),S[j][i],('x',i,k),D,-1,True)
            for m,l0 in enumerate(A0):
                D=deg(s)+deg(l0)
                add(eqA,(j,k),T[k][m],('y',j,m),D,-1); add(eqD,(j,k),Q[k][m],('y',j,m),D,1)
    def rk(E):
        M=nmod_mat(len(E),nv,p)
        for u,r_ in enumerate(E.values()):
            for v,c in r_.items(): M[u,v]=c
        return M.rank()
    dA=nv-rk(eqA); ker=nv-rk({**{('A',)+k:v for k,v in eqA.items()},**{('D',)+k:v for k,v in eqD.items()}})
    exp=(n+1-2*r)*b+(2*r+1-n)*a+r*(n+1-r)+(n-r)+r*(n-r)
    chiA=(n+1)*b+(r+1)*a-r*b+r+(r+1)*(n-r)
    return dict(n=n,r=r,d=deg(f),degW=(a,b),dimA=dA,chiA=chiA,ker=ker,expected=exp)
