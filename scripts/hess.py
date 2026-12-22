# Direct discretisation of the Dirichlet energy on an icosphere.
# E = sum_edges w_ij (1-|<s_i,s_j>|^2), Hessian along geodesics of CP^n.
import numpy as np, scipy.sparse as sp, scipy.sparse.linalg as sl, sys, time
def ico(L):
    p=(1+5**.5)/2
    V=np.array([(-1,p,0),(1,p,0),(-1,-p,0),(1,-p,0),(0,-1,p),(0,1,p),(0,-1,-p),(0,1,-p),(p,0,-1),(p,0,1),(-p,0,-1),(-p,0,1)],float)
    F=np.array([(0,11,5),(0,5,1),(0,1,7),(0,7,10),(0,10,11),(1,5,9),(5,11,4),(11,10,2),(10,7,6),(7,1,8),(3,9,4),(3,4,2),(3,2,6),(3,6,8),(3,8,9),(4,9,5),(2,4,11),(6,2,10),(8,6,7),(9,8,1)])
    V/=np.linalg.norm(V,axis=1)[:,None]
    R=np.linalg.qr(np.random.default_rng(1).normal(size=(3,3)))[0]; V=V@R
    for _ in range(L):
        n=len(V); E=np.sort(np.vstack([F[:,[0,1]],F[:,[1,2]],F[:,[2,0]]]),axis=1)
        U,inv=np.unique(E,axis=0,return_inverse=True); inv=inv.ravel()
        m=V[U[:,0]]+V[U[:,1]]; m/=np.linalg.norm(m,axis=1)[:,None]; V=np.vstack([V,m])
        a,b,c=(n+inv.reshape(3,-1)); F=np.vstack([np.c_[F[:,0],a,c],np.c_[F[:,1],b,a],np.c_[F[:,2],c,b],np.c_[a,b,c]])
    return V,F
def weights(V,F):
    n=len(V); W=sp.csr_matrix((n,n)); m=np.zeros(n)
    for a,b,c in((0,1,2),(1,2,0),(2,0,1)):
        i,j,k=F[:,a],F[:,b],F[:,c]; x=V[i]-V[k]; y=V[j]-V[k]
        cr=np.linalg.norm(np.cross(x,y),axis=1); W=W+sp.coo_matrix(((x*y).sum(1)/cr/2,(i,j)),(n,n)).tocsr()
        np.add.at(m,k,cr/6)
    return sp.triu(W+W.T,1).tocoo(),m
def psi(C,V):
    """first Gauss transform of polynomial curve; C[i]=coefs (low to high); homogeneous evaluation"""
    C=np.array(C,complex); d=C.shape[1]-1
    X=V[:,0]+1j*V[:,1]; t=V[:,2]; up=t>0
    u=np.where(up,1+t,np.conj(X)); v=np.where(up,X,1-t)   # z=v/u
    r=np.sqrt(abs(u)**2+abs(v)**2); u/=r; v/=r
    k=np.arange(d+1); 
    pw=lambda x,e:np.where(e>=0,x[:,None]**np.maximum(e,0),0)
    fu=(k*0+(d-k))*pw(u,d-k-1)*pw(v,k); fv=k*pw(u,d-k)*pw(v,k-1)
    A=fu@C.T; B=fv@C.T   # osculating plane = span(A,B) off ramification
    f=(pw(u,d-k)*pw(v,k))@C.T; f/=np.linalg.norm(f,axis=1)[:,None]
    g=-np.conj(v)[:,None]*A+np.conj(u)[:,None]*B     # transversal derivative
    g-=(np.conj(f)*g).sum(1)[:,None]*f; nn=np.linalg.norm(g,axis=1)
    return g/nn[:,None],nn.min()
def hessian(s,W,normal_only=False):
    n,N=s.shape; i,j,w=W.row,W.col,W.data
    c=(np.conj(s[i])*s[j]).sum(1); 
    dg=np.zeros(n); np.add.at(dg,i,w*abs(c)**2); np.add.at(dg,j,w*abs(c)**2)
    if normal_only:
        # u=x in a constant direction: 2Re(conj(c) conj(x_i) x_j)
        M=sp.coo_matrix((-w*np.conj(c),(i,j)),(n,n)).tocsr(); return (sp.diags(dg)+M+M.conj().T).tocsc()
    T=np.zeros((n,N,N-1),complex)
    for a in range(n): T[a]=np.linalg.svd(s[a].conj()[None])[2][1:].conj().T
    p=N-1; R=np.concatenate([T,1j*T],2)   # real basis, 2p columns
    # l=<u_i,s_j>+<s_i,u_j>, q=<u_i,u_j>
    li=np.einsum('eak,ea->ek',np.conj(R[i]),s[j]); lj=np.einsum('ea,eak->ek',np.conj(s[i]),R[j])
    q=np.einsum('eak,eal->ekl',np.conj(R[i]),R[j])
    re=lambda x,y:np.einsum('ek,el->ekl',np.conj(x),y).real
    Bij=-w[:,None,None]*(re(li,lj)+(np.conj(c)[:,None,None]*q).real)
    D=np.zeros((n,2*p,2*p)); np.add.at(D,i,-w[:,None,None]*re(li,li)); np.add.at(D,j,-w[:,None,None]*re(lj,lj))
    D+=dg[:,None,None]*np.eye(2*p)
    b=2*p; r,cc=np.meshgrid(np.arange(b),np.arange(b),indexing='ij')
    def blk(I,J,X): return sp.coo_matrix((X.ravel(),((I[:,None,None]*b+r).ravel(),(J[:,None,None]*b+cc).ravel())),(n*b,n*b)).tocsr()
    H=blk(i,j,Bij); return (H+H.T+blk(np.arange(n),np.arange(n),D)).tocsc()
def spec(H,m,k,sig):
    d=len(m); b=H.shape[0]//d; S=sp.diags(1/np.sqrt(np.repeat(m,b))); A=(S@H@S).tocsc()
    return np.sort(sl.eigsh(A,k=k,sigma=sig,which='LM',return_eigenvectors=False))
