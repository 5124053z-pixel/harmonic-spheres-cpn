# full maps in CP^n built from prescribed c_1..c_n (iterated integrals); test ker = expected
import sys, random, time
from ker import *
def integ(f): return P([random.randrange(p)]+[int(f[i])*pow(i+1,-1,p)%p for i in range(f.degree()+1)])
def curve(cs):
    # e_n=(..0,1); f = (1, I(c1), I(c1 I c2)...) built from the last frame vector
    n=len(cs); v=[P([1])]
    fr=[[P([1])]]
    cur=[P([1])]
    for c in reversed(cs): cur=[P([1])]+[integ(c*x) for x in cur]
    return cur
def rts(ms):
    f=P([1]); 
    for a,m in ms: f*=P([-a,1])**m
    return f
seed=int(sys.argv[1]); random.seed(seed); t0=time.time(); tot=bad=0; worst=[]
while time.time()-t0<float(sys.argv[2]):
    n=random.choice([2,3,3,4,4,5]); k=random.randrange(1,5); pts=random.sample(range(1,10**6),k); mode=random.random()
    cs=[]
    for i in range(n):
        mm=random.choice([0,1,2,4]) if n<5 else random.choice([0,1,2])
        cs.append(rts([(a,random.randrange(mm+1) if mode<.6 else mm) for a in pts]))
    f=curve(cs); d=deg(f)
    if d>45: continue
    for r in range(1,n):
        R=kernel(f,r); tot+=1
        if R['ker']!=R['expected']:
            bad+=1; print('DIFF',[c.degree() for c in cs],[c.factor()[1] and sorted((m) for _,m in c.factor()[1]) for c in cs],R,flush=True)
print('seed',seed,'tested',tot,'bad',bad)
