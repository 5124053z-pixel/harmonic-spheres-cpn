# exact checks for the example: cusps, plane quartic osculation data, rank of the cusp conditions
from sympy import *
z,k=symbols('z k')
f=[k*z**3+3-k, z**2*((k-2)*z**3+5-k), z**3*((k-3)*z**3+6-k)]
P=z*(z**3-1)
M=[expand(f[i]*diff(f[j],z)-f[j]*diff(f[i],z)) for i,j in ((0,1),(0,2),(1,2))]
q=[cancel(m/P) for m in M]
print('minors/z(z^3-1):',[factor(x) for x in q])
print('kappa=4 dual curve:',[factor(x.subs(k,4)) for x in q],'gcd',gcd_list([expand(x.subs(k,4)) for x in q]),'gcd of f',gcd_list([x.subs(k,4) for x in f]))
# conditions on sextics g: f_i g' - g f_i' =0 at each cusp, using a coordinate nonzero there
w=Rational(-1,2)+sqrt(3)*I/2
rows=[]
for p,i in ((0,0),(1,0),(w,0),(w**2,0)):
    a=f[i].subs(z,p); b=diff(f[i],z).subs(z,p)
    rows.append([simplify(expand(a*diff(z**m,z).subs(z,p)-b*(z**m).subs(z,p))) for m in range(7)])
A=Matrix(rows); mins=set()
from itertools import combinations
for c in combinations(range(7),4):
    m=factor(simplify(A[:,c].det())); 
    if m!=0: mins.add(m)
print('nonzero 4x4 minors:',mins); print('rank at 4:',A.subs(k,4).applyfunc(simplify).rank())
F=[x.subs(k,4) for x in f]+[z**4]
print('F: all 2x2 minors divisible by z(z^3-1):',all(rem(expand(F[i]*diff(F[j],z)-F[j]*diff(F[i],z)),expand(P),z)==0 for i,j in combinations(range(4),2)))
D=[cancel(x.subs(k,4)) for x in q]; G=D+[z**2]
m2=[expand(G[i]*diff(G[j],z)-G[j]*diff(G[i],z)) for i,j in combinations(range(4),2)]
print('dual, degrees',[degree(x,z) for x in D],'gcd of minors of D',factor(gcd_list(m2[:0]+[expand(D[i]*diff(D[j],z)-D[j]*diff(D[i],z)) for i,j in combinations(range(3),2)])),' with z^2:',factor(gcd_list(m2)))
