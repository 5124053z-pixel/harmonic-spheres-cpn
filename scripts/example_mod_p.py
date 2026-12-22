# sextic F in P^3 with four cusps = dual of a quartic q-perp ; f = projection from a point (non-full in CP^3)
import random
from ker import *
random.seed(3)
for trial in range(3):
    # quartic binary form q=sum binom q_i ; U = quartics apolar to q ; curve dual to z->(U-basis values)
    q=[random.randrange(p) for _ in range(5)]
    # U: sum (-1)^i u_i q_{4-i}' =0 : a generic hyperplane in quartics
    U=nullsp([q],5); G=[P(u) for u in U]                     # quartic curve G in P^3
    F=null_basis(osc(G,3),4)[0]                               # its dual curve
    g=[random.randrange(p) for _ in range(4)]
    # generic projection to P^2 : three random linear combinations
    L=[[random.randrange(p) for _ in range(4)] for _ in range(3)]
    f=[sum((P([L[i][j]])*F[j] for j in range(4)),O) for i in range(3)]
    print('F full in CP3 ',kernel(F,1)); print('f full in CP2 ',kernel(f,1)); print('f inside CP3  ',kernel(f+[O],1))
