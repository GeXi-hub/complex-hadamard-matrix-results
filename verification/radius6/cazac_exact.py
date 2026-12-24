#!/usr/bin/env python3
"""Original Fourier autocorrelation exact check in Q(sqrt(-3)), no floats."""
import sympy as sp
from lifting_rank import E,G,idx,T
ROOT=[(sp.S.One,sp.S.Zero),(sp.Rational(1,2),sp.Rational(1,2)),
      (sp.Rational(-1,2),sp.Rational(1,2)),(-sp.S.One,sp.S.Zero),
      (sp.Rational(-1,2),sp.Rational(-1,2)),(sp.Rational(1,2),sp.Rational(-1,2))]
def prod(a,b):return a[0]*b[0]-3*a[1]*b[1], a[0]*b[1]+a[1]*b[0]
def conj(a):return a[0],-a[1]
def zero(a):return a[0]==0 and a[1]==0

def check(A,delta):
    """Input delta_j=(Re delta, Im delta/sqrt(3)) for ordered A indices.
    Return (is_exact_CAZAC_for_all_3_refs, first_nonzero_witness)."""
    lams=[(sp.S.One,sp.S.Zero) for _ in range(12)]
    for j,(x,y) in zip(A,delta):lams[j]=(1+x,y)
    for r,a in enumerate(E[:3]):
        q=[prod(ROOT[(E[3][i]-a[i])%6],lams[i]) for i in range(12)]
        for t in T:
            v=(sp.S.Zero,sp.S.Zero)
            for i,u in enumerate(G):
                nxt=idx[((u[0]+t[0])%6,(u[1]+t[1])%2)]
                xx=prod(q[nxt],conj(q[i]));v=(v[0]+xx[0],v[1]+xx[1])
            if not zero(v):return False,{'ref':r,'shift':list(t),'autocorr':list(map(str,v))}
    return True,None
