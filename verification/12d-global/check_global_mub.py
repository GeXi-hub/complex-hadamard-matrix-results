"""Exact unrestricted d=12 Fourier-completion certificate. Requires Python 3 + NumPy.
Run: python check_global_mub.py [--all-quartets] [--primes 13 19].
By default keeps the coordinate basis and Fourier references 0,1,2.
Integer arrays are used solely for algebra in finite fields.
"""
from argparse import ArgumentParser
from collections import Counter, defaultdict
from itertools import combinations, combinations_with_replacement, product
import numpy as np

W=((0,)*12,(0,2,5,2,2,4,5,0,0,0,5,4),(0,5,5,2,4,3,5,0,0,3,1,0),(0,3,5,5,2,3,3,3,2,5,5,3))
RAYS={
(0,1,2):[(0,0,0,3,2,2,0,3,2,2,2,5),(0,0,0,3,4,2,0,3,0,0,4,5),(0,1,0,0,4,1,4,0,0,3,4,4)],
(0,1,3):[(0,1,0,3,0,5,4,3,4,1,0,5),(0,2,0,0,0,2,2,0,4,4,0,2),(0,2,0,0,2,4,2,0,2,2,2,4)],
(0,2,3):[(0,1,0,0,2,1,4,0,4,1,2,4),(0,2,0,3,4,0,2,3,2,2,4,3),(0,2,0,3,4,0,2,3,4,4,4,3)],
(1,2,3):[(0,)*12,(0,0,0,0,0,4,0,0,2,2,0,4),(0,1,0,3,2,3,4,3,0,3,2,3)]}
G=tuple(range(12))
def plus(j,t):return 2*((j//2+t//2)%6)+(j%2 ^ t%2)
def minus(j,t):return 2*((j//2-t//2)%6)+(j%2 ^ t%2)
# Integral basis (1,zeta) of Z[zeta], zeta^2=zeta-1.
ROOT=((1,0),(0,1),(-1,1),(-1,0),(0,-1),(1,-1))
def zero(powers):
    u=v=0
    for t in powers:
        a,b=ROOT[t%6];u+=a;v+=b
    return u==v==0
def get_rays(ref):
    rays=[tuple((x+a*(j//2)+3*b*(j%2))%6 for j,x in enumerate(h))
          for h in RAYS[ref] for a in range(6) for b in range(2)]
    assert len(set(rays))==36 and all(h[0]==0 for h in rays)
    assert all(zero(h[plus(j,t)]-h[j]-W[k][plus(j,t)]+W[k][j] for j in G)
               for k in ref for t in G[1:] for h in rays)
    for a,b in (combinations(range(3),2) if ref==(0,1,2) else []):
        N=[{j for j in range(12) if zero(x-y for x,y in zip(h,rays[12*b+j]))} for h in rays[12*a:12*a+12]]
        assert all(len(v)==4 for v in N) and len({tuple(sorted(v)) for v in N})==12
    return rays
# Laurent exponents are encoded in base 32. All coordinates in use lie in [-2,3];
# centered decoding is unique. Packed addition implements ordinary vector addition.
UNIT=tuple(1<<(5*j) for j in G)
OFFSET=16*sum(UNIT)
def unpack(n):return tuple((((n+OFFSET)>>(5*j)) & 31)-16 for j in G)
def weight(v):return 2*(sum(j//2*a for j,a in enumerate(v))%6)+sum(j%2*a for j,a in enumerate(v))%2
def bidegree(a,b):
    pos=[sum(v) for v in combinations_with_replacement(UNIT,a)]
    neg=[sum(v) for v in combinations_with_replacement(UNIT,b)]
    mons={x-y for x in pos for y in neg}
    out=defaultdict(list)
    for m in sorted(mons):out[weight(unpack(m))].append(m)
    return out

def rank_mod(matrix,p):
    # Only 13 and 19 are used; residues and their products fit signed int32.
    x=np.asarray(matrix,dtype=np.int32).copy()
    piv=0
    for j in range(x.shape[1]):
        if piv==len(x):break
        candidates=np.flatnonzero(x[piv:,j])
        if not len(candidates):continue
        k=piv+candidates[0]
        if k!=piv:x[[k,piv]]=x[[piv,k]]
        x[piv,j:]=(x[piv,j:]*pow(int(x[piv,j]),-1,p))%p
        affected=piv+1+np.flatnonzero(x[piv+1:,j])
        x[affected,j:]=(x[affected,j:]-x[affected,j,None]*x[piv,j:])%p
        piv+=1
    return piv

def matrix(ref,degree,low,high,p,rt):
    idx={m:j for j,m in enumerate(high[degree])}
    result=np.zeros((2211,len(idx)),dtype=np.int32)
    row=0
    for t in G[1:]:
        terms=[UNIT[plus(j,t)]-UNIT[j] for j in G]
        coeff=[[pow(rt,(W[k][j]-W[k][plus(j,t)])%6,p) for j in G] for k in ref]
        for m in low[minus(degree,t)]:
            cols=[idx[m+s] for s in terms]
            for val in coeff:
                result[row,cols]=val;row+=1
    assert row==2211 and len(idx)==1563
    return result

def run(all_quartets,primes):
    low=bidegree(2,1);high=bidegree(3,2)
    exps=np.array([unpack(m) for g in G for m in low[g]],dtype=np.int32)
    assert exps.shape==(804,12)
    for ref in RAYS if all_quartets else [(0,1,2)]:
        rays=get_rays(ref)
        edges={i:{j for j in range(36) if i!=j and zero(x-y for x,y in zip(rays[i],rays[j]))} for i in range(36)}
        def complete(chosen,available):
            if len(chosen)==12:
                yield chosen
                return
            while len(chosen)+len(available)>=12:
                i=min(available);available.remove(i)
                yield from complete(chosen+[i],available & edges[i])
        bases=list(complete([],set(range(36))))
        def is_unbiased(x,y):
            v=[(a-b)%6 for a,b in zip(x,y)]
            # Normalized rays, common norm: squared unnormalized overlap = 12.
            a,b=map(sum,zip(*(ROOT[e] for e in v)))
            return a*a+a*b+b*b==12
        extensions=[sum(all(is_unbiased(rays[i],rays[j]) for i in basis) for j in range(36)) for basis in bases]
        print('basis census',ref,len(bases),'sizes of admissible sixth-ray sets',dict(Counter(extensions)),flush=True)
        for p in primes:
            rt=next(a for a in range(2,p) if (a*a-a+1)%p==0)
            assert pow(rt,3,p)==p-1 and pow(rt,2,p)!=1
            powers=np.array([pow(rt,k,p) for k in range(6)],dtype=np.int32)
            evaluations=powers[(np.array(rays)@exps.T)%6]
            rank=rank_mod(evaluations,p)
            ranks=[rank_mod(matrix(ref,g,low,high,p,rt),p) for g in G]
            print('references',ref,'prime',p,'zeta',rt,'low evaluation rank',rank,'high block ranks',ranks,flush=True)
            assert rank==36 and ranks==[1560]*12
        if ref==(0,1,2):
            raw=Counter(sum((h[j]+a)%6!=W[3][j] for j in G) for h in rays for a in range(6))
            proj=Counter(min(sum((h[j]+a)%6!=W[3][j] for j in G) for a in range(6)) for h in rays)
            print('raw mu6-scaled Hamming distribution',sorted(raw.items()))
            print('projective Hamming distribution',sorted(proj.items()))
if __name__=='__main__':
    ap=ArgumentParser();ap.add_argument('--all-quartets',action='store_true');ap.add_argument('--primes',nargs='+',type=int,choices=[13,19],default=[13,19])
    args=ap.parse_args();run(args.all_quartets,args.primes)
