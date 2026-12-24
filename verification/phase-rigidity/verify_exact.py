#!/usr/bin/env python3
"""Exact integer/rational certificate for local Fourier-MUB phase rigidity.

No floating point computations are used for the assertion M - 16 I > 0.
The input exponent lists are from the manuscript 12-dimensional phase model:
G=Z_6 x Z_2 with the coordinate order (x,0),(x,1).
"""
from fractions import Fraction
from math import sqrt
import json
from pathlib import Path

E = [
 [0]*12,
 [0,2,5,2,2,4,5,0,0,0,5,4],
 [0,5,5,2,4,3,5,0,0,3,1,0],
 [0,3,5,5,2,3,3,3,2,5,5,3],
]
mods = [
 {},
 dict(zip((0,4,7,10),(2,4,2,4))),
 dict(zip((2,3,5,11),(4,4,2,2))),
]
G = [(x,y) for x in range(6) for y in range(2)]
index = {v:i for i,v in enumerate(G)}
R2=(2,1,-1,-2,-1,1) # 2 Re(zeta**k)
I2=(0,1,1,0,-1,-1)  # 2 Im(zeta**k) / sqrt(3)
# zeta**k = U[k] + V[k]*zeta with zeta^2=zeta-1
U=(1,0,-1,-1,0,1)
V=(0,1,1,0,-1,-1)

def matmul_gram(rows):
    return [[sum(row[i]*row[j] for row in rows) for j in range(11)] for i in range(11)]

def ldl_pivots(matrix):
    n=len(matrix)
    # Exact rational LDL^T factorization of a real symmetric matrix
    L=[[Fraction(int(i==j)) for j in range(n)] for i in range(n)]
    D=[Fraction(0) for _ in range(n)]
    for j in range(n):
        D[j]=Fraction(matrix[j][j])-sum(L[j][k]*L[j][k]*D[k] for k in range(j))
        if D[j]<=0:
            raise ValueError(f'not positive definite at pivot {j+1}: {D[j]}')
        for i in range(j+1,n):
            L[i][j]=(Fraction(matrix[i][j])-sum(L[i][k]*L[j][k]*D[k] for k in range(j)))/D[j]
    return D

def calculate(mod):
    h=[(E[3][i]+mod.get(i,0))%6 for i in range(12)]
    Ar=[];Ai=[]
    for a in E[:3]:
        q=[(h[i]-a[i])%6 for i in range(12)]
        for t in G[1:]:
            cr=ci=0
            rr=[0]*11; ii=[0]*11
            for x_idx,x in enumerate(G):
                x_plus=((x[0]+t[0])%6,(x[1]+t[1])%2)
                y_idx=index[x_plus]
                z=(q[y_idx]-q[x_idx])%6
                cr+=U[z]; ci+=V[z]
                # The derivative is i*zeta^z*(theta[y]-theta[x]).
                if x_idx: rr[x_idx-1]+=I2[z];ii[x_idx-1]-=R2[z]
                if y_idx: rr[y_idx-1]-=I2[z];ii[y_idx-1]+=R2[z]
            if cr or ci:
                raise AssertionError(('reference is not unbiased',a,t,cr,ci))
            Ar.append(rr);Ai.append(ii)
    GR=matmul_gram(Ar);GI=matmul_gram(Ai)
    # Jacobian J has Re rows sqrt(3)/2*Ar, Im rows 1/2*Ai.
    # Thus M=4 J^T J is an INTEGER symmetric Gram matrix.
    M=[[3*GR[i][j]+GI[i][j] for j in range(11)] for i in range(11)]
    Q=[[M[i][j]-(16 if i==j else 0) for j in range(11)] for i in range(11)]
    D=ldl_pivots(Q)
    return h,M,D

report={"convention":"M=4 J^T J; exact LDL^T of M-16I","n":12,"reference_phases":E[:3],"seed_base":E[3],"r":3,"gauge":"theta_(0,0)=0","cases":[]}
for i,mod in enumerate(mods):
    h,M,D=calculate(mod)
    report['cases'].append({
        'id':i, 'seed_exponents':h,
        'modification_indices':sorted(mod),
        'jacobian_rank':11,
        'certificate':'All 11 exact LDL diagonal pivots of M-16 I are positive',
        'LDL_pivots':[str(v) for v in D],
        'M':M,
        'Frobenius_M_trace':sum(M[i][i] for i in range(11)),
    })
    print(f'seed {i}: verified M-16I positive definite; last pivot={D[-1]}')
print('Uniform consequence: sigma_min(J)>2, ||R(theta)||_2 >= 2||theta||_2 -12sqrt(3)||theta||_2^2.')
print('Rigidity radius ||theta||_2 < 1/(6sqrt(3)).')
path=Path(__file__).with_name('exact_certificate.json')
path.write_text(json.dumps(report,ensure_ascii=False,indent=2),encoding='utf8')
print('wrote',path)
