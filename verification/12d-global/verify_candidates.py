"""Exact arithmetic independent candidate/basis check. This does NOT prove completeness.
The modular Laurent rank certificate in check_global_mub.py supplies completeness.
"""
from collections import Counter
from itertools import combinations
E=((0,)*12,(0,2,5,2,2,4,5,0,0,0,5,4),(0,5,5,2,4,3,5,0,0,3,1,0),(0,3,5,5,2,3,3,3,2,5,5,3))
H=((0,0,0,3,2,2,0,3,2,2,2,5),(0,0,0,3,4,2,0,3,0,0,4,5),(0,1,0,0,4,1,4,0,0,3,4,4))
ROOT=((1,0),(0,1),(-1,1),(-1,0),(0,-1),(1,-1))
def add(j,t): return 2*((j//2+t//2)%6)+((j%2)^(t%2))
def zsum(vals):
 a=b=0
 for e in vals:
  x,y=ROOT[e%6];a+=x;b+=y
 return a,b
def norm2(x):
 a,b=x;return a*a+a*b+b*b
R=[tuple((v[j]+a*(j//2)+3*b*(j%2))%6 for j in range(12)) for v in H for a in range(6) for b in range(2)]
assert len(set(R))==36
for h in R:
 for k in range(3):
  for t in range(1,12):
   assert zsum(h[add(j,t)]-h[j]-E[k][add(j,t)]+E[k][j] for j in range(12))==(0,0)
print('36 distinct normalized rays, all Fourier correlations zero')
def gm(i,j): return norm2(zsum(a-b for a,b in zip(R[i],R[j])))
for i in range(36):
 for j in range(36):
  if i!=j and i//12==j//12:assert gm(i,j)==0
for k,l in combinations(range(3),2):
 for i in range(k*12,k*12+12):assert Counter(gm(i,j) for j in range(l*12,l*12+12))=={0:4,12:6,36:2}
nb=[{j for j in range(36) if i!=j and gm(i,j)==0} for i in range(36)]
bases=[]
def go(A,B):
 if len(A)==12:bases.append(tuple(A));return
 while len(A)+len(B)>=12:
  i=min(B);B.remove(i);go(A+[i],B&nb[i])
go([],set(range(36)))
assert sorted(bases)==[tuple(range(12)),tuple(range(12,24)),tuple(range(24,36))]
for B in bases:
 for i in range(36):assert any(gm(i,j)!=12 for j in B)
print('3 and only 3 orthonormal 12-cliques; all strongly unextendible')
print('216 phase distance counts:',sorted(Counter(sum((v[j]+o)%6!=E[3][j] for j in range(12)) for v in R for o in range(6)).items()))
