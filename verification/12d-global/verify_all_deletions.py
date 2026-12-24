"""Exact integer verification for all coordinate-basis-retaining quadruples."""
from collections import Counter
from itertools import combinations
E=((0,)*12,(0,2,5,2,2,4,5,0,0,0,5,4),(0,5,5,2,4,3,5,0,0,3,1,0),(0,3,5,5,2,3,3,3,2,5,5,3))
R={
(0,1,2):[(0,0,0,3,2,2,0,3,2,2,2,5),(0,0,0,3,4,2,0,3,0,0,4,5),(0,1,0,0,4,1,4,0,0,3,4,4)],
(0,1,3):[(0,1,0,3,0,5,4,3,4,1,0,5),(0,2,0,0,0,2,2,0,4,4,0,2),(0,2,0,0,2,4,2,0,2,2,2,4)],
(0,2,3):[(0,1,0,0,2,1,4,0,4,1,2,4),(0,2,0,3,4,0,2,3,2,2,4,3),(0,2,0,3,4,0,2,3,4,4,4,3)],
(1,2,3):[(0,)*12,(0,0,0,0,0,4,0,0,2,2,0,4),(0,1,0,3,2,3,4,3,0,3,2,3)]}
RING=((1,0),(0,1),(-1,1),(-1,0),(0,-1),(1,-1))
def plus(a,b):return 2*((a//2+b//2)%6)+((a%2)^(b%2))
def zn(v):
 a=b=0
 for z in v:
  x,y=RING[z%6];a+=x;b+=y
 return a,b
def norm(v):
 a,b=zn(v);return a*a+a*b+b*b
for ref,reps in R.items():
 rays=[tuple((h[j]+a*(j//2)+3*b*(j%2))%6 for j in range(12)) for h in reps for a in range(6) for b in range(2)]
 assert len(set(rays))==36
 for h in rays:
  for k in ref:
   for t in range(1,12):assert zn(h[plus(j,t)]-h[j]-E[k][plus(j,t)]+E[k][j] for j in range(12))==(0,0)
 def ip(i,j): return norm(x-y for x,y in zip(rays[i],rays[j]))
 N=[{j for j in range(36) if j!=i and ip(i,j)==0} for i in range(36)]
 bases=[]
 def go(path,S):
  if len(path)==12:bases.append(tuple(path));return
  while len(path)+len(S)>=12:
   x=min(S);S.remove(x);go(path+[x],S&N[x])
 go([],set(range(36)))
 for B in bases:
  assert not any(all(ip(i,j)==12 for j in B) for i in range(36))
 print(ref,'rays',len(rays),'bases',len(bases),'all strong unextendible',True)
