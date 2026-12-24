"""Exact integer/rational checks of recovered historical CHM claims."""
from fractions import Fraction
from itertools import combinations, product

E=((0,)*12,(0,2,5,2,2,4,5,0,0,0,5,4),(0,5,5,2,4,3,5,0,0,3,1,0),(0,3,5,5,2,3,3,3,2,5,5,3))
H=((0,0,0,3,2,2,0,3,2,2,2,5),(0,0,0,3,4,2,0,3,0,0,4,5),(0,1,0,0,4,1,4,0,0,3,4,4))
R=(2,1,-1,-2,-1,1); I=(0,1,1,0,-1,-1)
def add(j,t): return 2*((j//2+t//2)%6)+((j%2)^(t%2))
def sub(j,t): return 2*((j//2-t//2)%6)+((j%2)^(t%2))
def roots(es): return tuple(sum(v[e%6] for e in es) for v in (R,I))
# Exact PSD by rational Schur complements.
def psd(M):
 M=[list(map(Fraction,r)) for r in M]
 for k in range(len(M)):
  p=M[k][k]
  if p<0:return False
  if p==0:
   if any(M[k][j] for j in range(k+1,len(M))):return False
   continue
  for i in range(k+1,len(M)):
   for j in range(i,len(M)):
    M[i][j]-=M[i][k]*M[k][j]/p
    M[j][i]=M[i][j]
 return True
count=0
for size in (1,2,3):
 for A in combinations(range(12),size):
  n=2*size
  G=[[0]*n for _ in range(n)]
  difference={sub(x,y) for x in A for y in A}
  loc={x:2*j for j,x in enumerate(A)}
  for a in range(3):
   q=[(E[3][x]-E[a][x])%6 for x in range(12)]
   for t in range(1,12):
    if t in difference:continue
    rr=[0]*n;ii=[0]*n
    for x in range(12):
     y=add(x,t); k=(q[y]-q[x])%6
     if y in loc:
      j=loc[y];rr[j]+=R[k];ii[j]+=I[k];rr[j+1]-=3*I[k];ii[j+1]+=R[k]
     if x in loc:
      j=loc[x];rr[j]+=R[k];ii[j]+=I[k];rr[j+1]+=3*I[k];ii[j+1]-=R[k]
    for i,j in product(range(n),repeat=2): G[i][j]+=rr[i]*rr[j]+3*ii[i]*ii[j]
  for i in range(n):G[i][i]-=8*(1 if i%2==0 else 3)
  assert psd(G),A
  count+=1
assert count==298
print('CHM-014: all 298 exact PSD checks passed')

# Joint Jacobian; rank 33 mod prime certifies rational full column rank.
def rankmod(M,p=1009):
 M=[[x%p for x in row] for row in M]; rank=0
 for j in range(len(M[0])):
  k=next((k for k in range(rank,len(M)) if M[k][j]),None)
  if k is None:continue
  M[k],M[rank]=M[rank],M[k]
  a=M[rank]; inv=pow(a[j],-1,p); a[:]=[x*inv%p for x in a]
  for b in M[rank+1:]:
   m=b[j]
   if m:b[:]=[(u-m*v)%p for u,v in zip(b,a)]
  rank+=1
 return rank
J=[]
for a,b in combinations(range(4),2):
 q=[(E[b][x]-E[a][x])%6 for x in range(12)]
 for t in range(1,12):
  assert roots([(q[add(x,t)]-q[x])%6 for x in range(12)])==(0,0)
  rr=[0]*33;ii=[0]*33
  for x in range(12):
   y=add(x,t); k=(q[y]-q[x])%6
   for basis,sgn in ((a,-1),(b,1)):
    if basis:
     for pos,s in ((y,sgn),(x,-sgn)):
      if pos:
       j=(basis-1)*11+pos-1;rr[j]-=s*I[k];ii[j]+=s*R[k]
  J.extend((rr,ii))
assert rankmod(J)==33
print('CHM-016: joint Jacobian full column rank 33 over Q (mod 1009 certificate)')

# 216-vector graph and Pappus isomorphism via line graph + exact backtracking.
V=sorted({tuple((v[j]+a*(j//2)+3*b*(j%2)+o)%6 for j in range(12)) for v in H for a in range(6) for b in range(2) for o in range(6)})
assert len(V)==216
N=[set() for _ in V]
for i,j in combinations(range(len(V)),2):
 if sum(x!=y for x,y in zip(V[i],V[j]))==4:N[i].add(j);N[j].add(i)
assert all(len(n)==4 for n in N)
def components():
 todo=set(range(216))
 while todo:
  u=min(todo); S={u}; st=[u]
  while st:
   v=st.pop()
   for w in N[v]-S:S.add(w);st.append(w)
  todo-=S;yield S
# 9 points, 9 lines; build 27 edges and join incident edges.
edges=[(3*x+y,9+3*k+c) for x,y in product(range(3),repeat=2) for k,c in enumerate((x,y,(x+y)%3))]
P=[{j for j,f in enumerate(edges) if j!=i and set(e)&set(f)} for i,e in enumerate(edges)]
def isomorphic(A,B):
 mapping={};used=set()
 def rec():
  if len(mapping)==len(A):return True
  u=max((u for u in range(len(A)) if u not in mapping),key=lambda i:len(A[i]&mapping.keys()))
  for v in range(len(B)):
   if v in used or len(A[u])!=len(B[v]):continue
   if all((w in A[u])==(z in B[v]) for w,z in mapping.items()):
    mapping[u]=v;used.add(v)
    if rec():return True
    used.remove(v);del mapping[u]
  return False
 return rec()
cs=list(components());assert len(cs)==8
for S in cs:
 assert len(S)==27
 ids={u:i for i,u in enumerate(sorted(S))}
 A=[{ids[v] for v in N[u]} for u in sorted(S)]
 assert isomorphic(A,P)
print('CHM-015: 216 vertices, 432 edges; eight components isomorphic to Pappus line graph')

# Exact 2 core families and common ER row pairs.
A=(E[0],(0,2,0,0,2,4,2,0,2,2,2,4),(0,2,0,3,4,0,2,3,2,2,4,3),(0,4,0,3,4,4,4,3,0,0,4,1))
B=(E[0],A[1],(0,0,0,3,4,2,0,3,0,0,4,5),(0,2,0,3,4,0,2,3,4,4,4,3))
pairs=((2,3),(1,6),(8,9),(4,10),(5,11),(0,7))
assert sorted(sum(pairs,()))==list(range(12))
for core in (A,B):
 for a,b in combinations(core,2):
  q=[(b[x]-a[x])%6 for x in range(12)]
  for t in range(1,12):assert roots([(q[add(x,t)]-q[x])%6 for x in range(12)])==(0,0)
 for a in core:
  for r,s in pairs:
   for j in range(12):
    assert (a[r]-a[s]+(r//2-s//2)*(j//2)+3*(r%2-s%2)*(j%2))%6 in (0,3)
print('CHM-018: two exact MUB cores and six common ER pairs verified')

# Reproduce the polynomial gcd used by the displayed three-parameter locking.
import sympy as sp
c=sp.symbols("c"); z=sp.Rational(1,2)+sp.I*sp.sqrt(3)/2
Q=-c**5+2*c**4+2*c**3+2*c**2+2*c+3*z-1
Qstar=sp.expand(c**5*sp.conjugate(Q.subs(c,1/sp.conjugate(c))))
P1=sp.Poly(Q,c,extension=[sp.sqrt(3),sp.I]); P2=sp.Poly(Qstar,c,extension=[sp.sqrt(3),sp.I])
assert sp.simplify(sp.gcd(P1,P2).monic().as_expr()-(c+z))==0
def norm2(t):return sp.simplify(sp.expand_complex(t*sp.conjugate(t)))
assert norm2(2-3*z+(-2+2*z)*(-z))==13
assert norm2(1+(z-1)*(-z)**(-5))==4
print('CHM-017: exact unit-circle gcd and excluded root norm checks passed')
