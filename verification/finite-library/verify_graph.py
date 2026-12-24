"""Exact sixth-root autocorrelation and graph audit; no floating point."""
from itertools import product
G=list(product(range(6),range(2)))
idx={g:i for i,g in enumerate(G)}
R=((1,0),(0,1),(-1,1),(-1,0),(0,-1),(1,-1))
S=({(0,1),(3,0)},{(2,0),(5,0)},{(2,1),(5,1)},{(4,0),(4,1)})
shifts=[[idx[((x+a)%6,(y+b)%2)] for x,y in G] for a,b in G[1:]]
def corrzero(f):
 for p in shifts:
  terms=[R[(f[p[i]]-f[i])%6] for i in range(12)]
  if sum(a for a,b in terms) or sum(b for a,b in terms):return False
 return True
def L(c):
 a,b,d,e=c;return b,(d+e)%3,(a+d)%3,(a+b+e)%3
P=[(e,c) for e in range(2) for c in product(range(3),repeat=4)]
functions=[tuple((3*e*(x%2)*y+2*sum(c[j] for j in range(4) if (x,y) in S[j]))%6 for x,y in G) for e,c in P]
assert len({(e,L(c)) for e,c in P})==162
def canonical(f):
 return min(tuple((f[i]-f[0]+a*x+3*b*y)%6 for i,(x,y) in enumerate(G)) for a in range(6) for b in range(2))
assert len({canonical(f) for f in functions})==162
N=[set() for _ in P]
for i,(e,c) in enumerate(P):
 for j in range(i):
  ee,cc=P[j];a=tuple((x-y)%3 for x,y in zip(L(c),L(cc)))
  nz=sum(x!=0 for x in a)
  pred=(nz==4 if e!=ee else nz==1 or (nz==4 and a.count(2)%2==1))
  actual=corrzero(tuple((x-y)%6 for x,y in zip(functions[i],functions[j])))
  assert pred==actual,(i,j)
  if actual:N[i].add(j);N[j].add(i)
assert set(map(len,N))=={32}
counts=[0]*6
def go(path,candidates):
 k=len(path);counts[k]+=1
 if k==5:raise AssertionError('unexpected five-clique')
 for u in sorted(candidates):
  go(path+[u],{v for v in candidates&N[u] if v>u})
go([],set(range(162)))
assert counts[1:]==[162,2592,6264,3888,0],counts
print('vertices, edges, triangles, four-cliques, five-cliques:',counts[1:])
