#!/usr/bin/env python3
"""Support-based real-linear quadratic lift for 12-dimensional MUB Fourier phase completion.
Exact integer coefficients from Z_6 roots of unity. Modular rank is used for screening;
exact rationals recommended for any claimed exhaustive classification.
"""
from itertools import combinations
from collections import Counter,defaultdict
import numpy as np
from math import comb
from pathlib import Path
E = [[0]*12,[0,2,5,2,2,4,5,0,0,0,5,4],[0,5,5,2,4,3,5,0,0,3,1,0],[0,3,5,5,2,3,3,3,2,5,5,3]]
G=[(x,y) for x in range(6) for y in range(2)]
idx={x:i for i,x in enumerate(G)}
T=G[1:]
R2=(2,1,-1,-2,-1,1)
I2=(0,1,1,0,-1,-1)
coefs=[]
for a in E[:3]:
 q=[(u-v)%6 for u,v in zip(E[3],a)]
 for t in T:
  plus=[idx[((u[0]+t[0])%6,(u[1]+t[1])%2)] for u in G]
  minus=[idx[((u[0]-t[0])%6,(u[1]-t[1])%2)] for u in G]
  coefs.append((q,plus,minus))

def build(A):
 A=list(A); k=len(A)
 pairs=list(combinations(A,2))
 pairidx={p:i for i,p in enumerate(pairs)}
 nvar=2*k+2*len(pairs)
 M=np.zeros((len(coefs)*2,nvar), dtype=np.int16)
 for h,(q,plus,minus) in enumerate(coefs):
  R=M[2*h]; I=M[2*h+1]
  for c,u in enumerate(A):
   za=(q[u]-q[minus[u]])%6
   zb=(q[plus[u]]-q[u])%6
   R[2*c]=R2[za]+R2[zb]
   R[2*c+1]=3*(I2[zb]-I2[za])
   I[2*c]=I2[za]+I2[zb]
   I[2*c+1]=R2[za]-R2[zb]
  for j, (u,v) in enumerate(pairs):
   # term from x=u with x+t=v ; delta_v conj(delta_u)
   if plus[u]==v:
    z=(q[v]-q[u])%6
    R[2*k+2*j]+=R2[z]
    R[2*k+2*j+1]-=3*I2[z]
    I[2*k+2*j]+=I2[z]
    I[2*k+2*j+1]+=R2[z]
   # term from x=v with x+t=u ; delta_u conj(delta_v) = conj(delta_v conj(delta_u))
   if plus[v]==u:
    z=(q[u]-q[v])%6
    R[2*k+2*j]+=R2[z]
    R[2*k+2*j+1]+=3*I2[z]
    I[2*k+2*j]+=I2[z]
    I[2*k+2*j+1]-=R2[z]
 return M

def modrank(M, p=1009):
 # integer mod p ranks using vectorized elimination in numpy int64
 A=np.array(M,dtype=np.int64)%p
 nr,nc=A.shape; rank=0
 for c in range(nc):
  nz=np.flatnonzero(A[rank:,c])
  if len(nz)==0:continue
  pivot=rank+int(nz[0])
  A[[pivot,rank]]=A[[rank,pivot]]
  ix=np.flatnonzero(A[rank+1:,c])+rank+1
  if len(ix):
   v=A[ix,c]*(pow(int(A[rank,c]),-1,p))%p
   A[ix,c:]=(A[ix,c:]-v[:,None]*A[rank,c:])%p
  rank+=1
  if rank==min(nr,nc):break
 return rank

if __name__=='__main__':
 import argparse,time,json
 pa=argparse.ArgumentParser();pa.add_argument('--k',type=int,default=5);pa.add_argument('--verbose',action='store_true')
 args=pa.parse_args()
 t0=time.time();cnt=Counter();anom=[];ex=[]
 for i,A in enumerate(combinations(range(12),args.k)):
  M=build(A)
  r=modrank(M)
  q=modrank(M[:,2*args.k:]);d=2*args.k-(r-q)
  cnt[d]+=1
  if d>0:ex.append((A,d,r,q))
  if args.verbose and (i+1)%100==0:print(i+1,round(time.time()-t0,1),dict(cnt),flush=True)
 print('k',args.k,'total',sum(cnt.values()),'rank-screen proj-kernel dimension distribution',dict(sorted(cnt.items())),'elapsed',round(time.time()-t0,2))
 print('first exceptions',ex[:25])
 with open(Path(__file__).with_name(f'lifting_k{args.k}.json'),'w') as f:json.dump({'k':args.k,'modulus':1009,'counts':dict(sorted(cnt.items())),'exceptions':ex},f,indent=2)
