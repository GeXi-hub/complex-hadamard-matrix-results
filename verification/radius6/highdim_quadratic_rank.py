#!/usr/bin/env python3
"""Exact second-order monomial elimination for all six-coordinate supports.
Genuine projected-lift directions are substituted into original autocorrelation
(and unit-circle) equations. Rational row ranks classify linear constraints.
"""
import sys,json,time,collections
from itertools import combinations,combinations_with_replacement
from pathlib import Path
import sympy as sp
from sympy.polys.domains import ZZ,QQ
from sympy.polys.matrices import DomainMatrix
root=Path(__file__).parent;sys.path.insert(0,str(root))
from lifting_rank import build
Rec=json.loads((root/'exact_lift_k6.json').read_text())['individual_records']

def get_data(A,d):
 M=build(A)
 dm=DomainMatrix([[int(v) for v in row] for row in M],M.shape,ZZ).convert_to(QQ)
 K=dm.nullspace()[:,:12];R,piv=K.rref();bs=R.to_Matrix()
 assert len(piv)==d,(A,len(piv),d)
 V=[[sp.Rational(bs[j,i]) for j in range(d)] for i in range(12)]
 mon=list(combinations_with_replacement(range(d),2));nm=d+len(mon)
 conv=[]
 for c in range(12):conv.append(V[c]+[sp.S.Zero]*len(mon))
 for i,j in combinations(range(6),2):
  ai,bi=V[2*i],V[2*i+1];aj,bj=V[2*j],V[2*j+1]
  vre=[];vim=[]
  for p,q in mon:
   if p==q:
    vre.append(ai[p]*aj[p]+3*bi[p]*bj[p]);vim.append(ai[p]*bj[p]-bi[p]*aj[p])
   else:
    vre.append(ai[p]*aj[q]+ai[q]*aj[p]+3*(bi[p]*bj[q]+bi[q]*bj[p]))
    vim.append(ai[p]*bj[q]+ai[q]*bj[p]-bi[p]*aj[q]-bi[q]*aj[p])
  conv+=[[sp.S.Zero]*d+vre,[sp.S.Zero]*d+vim]
 assert len(conv)==42
 Dconv=DomainMatrix.from_Matrix(sp.Matrix(conv)).convert_to(QQ).to_dense()
 D=M if isinstance(M,DomainMatrix) else dm
 out=dm.matmul(Dconv)
 circle=[]
 for i in range(6):
  a,b=V[2*i],V[2*i+1]
  circle.append([2*u for u in a]+[a[p]*a[q]+3*b[p]*b[q] if p==q else 2*(a[p]*a[q]+3*b[p]*b[q]) for p,q in mon])
 Dc=DomainMatrix.from_Matrix(sp.Matrix(circle)).convert_to(QQ).to_dense()
 out=DomainMatrix.vstack(out,Dc)
 return out,V,mon

if __name__=='__main__':
 d=int(sys.argv[1]); start=int(sys.argv[2]); end=int(sys.argv[3]); rows=[x for x in Rec if x['projected_kernel_dim']==d]; t0=time.time(); ctr=collections.Counter();out=[]
 for ind,ob in enumerate(rows[start:end],start+1):
  D,V,mon=get_data(ob['support'],d)
  q=D[:,d:];r=D.rank();rq=q.rank();forced=r-rq
  out.append({'support':ob['support'],'poly_rank':r,'quad_rank':rq,'forced_linear':forced})
  ctr[forced]+=1
  if (ind-start)%10==0:print(ind,'/'.join(map(str,[start,end])),dict(ctr),round(time.time()-t0,1),flush=True)
 print('FINAL',d,start,end,dict(ctr),'elapsed',round(time.time()-t0,1),flush=True)
 (root/f'poly_lin_dim{d}_{start}_{end}.json').write_text(json.dumps({'counts':dict(ctr),'records':out},indent=2))
