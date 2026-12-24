#!/usr/bin/env python3
"""Exact small residual ideal after all forced linear equations are eliminated."""
import json,sys,time,collections
from pathlib import Path
from itertools import combinations_with_replacement
import sympy as sp
from sympy.polys.domains import QQ
from sympy.polys.matrices import DomainMatrix
root=Path(__file__).parent;sys.path.insert(0,str(root))
from highdim_quadratic_rank import get_data,Rec
from cazac_exact import check


def classify(A,d):
 D,V,oldmon=get_data(A,d)
 Dq=DomainMatrix.hstack(D[:,d:],D[:,:d])
 R,piv=Dq.rref();rank=Dq.rank();rq=D[:,d:].rank();linear=R.to_Matrix()[rq:rank,len(oldmon):]
 K=linear.nullspace();rem=len(K)
 L=sp.Matrix.hstack(*K)
 if rem>7:return {'support':A,'remaining':rem,'type':'too_many'}
 if rem==0:return {'support':A,'remaining':0,'type':'zero_only'}
 newmon=list(combinations_with_replacement(range(rem),2));
 cv=[]
 for i in range(d):cv.append([L[i,j] for j in range(rem)]+[sp.S.Zero]*len(newmon))
 for i,j in oldmon:
  row=[sp.S.Zero]*rem
  for a,b in newmon:
   row.append(L[i,a]*L[j,b] if a==b else L[i,a]*L[j,b]+L[i,b]*L[j,a])
  cv.append(row)
 T=DomainMatrix.from_Matrix(sp.Matrix(cv)).convert_to(QQ).to_dense()
 E=D.matmul(T)
 Erref,Epiv=E.rref();reduced=Erref.to_Matrix()[:len(Epiv),:]
 vars=sp.symbols('z:'+str(rem));expr=[]
 for i in range(reduced.rows):
  q=sum(reduced[i,j]*vars[j] for j in range(rem))
  q+=sum(reduced[i,rem+jj]*vars[a]*vars[b] for jj,(a,b) in enumerate(newmon))
  expr.append(q)
 gb=sp.groebner(expr,*vars,order='grevlex')
 polys=[p.as_expr() for p in gb.polys]
 typ='zero_only' if set(polys)==set(vars) else ('finite' if gb.is_zero_dimensional else 'positive_dimensional')
 return {'support':A,'remaining':rem,'type':typ,'basis':[[str(v) for v in L.col(j)] for j in range(rem)],'groebner':[str(p) for p in polys]}

if __name__=='__main__':
 d=int(sys.argv[1]);num=int(sys.argv[2]);r=json.load(open(root/f'poly_lin_dim{d}_0_{num}.json'))['records']
 rows=[x for x in r if d-x['forced_linear']>1];t0=time.time();cnt=collections.Counter();out=[]
 for x in rows:
  y=classify(x['support'],d);cnt[y['type']]+=1;out.append(y)
  print('A',x['support'],'remaining',y['remaining'],'type',y['type'],'secs',round(time.time()-t0,1),flush=True)
 print('DIM',d,'COUNTS',dict(cnt),'secs',round(time.time()-t0,1),flush=True)
 (root/f'poly_lin_dim{d}_residual_ideals.json').write_text(json.dumps({'counts':dict(cnt),'records':out},indent=2))
