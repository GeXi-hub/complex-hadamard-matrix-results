#!/usr/bin/env python3
"""Exact 5-dimensional projected-lift classification using full autocorrelation quadratics.
Every rank-5 linear elimination forces δ=0. At rank=4 all real solutions lie on
one rational line; solve six unit-circle equations and independently check original CAZAC.
"""
from pathlib import Path
import sys,json,time,collections
import sympy as sp
from sympy.polys.matrices import DomainMatrix
from sympy.polys.domains import QQ
root=Path(__file__).parent;sys.path.insert(0,str(root))
from cazac_exact import check
from dim5_quadratic_rank import coeffs,Rows
from dim5_full_ideal import basis_for
from lifting_rank import E
K=[];t0=time.time();Ctr=collections.Counter()
parts=[root/'dim5_quadratic_rank_0_100.json',root/'dim5_quadratic_rank_100_203.json']
rr={tuple(x['support']):x for path in parts for x in json.load(open(path))['records']}
known4={tuple(x) for x in [(0,4,7,10),(1,5,6,11),(2,3,5,11),(4,8,9,10)]}
known6={tuple(x['support']) for x in json.load(open(root/'coset_exact_certificates.json'))['cosets']}
for index,ob in enumerate(Rows,1):
 A=ob['support'];a=rr[tuple(A)]
 if a['forced_linear']==5:
  Ctr['direct_zero']+=1;K.append({'support':A,'type':'direct_zero','forced_linear':5});continue
 assert a['forced_linear']==4
 D=DomainMatrix.from_Matrix(sp.Matrix(coeffs(A))).convert_to(QQ)
 # Set quadratic monomials first, five linear variables second.
 Q=D[:,5:];L=D[:,:5];DQ=DomainMatrix.hstack(Q,L)
 rrref,piv=DQ.rref();R=rrref.to_Matrix();rank=DQ.rank();rq=Q.rank()
 assert rank-rq==4
 lin=R[rq:rank,15:20]
 assert lin.rank()==4 and R[rq:rank,0:15]==sp.zeros(4,15), (A,rq,rank,str(R[rq:rank,0:15]))
 v=lin.nullspace()[0]
 # scale generator to the first nonzero component = 1
 v=[sp.cancel(t/v[next(i for i,x in enumerate(v) if x)]) for t in v]
 M,basis=basis_for(A)
 delta0=[(sp.factor(sum(basis[j][2*i]*v[j] for j in range(5))),sp.factor(sum(basis[j][2*i+1]*v[j] for j in range(5)))) for i in range(6)]
 roots=[]; tposs=[]; impossible=False
 for alpha,beta in delta0:
  if alpha==0 and beta==0:continue
  d=alpha*alpha+3*beta*beta
  if alpha==0:impossible=True;break
  tposs.append(sp.factor(-2*alpha/d))
 if impossible or len(set(tposs))!=1:
  Ctr['line_circle_zero']+=1; rec={'support':A,'type':'line_circle_zero','forced_linear':4,'direction':[str(x) for x in v],'tposs':[str(x) for x in tposs]}
 else:
  t=tposs[0]
  assert t!=0
  delta=[(sp.factor(t*alpha),sp.factor(t*beta)) for alpha,beta in delta0]
  valid,wit=check(A,delta)
  changed=tuple(A[i] for i,(a,b) in enumerate(delta) if a!=0 or b!=0)
  Ctr['line_circle_legal' if valid else 'line_circle_rejected']+=1
  rec={'support':A,'type':'line_circle_legal' if valid else 'line_circle_rejected','forced_linear':4,'direction':[str(x) for x in v], 'root':str(t),'changed':list(changed),'delta':[[str(u),str(w)] for u,w in delta],'witness':wit}
  if valid and changed not in known4 | known6:
   print('*** UNEXPECTED NEW LEGAL',A,changed,flush=True)
 K.append(rec)
 if index%40==0:print(index,dict(Ctr),round(time.time()-t0,1),flush=True)
print('FINAL',dict(Ctr),'time',round(time.time()-t0,1),flush=True)
(root/'dim5_full_exact_classification.json').write_text(json.dumps({'counts':dict(Ctr),'records':K},indent=2,ensure_ascii=False))
