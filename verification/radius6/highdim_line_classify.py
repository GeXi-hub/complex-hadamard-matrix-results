#!/usr/bin/env python3
"""Classify rank-d-1 second-order linearized polynomial supports exactly."""
from pathlib import Path
import json,sys,time,collections
import sympy as sp
from sympy.polys.domains import QQ
from sympy.polys.matrices import DomainMatrix
root=Path(__file__).parent;sys.path.insert(0,str(root))
from highdim_quadratic_rank import get_data,Rec
from cazac_exact import check
known4={tuple(x) for x in [(0,4,7,10),(1,5,6,11),(2,3,5,11),(4,8,9,10)]}
known6={tuple(x['support']) for x in json.load(open(root/'coset_exact_certificates.json'))['cosets']}


def classify(A,d,forced):
 D,V,mon=get_data(A,d);nn=d+len(mon)
 Dq=DomainMatrix.hstack(D[:,d:],D[:,:d]); R,piv=Dq.rref();rank=Dq.rank();rq=D[:,d:].rank()
 assert rank-rq==forced and rank==len(piv)
 linear=R.to_Matrix()[rq:rank,len(mon):]
 assert linear.shape==(forced,d) and linear.rank()==forced
 null=linear.nullspace(); assert len(null)==1
 vec=null[0];nxt=next(i for i,t in enumerate(vec) if t!=0);vec=[sp.cancel(v/vec[nxt]) for v in vec]
 delta0=[(sp.factor(sum(V[2*i][j]*vec[j] for j in range(d))),sp.factor(sum(V[2*i+1][j]*vec[j] for j in range(d)))) for i in range(6)]
 tposs=[];imposs=False
 for alpha,beta in delta0:
  if alpha==beta==0:continue
  if alpha==0:imposs=True;break
  tposs.append(sp.cancel(-2*alpha/(alpha**2+3*beta**2)))
 if imposs or len(set(tposs))!=1:
  return {'support':A,'d':d,'type':'unit_circle_only_zero','forced':forced,'v':[str(x) for x in vec],'tposs':[str(x) for x in tposs]}
 t=tposs[0];delta=[(sp.factor(t*a),sp.factor(t*b)) for a,b in delta0]
 valid,wit=check(A,delta);ch=tuple(A[i] for i,(a,b) in enumerate(delta) if a!=0 or b!=0)
 if valid and ch not in known4|known6:print('*** NEW LEGAL',A,ch,flush=True)
 return {'support':A,'d':d,'type':'legal_known' if valid and ch in known4|known6 else 'rejected' if not valid else 'legal_new',
         'forced':forced,'v':[str(x) for x in vec],'t':str(t),'changed':list(ch), 'delta':[[str(a),str(b)] for a,b in delta], 'witness':wit}
if __name__=='__main__':
 d=int(sys.argv[1]);num=int(sys.argv[2]);r=json.load(open(root/f'poly_lin_dim{d}_0_{num}.json'))['records']
 rows=[x for x in r if x['forced_linear']==d-1];t0=time.time();counts=collections.Counter();out=[]
 for x in rows:
  y=classify(x['support'],d,d-1);counts[y['type']]+=1;out.append(y)
 print('DIM',d,'COUNTS',dict(counts),'secs',round(time.time()-t0,1),'changed',[x.get('changed') for x in out if x['type']=='legal_known'],flush=True)
 (root/f'poly_lin_dim{d}_line_classification.json').write_text(json.dumps({'counts':dict(counts),'records':out},indent=2))
