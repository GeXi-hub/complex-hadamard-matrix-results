#!/usr/bin/env python3
from pathlib import Path
import sys,json,time,collections
import sympy as sp
from sympy.polys.domains import ZZ,QQ
from sympy.polys.matrices import DomainMatrix
from itertools import combinations_with_replacement,combinations
root=Path(__file__).parent;sys.path.insert(0,str(root))
from lifting_rank import build
Rec=json.loads((root/'exact_lift_k6.json').read_text())['individual_records']
Rows=[x for x in Rec if x['projected_kernel_dim']==5]
start_idx=int(sys.argv[1]) if len(sys.argv)>1 else 0
end_idx=int(sys.argv[2]) if len(sys.argv)>2 else len(Rows)
P=list(combinations_with_replacement(range(5),2))
Pairs=list(combinations(range(6),2))

def coeffs(A):
 M=build(A)
 dm=DomainMatrix([[int(v) for v in row] for row in M],M.shape,ZZ).convert_to(QQ)
 K=dm.nullspace()[:,:12];R,piv=K.rref();b=R.to_Matrix()
 assert len(piv)==5
 V=[[sp.Rational(b[j,i]) for j in range(5)] for i in range(12)]
 out=[]
 for row in M:
  entry=[sum(int(row[i])*V[i][p] for i in range(12)) for p in range(5)]
  for p,q in P:
   v=sp.S.Zero
   for pair,(i,j) in enumerate(Pairs):
    ai,bi,aj,bj=V[2*i],V[2*i+1],V[2*j],V[2*j+1]
    zre=ai[p]*aj[q]+3*bi[p]*bj[q] if p==q else ai[p]*aj[q]+ai[q]*aj[p]+3*(bi[p]*bj[q]+bi[q]*bj[p])
    zim=ai[p]*bj[q]-bi[p]*aj[q] if p==q else ai[p]*bj[q]+ai[q]*bj[p]-bi[p]*aj[q]-bi[q]*aj[p]
    v+=int(row[12+pair*2])*zre+int(row[13+pair*2])*zim
   entry.append(v)
  out.append(entry)
 for i in range(6):
  a,b=V[2*i],V[2*i+1]
  entry=[2*a[p] for p in range(5)]
  for p,q in P:
   entry.append(a[p]*a[q]+3*b[p]*b[q] if p==q else 2*(a[p]*a[q]+3*b[p]*b[q]))
  out.append(entry)
 return out

if __name__=="__main__":
    t0=time.time();ctr=collections.Counter();out=[]
    for index,ob in enumerate(Rows[start_idx:end_idx],start_idx+1):
     c=coeffs(ob['support'])
     D=DomainMatrix.from_Matrix(sp.Matrix(c)).convert_to(QQ)
     r=D.rank(); rq=D[:,5:].rank(); lin=r-rq
     ctr[lin]+=1;out.append({'support':ob['support'],'poly_rank':r,'quad_rank':rq,'forced_linear':lin})
     if index%50==0:print(index,dict(ctr),round(time.time()-t0,1),flush=True)
    print('FINAL',dict(ctr),'elapsed',round(time.time()-t0,1),flush=True)
    (root/f'dim5_quadratic_rank_{start_idx}_{end_idx}.json').write_text(json.dumps({'count':dict(ctr),'records':out},indent=2))
