from pathlib import Path
import json,sys,time,signal,collections
import sympy as sp
from sympy.polys.matrices import DomainMatrix
from sympy.polys.domains import ZZ,QQ
from itertools import combinations
root=Path(__file__).parent;sys.path.insert(0,str(root))
from lifting_rank import build
X=sp.symbols('a b c d e')

def basis_for(A):
 M=build(A)
 dm=DomainMatrix([[int(v) for v in row] for row in M],M.shape,ZZ).convert_to(QQ)
 K=dm.nullspace()[:,:12];R,piv=K.rref();b=R.to_Matrix()
 assert len(piv)==5
 vec=[[sp.Rational(b[j,i]) for i in range(12)] for j in range(5)]
 return M,vec

def equations(A,M,vec):
 D=[(sum(vec[j][2*i]*X[j] for j in range(5)),sum(vec[j][2*i+1]*X[j] for j in range(5))) for i in range(6)]
 vals=[y for (a,b) in D for y in (a,b)]
 for i,j in combinations(range(6),2):
  a,b=D[i];c,d=D[j]
  vals += [a*c+3*b*d,a*d-b*c]
 E=[sum(int(M[row,col])*vals[col] for col in range(len(vals))) for row in range(M.shape[0])]
 E += [2*a+a*a+3*b*b for a,b in D]
 E=list({sp.expand(e) for e in E if e!=0})
 return E,D

if __name__=='__main__':
 records=json.loads((root/'dim5_gb_screen.json').read_text())['records']; t0=time.time()
 selected=[]
 for typ in ['positive_dimensional','finite_candidates','zero_only']:
  selected += [r for r in records if r['type']==typ][:3]
 for rec in selected:
  A=rec['support'];print('A',A,'type',rec['type'],flush=True)
  st=time.time();M,v=basis_for(A);E,D=equations(A,M,v)
  print('made',len(E),'time',round(time.time()-st,1),flush=True)
  gb=sp.groebner(E,*X,order='grevlex')
  print('GROEBNER',round(time.time()-st,1),'GB',len(gb.polys),'zero?',set(p.as_expr() for p in gb.polys)==set(X),'finite',gb.is_zero_dimensional,'some',str(gb.polys[:5])[:250],flush=True)
 print('elapsed',round(time.time()-t0,1))
