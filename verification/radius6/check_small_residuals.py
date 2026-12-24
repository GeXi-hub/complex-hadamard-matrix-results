from pathlib import Path
import json,sys
import sympy as sp
root=Path(__file__).parent;sys.path.insert(0,str(root))
from highdim_quadratic_rank import get_data
from cazac_exact import check
out=[]
for d in (2,6,7):
 r=json.load(open(root/f'poly_lin_dim{d}_residual_ideals.json'))['records'][0]
 A=r['support'];vars=sp.symbols('z:'+str(r['remaining']))
 poly=[sp.sympify(x,locals={str(s):s for s in vars}) for x in r['groebner']]
 sol=sp.solve_poly_system(poly,*vars)
 D,V,_=get_data(A,d)
 basis=[list(map(sp.Rational,v)) for v in r['basis']]
 cases=[]
 print('d',d,'A',A,'solutions',sol)
 for t in sol:
  Vx=[sp.factor(sum(basis[i][j]*t[i] for i in range(len(t)))) for j in range(d)]
  delta=[(sp.factor(sum(V[2*i][j]*Vx[j] for j in range(d))),sp.factor(sum(V[2*i+1][j]*Vx[j] for j in range(d)))) for i in range(6)]
  legal,witness=check(A,delta)
  change=[A[i] for i,(a,b) in enumerate(delta) if a!=0 or b!=0]
  cases.append({'params':[str(x) for x in t],'changed':change,'delta':[[str(a),str(b)] for a,b in delta], 'legal':legal,'witness':witness})
  print('  ',t,change,legal,witness)
 out.append({'support':A,'d':d,'cases':cases})
(root/'all_residual_full_checks.json').write_text(json.dumps(out,indent=2))
