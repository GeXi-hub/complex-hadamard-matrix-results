#!/usr/bin/env python3
"""Exact certificates for index-two coset phase switching rigidity in 12D MUB model.
Checks all six supports, using exact integer coefficient matrices of cross-coset
correlation equations; generates full-rank integer minors, nullspace bases, and
checks the two exceptional circle-compatible nontrivial alternatives.
"""
import sys,json
from pathlib import Path
import sympy as sp
sys.path.insert(0, str(Path(__file__).parent))
from lifting_rank import *

cosets={
 'y=0':[j for j,(x,y) in enumerate(G) if y==0],
 'y=1':[j for j,(x,y) in enumerate(G) if y==1],
 'x even':[j for j,(x,y) in enumerate(G) if x%2==0],
 'x odd':[j for j,(x,y) in enumerate(G) if x%2==1],
 'x+y even':[j for j,(x,y) in enumerate(G) if (x+y)%2==0],
 'x+y odd':[j for j,(x,y) in enumerate(G) if (x+y)%2==1],
}
def H_test(name,t):
 if name.startswith('y='):return t[1]==0
 if name.startswith('x+y'):return (t[0]+t[1])%2==0
 return t[0]%2==0

def modcheck(mod):
 for a in E[:3]:
  q=[(E[3][i]+mod.get(i,0)-a[i])%6 for i in range(12)]
  for t in T:
   rr=ii=0
   for j,u in enumerate(G):
    plus=((u[0]+t[0])%6,(u[1]+t[1])%2);k=idx[plus]
    z=(q[k]-q[j])%6
    rr+=R2[z];ii+=I2[z]
   if rr or ii:return False,(a,t,rr,ii)
 return True,None

out={"input_exponent_tables":E,"coordinates":G,"cosets":[]}
for name,A in cosets.items():
 m=build(A)
 rowidx=[i for i in range(m.shape[0]) if not H_test(name, T[(i//2)%11])]
 MM=sp.Matrix(m[rowidx,:12].astype(int))
 rk=int(MM.rank());NS=MM.nullspace()
 assert len(NS)==12-rk
 # exact full-rank certificate via independent row/column indices
 cc=list(MM.rref()[1])
 rr=list(MM.T.rref()[1]); assert len(cc)==len(rr)==rk
 minor=MM.extract(rr,cc)
 det=minor.det(method='domain-ge');assert det!=0
 # across coset flip is an index-two character, so always permissible
 mod={i:3 for i in A};valid,_=modcheck(mod)
 assert valid
 z={"coset":name,"support":A,"cross_shift_rows":len(rowidx),
   "cross_shift_integer_matrix_rank":rk,"minor_row_indices":rr,
   "minor_column_indices":cc,"exact_minor_determinant":str(det),
   "exact_nullspace_basis":[[str(e) for e in v] for v in NS],
   "index_two_character_flip_legal":valid}
 out["cosets"].append(z)
 print(name,"rank",rk,"det",det,"nullvectors",len(NS),flush=True)

# Unit circle on y=0 branch gives 4 possible parameter pairs
# in the basis stored above: (a,b)=(0,0),(-2,0),(-1/2,-1/2),(-3/2,1/2)
y0=cosets['y=0']
A=y0
candidate={
 "identity":{},
 "index_two_char":{i:3 for i in A},
 "exceptional_3_site":{2:1,6:1,10:5},
 "exceptional_6_site":dict(zip(A,(3,4,3,4,3,2))),
}
out["unit_circle_options_y0"]={}
for name,mod in candidate.items():
 valid,witness=modcheck(mod)
 out["unit_circle_options_y0"][name]={"valid":valid,"modified_positions":list(mod),"first_nonzero_correlation":str(witness)}
 print('y0',name,valid,witness)
assert out['unit_circle_options_y0']['exceptional_3_site']['valid'] is False
assert out['unit_circle_options_y0']['exceptional_6_site']['valid'] is False
Path(__file__).with_name('coset_exact_certificates.json').write_text(json.dumps(out,ensure_ascii=False,indent=2),encoding='utf8')
