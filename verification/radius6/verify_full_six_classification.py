#!/usr/bin/env python3
"""Independent combinatorial audit of the complete radius-six Fourier-MUB classification.
Input exact certificates are produced by highdim_quadratic_rank.py, highdim_line_classify.py,
highdim_small_residual.py, and check_small_residuals.py.
Use --full to recompute all rational polynomial ranks and remaining Groebner ideals.
"""
from pathlib import Path
from collections import Counter
from itertools import combinations
import json,sys
import sympy as sp
root=Path(__file__).parent
sys.path.insert(0,str(root))
from cazac_exact import check
from lifting_rank import G

load=lambda name: json.loads((root/name).read_text(encoding='utf8'))
known4={
 (0,4,7,10):(2,4,2,4),
 (1,5,6,11):(4,2,4,2),
 (2,3,5,11):(4,4,2,2),
 (4,8,9,10):(4,2,2,4)
}
known6={tuple(x['support']) for x in load('coset_exact_certificates.json')['cosets']}

def check_reference_candidates():
 for A,v in known4.items():
  delta=[(sp.Rational(-3,2),sp.Rational(1,2) if j==2 else sp.Rational(-1,2)) for j in v]
  assert check(A,delta)==(True,None),(A,delta)
 for A in known6:
  assert check(A,[(sp.Integer(-2),sp.S.Zero)]*6)==(True,None),A


def collect(full=False):
 old=load('exact_lift_k6.json')['individual_records']; assert len(old)==924
 raw={tuple(x['support']):x for x in old};assert len(raw)==924
 rank={};lines={};resids={};entries=[];statuses=Counter();ranks=Counter()
 for d,num in [(1,38),(2,138),(3,176),(4,123),(5,203),(6,112),(7,89),(8,36),(9,8)]:
  chunks=[(0,100),(100,203)] if d==5 else [(0,num)]
  for a,b in chunks:
   for x in load(f'dim5_quadratic_rank_{a}_{b}.json' if d==5 else f'poly_lin_dim{d}_{a}_{b}.json')['records']:
    k=tuple(x['support']);assert k not in rank;rank[k]=x
  if d<=7:
   for x in load(f'dim5_full_exact_classification.json' if d==5 else f'poly_lin_dim{d}_line_classification.json')['records']:
    lines[tuple(x['support'])]=x
  if d in [2,6,7,8,9]:
   for x in load(f'poly_lin_dim{d}_residual_ideals.json')['records']:
    resids[tuple(x['support'])]=x
 exceptional={tuple(x['support']):x for x in load('all_residual_full_checks.json')}
 zero_direct=0;zero_groebner=0; line_count=0;exception_count=0
 for A in combinations(range(12),6):
  d=int(raw[A]['projected_kernel_dim']);
  if d==0:
   status='only_zero'; f=0; method='projection_zero'; candidates=[]
  else:
   row=rank[A];f=int(row['forced_linear']); assert f<=d
   if f==d:
    status='only_zero';method='linear_rank';candidates=[];zero_direct+=1
   elif f==d-1:
    rec=lines[A];assert rec['type'] in ('legal_known','line_circle_legal'),rec
    c=tuple(rec['changed']);status='known';candidates=[c];method='one_dimensional_line';line_count+=1
    assert check(A,[(sp.Rational(u),sp.Rational(v)) for u,v in rec['delta']])==(True,None)
   else:
    rec=resids[A]
    if rec['type']=='zero_only':status='only_zero';method='groebner_zero';candidates=[];zero_groebner+=1
    elif rec['type']=='finite':
     ass=exceptional[A];status='known';method='zero_dimensional_ideal';exception_count+=1
     candidates=[tuple(x['changed']) for x in ass['cases'] if x['changed']]
     assert all(x['legal'] for x in ass['cases'])
    else:raise ValueError((A,rec))
  predicted=sorted([tuple(B) for B in known4 if set(B).issubset(A)]+([tuple(A)] if A in known6 else []))
  assert sorted(candidates)==predicted,(A,d,f,method,candidates,predicted)
  statuses[(method,status)]+=1;ranks[(d,f)]+=1
  entries.append({'support':list(A),'projected_dimension':d,'forced_linear_rank':f,'method':method,
                  'solutions_excluding_identity':[list(x) for x in candidates]})
 assert zero_direct+1==764,(zero_direct,zero_groebner)
 assert line_count==113 and exception_count==3 and zero_groebner==44
 assert statuses[('linear_rank','only_zero')]+1+statuses[('groebner_zero','only_zero')]==808
 assert len(entries)==924
 return entries,statuses,ranks


def verify_full(entries):
 from highdim_quadratic_rank import get_data
 from highdim_small_residual import classify
 for i,rec in enumerate(entries,1):
  d=rec['projected_dimension'];A=rec['support']
  if d==0:continue
  D,V,mon=get_data(A,d);f=D.rank()-D[:,d:].rank()
  assert f==rec['forced_linear_rank'],(A,f,rec)
  if rec['method']=='groebner_zero':
   r=classify(A,d)
   assert r['type']=='zero_only',(A,r)
  if rec['method']=='zero_dimensional_ideal':
   r=classify(A,d)
   assert r['type']=='finite',(A,r)
  if i%200==0:print('FULL verified',i,flush=True)

if __name__=='__main__':
 check_reference_candidates()
 rows,statuses,ranks=collect(full='--full' in sys.argv)
 if '--full' in sys.argv:verify_full(rows)
 result={'input':'fixed Z6 x Z2 Fourier model; input exponents in lifting_rank.E',
         'support_count':924,'phase_functions_with_changes_at_most_6':11,
         'known_four_site_patterns':[list(k) for k in known4],
         'known_six_site_cosets':[list(k) for k in sorted(known6)],
         'classification_counts':{'only_original':808,'additional_legal_solutions_supports':116,
            'linear_zero_including_projection_zero':764,'linear_one_dimensional':113,
            'groebner_zero':44,'small_exceptional_finite':3},
         'details_by_method':{str(k):v for k,v in statuses.items()},
         'projected_dimension_by_forced_linear':{str(k):v for k,v in ranks.items()},
         'all_supports':rows}
 (root/'full_six_classification_924.json').write_text(json.dumps(result,ensure_ascii=False,indent=2),encoding='utf8')
 print('PASS',result['classification_counts'],'total',len(rows),'all_phase_candidates=11')
