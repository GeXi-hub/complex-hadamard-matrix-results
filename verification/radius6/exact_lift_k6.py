#!/usr/bin/env python3
"""Exact rational quadratic-lift ranks and projection dimensions for all 6-subsets.
No finite-field rank shortcuts: SymPy DomainMatrix over QQ.
"""
from sympy.polys.matrices import DomainMatrix
from sympy.polys.domains import QQ, ZZ
from itertools import combinations
from collections import Counter
from pathlib import Path
import sys, json, time, collections
sys.path.insert(0,str(Path(__file__).parent))
from lifting_rank import build

def exact_ranks(M):
    m,n=M.shape
    d=DomainMatrix([[int(t) for t in row] for row in M],(m,n),ZZ)
    return d.rank(), d[:,12:].rank()

t0=time.time(); counts=Counter();examples=collections.defaultdict(list);rows=[]
for i,A in enumerate(combinations(range(12),6),1):
    R=build(A)
    rank, qrank=exact_ranks(R)
    vdim=12-rank+qrank
    counts[vdim]+=1
    if len(examples[vdim])<10:examples[vdim].append(list(A))
    rows.append({'support':list(A),'full_rank':rank,'auxiliary_rank':qrank,'projected_kernel_dim':vdim})
    if i%150==0:print(i,'sec',round(time.time()-t0,1),'counts',dict(counts),flush=True)
print('FINAL counts:',dict(sorted(counts.items())),'seconds',time.time()-t0,flush=True)
path=Path(__file__).parent/'exact_lift_k6.json'
path.write_text(json.dumps({'count':len(rows),'counts':dict(sorted(counts.items())),'examples':dict(examples),'individual_records':rows},indent=2),encoding='utf-8')
