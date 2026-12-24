# Current packaging verification (2026-12-24)

Passed: exact 36 candidate rays, all four 3/7/7/3 clique counts and strong-unextendibility checks conditional on completeness; rational LDL certificate for three representatives; independent exact 162-vertex graph and 3888 four-cliques; stored 924-support radius-six classification certificate audit; independent C++ full enumeration of all 6^8 normalized nine-point sixth-root functions.

The heavyweight full Laurent-rank recalculation and the full rational rank/Groebner regeneration for the radius-six proof were not rerun during this packaging turn. Their source-era verification logs, code and data are preserved. Thus the current candidate checks must not replace the source completeness certificates. The current run output is in current-verification.log.

The two auxiliary generator output paths were made relative to the scripts. No full-scale bibliographic review was undertaken this turn.

## v0.1.1 follow-up
Exact checks passed for 298 PSD matrices, joint Jacobian rank 33, Pappus graph components, both six-pair cores and the cyclic locking polynomial gcd. The old large Laurent/Groebner certificates are still retained with source-era logs; not all heavy regenerations were repeated. See recovered-verification.log and coverage-2026-12-24.md.

## v0.1.3 fresh pre-release reruns
The earlier heavyweight rerun limitation above is resolved: check_global_mub.py recomputed all four reference quartets and 48 rank blocks; verify_full_six_classification.py --full recomputed all 924 rational/Groebner classifications. All passed. See final-run/ and the final audit.
