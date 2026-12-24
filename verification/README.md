# Reproducibility

Use Python 3.10+ and requirements.txt, with assertions enabled (no -O).

| Directory | Tests |
|---|---|
| 12d-global | Exact candidate validation / clique enumeration and full Laurent rank. |
| phase-rigidity | Integer Gram matrix and rational LDL proof. |
| radius6 | Exact stored 924-support audit; --full recomputes rational ranks and residual ideals. |
| finite-library | Independent exact finite phase graph enumeration. |
| 81d-local | Exact cyclotomic integer enumeration of 6^8 cases. |

Run the lightweight scripts in the root README. The original full rank calculation is costly:
```bash
OPENBLAS_NUM_THREADS=1 python verification/12d-global/check_global_mub.py --all-quartets --primes 13
OPENBLAS_NUM_THREADS=1 python verification/12d-global/check_global_mub.py --primes 19
python verification/radius6/verify_full_six_classification.py --full
g++ -O3 -std=c++17 verification/81d-local/count_cazac.cpp -o /tmp/count_cazac
/tmp/count_cazac
```

Earlier source logs (November 2026) document full rank reruns. A separate concordance shows the rank proof uses reduction modulo a prime only for a lower bound on characteristic-zero relation rank, not a direct identification of finite-field and complex solution sets. The candidate check is not sufficient alone.

The two older radius-six auxiliary generators were made portable by replacing fixed output directories with paths relative to their own scripts; mathematical logic is unchanged.

## Recovered exact certificates (v0.1.1)
Run `python verification/additional/check_recovered.py` with assertions enabled. Exact rational/integer verification of 298 sparse-support PSD matrices, joint Jacobian rank 33, the Pappus graph isomorphisms and both six-parameter families' ER inputs. See audit/recovered-verification.log.
