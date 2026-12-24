# Complex Hadamard Matrix Results

[![DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.25599387.svg)](https://doi.org/10.5281/zenodo.25599387)

**Permanent archive:** [V0.1.3](https://doi.org/10.5281/zenodo.25599387) · [All versions](https://doi.org/10.5281/zenodo.25599386) · [Archived GitHub snapshot](https://github.com/GeXi-hub/complex-hadamard-matrix-results/tree/13a5cc6063575e54d78f9f7e7256c352083b9711) · [ORCID](https://orcid.org/0009-0009-3316-5622)

**v0.1.3 | Reviewed research archive**

This repository catalogs research results on complex Hadamard matrices, with an emphasis on phase completion, MUBs and exact rigidity/classification. Prime-phase existence results belong in the companion [butson-hadamard-existence-survey](https://github.com/GeXi-hub/butson-hadamard-existence-survey) repository.

A complex Hadamard matrix $H$ of order $d$ has unimodular entries and $HH^*=dI_d$. The normalized matrices $H/\sqrt d$ are unitary. Two unitary bases $U,V$ are mutually unbiased precisely when $\sqrt d U^*V$ is complex Hadamard.

## Main results

| ID | Result | Scope |
|---|---|---|
| CHM-001 | Exactly 36 common unbiased rays; exactly 3 fifth bases | Specified dimension-12 reference bases; all complex phases |
| CHM-002 | Four reference quartets: 36 rays each; 3, 7, 7, 3 completions | Fixed coordinate basis and three Fourier-phase bases |
| CHM-003 | All resulting five-base configurations strongly unextendible | No additional *ray* unbiased to those five bases |
| CHM-004 | Radius-six phase classification: 11 phases, 3 bases | 1 original, 4 four-coordinate changes, 6 coset sign changes |
| CHM-005 | Quantitative phase rigidity by Jacobian spectrum | General fixed Fourier phase model |
| CHM-006 | Dimension-12 isolation radius $1/(6\sqrt3)$ | Three specified completion representatives |
| CHM-007 | Hamming separation and equality via Hadamard difference sets | Fourier phase model; known background relation |
| CHM-008 | Finite library of 162 phase bases, 3888 four-cliques, clique number 4 | No claim about global unitary classification |
| CHM-009 | Dimension-81 two-stage Fourier completion criterion | Exact equivalence, not an existence solution |
| CHM-010 | Local nine-point CAZAC: 16524 sixth-root and 486 third-root functions | Local slice counts, not 81-dimensional completion |
| CHM-011–013 | Row switching, projection Gram and paired-block rank criteria | Conditional methods, priority not asserted |

[Full indexed statements](research/results.md) · [CSV](research/results.csv) · [Proof notes](proofs/README.md) · [Verification](verification/README.md) · [Literature](literature/README.md) · [Scope and priority](audit/coverage.md).

These are results for specified phase models, not a classification of all complex Hadamard matrices of order 12 or 81; no claim $N(12)=5$ is made. The original five-MUB input is attributed to its literature source. No final claim of historical first discovery is made.

## Reproduce
```bash
python verification/12d-global/verify_candidates.py
python verification/12d-global/verify_all_deletions.py
python verification/phase-rigidity/verify_exact.py
python verification/finite-library/verify_graph.py
python verification/radius6/verify_full_six_classification.py
```
Heavy exact rank runs and radius-six rational elimination instructions are in [verification/README.md](verification/README.md).

## Release status
This is a curated candidate from the research materials, not a complete submission manuscript. See [publication checklist](RELEASE_CHECKLIST.md), [citation](CITATION.cff) and [license policy](LICENSE_POLICY.md).

## Recovered historical results in v0.1.1
Ten additional indexed records CHM-014–023 recover omitted results, including the sparse global bound, Pappus distance graph, joint Jacobian, cyclic locking, six-pair families, support and probability tools, extension equations and conditional 81D restrictions. See [indexed statements](research/results.md), [proofs](proofs/README.md), [dated coverage review](audit/coverage-2026-12-24.md) and [per-ID status](audit/coverage-register.csv). The [pending inventory](research/pending-inventory.md) explicitly records earlier claims still needing full certificates. [Exact new rerun log](audit/recovered-verification.log).

## v0.1.2 second audit
[Audit and coverage](audit/coverage-round2-2026-12-24.md) confirms the older 476-support result is subsumed by the already included 924-support proof. [Finite certificate index](research/certificate-index.md) and [general sparse rank criterion](proofs/sparse-rank-index.md) make previously implicit method/subcase entries discoverable. No new independent existence/classification result was added; the 23 main records remain.

## v0.1.3 review
- [Final review](audit/final-audit-2026-12-24.md): fresh full Laurent ranks (48 blocks) and all 924 rational/Groebner six-support classifications pass, in addition to routine verifiers. The proof and source scope of all 23 records has been checked; no new parameter is asserted.
- Incomplete historical model/symmetry/exhaustiveness work stays in the pending inventory. No global dimension-12 or 81 existence/absence claim is promoted; known background is credited. Public author attribution and licensing are recorded in CITATION.cff and LICENSE_POLICY.md.

## Citation and licensing

Author attribution: **gexi**. Cite the exact version and result ID using [CITATION.cff](CITATION.cff). Original code: [MIT](LICENSE-CODE); original proofs and data: [CC BY 4.0](LICENSE-RESULTS.md). Third-party rights retained. [ChatGPT assistance](AI_ASSISTANCE.md) is disclosed separately.
