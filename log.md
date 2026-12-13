# PC-844 · 13 December 2026

- Read [the proposed problem](https://github.com/OpenRSI-Foundation/physics-commons/issues/88) and [the numerical follow-up](https://github.com/OpenRSI-Foundation/physics-commons/issues/88#issuecomment-7387094217). The latter supplied an initial trial mass. Earlier finite-chain tests of force centroids motivated the alignment used for the seed. The proof is independent of those observations.
- Background sources include [the original dimer study](https://doi.org/10.1103/PhysRevE.83.036606), [work on diatomic waves](https://arxiv.org/abs/2102.07322) and [generalized Hertzian chains](https://arxiv.org/abs/1105.3364).
- Reduced the equations in a reflection-symmetric class to one signed contact field with a jump matching condition and a free reciprocal mass. An initial Gaussian Newton seed led toward the trivial branch and a singular system. Switched to the pulse from a free finite chain in construct.py. The new seed converged to a nonzero branch, with a preliminary 32-subinterval-per-unit estimate of 0.34284578114998293.
- On the final search grids with 12, 24 and 96 subintervals per unit, fitted a nonnegative degree-eight Bernstein approximation of the square root of the overlap using subdivision. The center is the square of this fit. Generated a rational inverse candidate from the 387-dimensional collocation matrix. Each floating-point step is a heuristic only.
- Verified the weighted residual, the defect of the proposed inverse and the transformed forcing by rational arithmetic. The first proof used a ball of radius 1e-11. The same center passed the stricter test at 1e-12.
- Implemented a second audit in JavaScript. An extra factor 256 in the first version's residual denominator made its residual too small. Corrected the normalization and reran the audit. The two programs now give the same displayed estimates to rounding accuracy. The audit error did not affect the Python calculations.
- Regenerated both data files from the search scripts in a fresh temporary directory. Both SHA-256 values matched the original files byte-for-byte.

| File | SHA-256 |
|---|---|
| profile.json | ee9d8f31cf7e3c61c1b77e1d9838ff39a9db9a02943d44f0d43e9079300cc529 |
| inverse.json | 428db6ea51fa492b5283575ec61cd521a380444898fae15699320274166506a7 |

[Selected computation events](trace/events.jsonl) cover the numerical work and a correction. No full exported agent trajectory is included. This is a candidate proof for expert review.
