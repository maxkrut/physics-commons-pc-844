# PC-844 · A proposed existence proof for a localized dimer wave

[Maksim Krutikov](https://orcid.org/0009-0004-2011-6630) · Independent researcher · ORCID 0009-0004-2011-6630 · [maxkrut](https://github.com/maxkrut)

A proposed complete answer to [Walter Lehn's question](https://github.com/OpenRSI-Foundation/physics-commons/issues/88). At least one admissible mass ratio is claimed in

$$
 0.34284578114942<\eta<0.34284578115037.
$$

The result needs independent mathematical review. Read [the proof](submission/proof.md) for the reduction, estimates, reconstruction and scope. No claim is made for all ratios in the interval or for the proposed infinite sequence.

## Two ways to review this claim

The [overlap proof](submission/proof.md) gives the narrow mass interval above. A [second proof using moments of the contact force](force-check/proof.md) derives the mass from a continuous full-line profile. It uses a different matrix, with 337 nodes and no parameter for the mass. It gives a wider enclosure on its own. Both arguments use the same polynomial seed and reflection symmetry. See §§6–7 of the second proof for consistency, double-exponential tail bounds, momentum and energy.

Run the additional check from this directory with **python -I -B force-check/verify_force.py**. See [reconstruction steps](force-check/README.md), [results](force-check/check_output.txt) and [selected events](force-check/events.jsonl). All three programs verify finite estimates. The analytic arguments still require independent review.

## How to verify the overlap proof

Run from the root of this folder. The certificate check uses the Python standard library only. The optional second check uses Node.js BigInt. The checks were tested with Python 3.15 and Node.js 24.13.1.

~~~sh
python -I -B verify.py
node audit.mjs
~~~

Compare [Python output](check_output.txt) and [JavaScript output](audit_output.txt). Each program verifies the finite inequalities using integers or fractions and displays rounded diagnostics. The second uses power-basis polynomials and direct hinge sums, unlike the Bernstein antiderivatives and cumulative sums in the first. Both rely on the same analytic argument. Neither requires solving the large nonlinear system again.

| Quantity | Certified test |
|---|---:|
| Weighted residual at the center | $<2.5\times10^{-14}$ |
| Weighted defect of the approximate inverse | $<10^{-8}$ |
| Bound on the transformed forcing | $<18$ |
| Full linear inverse norm | $<24$ |
| Radius in the product norm | $10^{-12}$ |
| Contraction factor | $<0.003$ |
| Fraction of radius required by the image | $<0.61$ |

The shrinking ball is in a space of signed functions on two entire half-lines and a mass parameter. The trial profile has compact support. The contracted solution has unrestricted tails controlled by the weighted norm. The proof reconstructs the bead displacements, their boundary behavior and the energy from this solution.

## Recreating the inputs

The inputs are [profile.json](profile.json) and [inverse.json](inverse.json). Read integer literals exactly. In particular the numerator of the reciprocal mass exceeds the JavaScript safe integer range. The supplied auditor parses it without passing through a floating-point number.

For an optional search rerun use a separate copy of the folder with Python and NumPy. The generators overwrite the JSON inputs in their current script directory. The supplied files were produced with NumPy 2.3.5 and single-threaded linear algebra. Other numerical libraries can yield different candidates. Any new candidate must pass the exact checks afresh.

~~~sh
python construct.py
python inverse.py
python -I -B verify.py
node audit.mjs
~~~

[Search and verification log](log.md) · [Selected redacted events](trace/events.jsonl). OpenAI Codex (GPT-6) assisted in derivation, writing and computation. Sources are given in the proof and log.
