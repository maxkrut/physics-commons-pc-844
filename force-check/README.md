# PC-844 · Verification using the contact force

[Maksim Krutikov](https://orcid.org/0009-0004-2011-6630) · Independent researcher · ORCID 0009-0004-2011-6630 · [maxkrut](https://github.com/maxkrut)

[Argument and finite checks](proof.md) · [Expected output](check_output.txt) · [Problem](https://github.com/OpenRSI-Foundation/physics-commons/issues/88)

Run from this directory with standard Python 3. No third-party module, network, mass input or file from the first calculation is needed.

~~~sh
python -I -B verify_force.py
~~~

The three files needed are [verify_force.py](verify_force.py), [shape.json](shape.json) and [force-inverse.json](force-inverse.json). All comparisons in the verifier use exact arithmetic. The printed decimal diagnostics are rounded. The program checks finite inequalities in a proposed proof. A successful run leaves the analysis and its correspondence to code for independent mathematical review.

The two arguments share a trial function and a symmetry. The first uses a signed overlap, two half-lines and a free mass. This one derives the mass from a force moment on the whole line and checks a new matrix of size 337. Section 6 identifies the two solutions locally. Section 7 gives the decay rate, mechanical invariants and a diagnostic on 48 phases of the seed.

## Optional reconstruction

To verify the shared seed from the combined package, run the following in this directory.

~~~sh
python -I -B -c "import json,pathlib; read=lambda s:json.loads(pathlib.Path(s).read_bytes()); first=read('../profile.json'); force=read('shape.json'); assert force=={k:first[k] for k in ('n','scale','p')}"
~~~

The equality relates the two arguments. It is not a dependency of the standalone force proof.

In a scratch directory with NumPy available, copy only **shape.json**, **build.py** and **verify_force.py**, then run

~~~sh
python -I -B build.py
python -I -B verify_force.py
~~~

The generator overwrites **force-inverse.json** next to itself. Linear algebra libraries may differ. The exact verifier decides whether a candidate passes. A fresh single-threaded build here reproduced the same matrix file byte for byte. In a negative control I added one to the central diagonal element of the represented matrix, by adding its integer scale to entry [168][168] in a scratch copy. Verification then stopped with **ArithmeticError: finite certificate**.

The first exploratory run rejected a target row bound of 30. The measured upper bound was approximately 30.820. The argument in §3 uses 31, with the geometric series and contraction checked again using that bound. The radius and trial function were unchanged.

[Selected verification events](events.jsonl). OpenAI Codex (GPT-6) assisted in derivation, implementation and writing.
