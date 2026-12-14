"""Optional PC-844 regeneration and negative control in a disposable directory.
Usage: python -I -B rebuild.py PATH_TO_PINNED_CHECKOUT
Requires NumPy for regeneration and Node.js for the integer audit.
"""
import json
import os
from pathlib import Path
import shutil
import subprocess
import sys
import tempfile


def need(test, what):
    if not test:
        raise ArithmeticError(what)


def main(root):
    with tempfile.TemporaryDirectory() as name:
        work = Path(name)
        force = work / "force-check"
        force.mkdir()
        for f in ("construct.py", "inverse.py", "verify.py", "audit.mjs",
                  "force-check/build.py", "force-check/verify_force.py"):
            shutil.copyfile(root/f, work/f)
        env = os.environ.copy()
        for k in ("OPENBLAS_NUM_THREADS", "OMP_NUM_THREADS", "MKL_NUM_THREADS",
                  "BLIS_NUM_THREADS", "VECLIB_MAXIMUM_THREADS"):
            env[k] = "1"

        def run(script, folder=work, fail=False):
            cmd = ["node", script] if script.endswith(".mjs") else [sys.executable, "-I", "-B", script]
            result = subprocess.run(cmd, cwd=folder, env=env, capture_output=True, text=True)
            if fail:
                need(result.returncode != 0 and "ArithmeticError: finite certificate" in result.stderr,
                     "wrong negative control outcome")
                print("PASS. Central-entry mutation rejected by the finite certificate check.")
            else:
                need(result.returncode == 0, script)
                print(script)
                print(result.stdout.strip())

        def compare(f):
            print(f, "byte match", (root/f).read_bytes() == (work/f).read_bytes())

        import numpy
        print("NumPy", numpy.__version__)
        run("construct.py")
        run("inverse.py")
        compare("profile.json")
        compare("inverse.json")
        run("verify.py")
        run("audit.mjs")
        data = json.loads((work / "profile.json").read_text())
        shape = {k: data[k] for k in ("n", "scale", "p")}
        need(shape == json.loads((root / "force-check/shape.json").read_text()), "shape mismatch")
        print("Exact shape comparison passed. No reciprocal mass passed to force solver.")
        (force / "shape.json").write_text(json.dumps(shape), encoding="ascii")
        run("build.py", force)
        compare("force-check/force-inverse.json")
        run("verify_force.py", force)
        f = force / "force-inverse.json"
        matrix = json.loads(f.read_text())
        matrix["matrix"][168][168] += matrix["scale"]
        f.write_text(json.dumps(matrix), encoding="ascii")
        run("verify_force.py", force, fail=True)


if __name__ == "__main__":
    main(Path(sys.argv[1]).resolve())
