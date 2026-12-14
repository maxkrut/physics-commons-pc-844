"""Additional audit for PC-844. Run with Python 3.10+ and the pinned repository root.
No third-party packages. Reads only the two force-side integer data files.
"""
from fractions import Fraction as Q
from math import comb, factorial
from pathlib import Path
import json
import sys


def require(test, name):
    if not test:
        raise ArithmeticError(name)


def show(label, value):
    print(label, format(float(value), ".16g"))


def multiply(x, y):
    out = [0] * (len(x) + len(y) - 1)
    for i, a in enumerate(x):
        for j, b in enumerate(y):
            out[i+j] += a*b
    return out


def audit(folder):
    data = json.loads((folder / "shape.json").read_text(encoding="ascii"))
    inv = json.loads((folder / "force-inverse.json").read_text(encoding="ascii"))
    n, s = data["n"], data["scale"]
    require(n == 24 and s == 2**52, "grid")
    q, matrix = inv["scale"], inv["matrix"]
    radius, outer = 7*n, 8*n
    knots = range(-radius, radius+1)
    cols = range(-outer-1, outer+2)
    require(len(matrix) == len(knots) and type(q) is int and q > 0, "matrix")
    require(all(len(row) == len(knots) and all(type(x) is int for x in row)
                for row in matrix), "matrix entries")
    right, left = data["p"]
    require(len(left) == len(right) == outer, "halves")
    cells = [row[::-1] for row in left[::-1]] + right
    require(all(len(b) == 9 and all(type(k) is int and 0 <= k <= s for k in b)
                for b in cells), "degree or sign")
    require(all(u[-1] == v[0] for u, v in zip(cells, cells[1:])), "joins")
    require(all(not any(b) for b in cells[:n] + cells[-n:]), "support")

    # Work in the unnormalised Bernstein basis z^k (1-z)^(m-k).
    # All integrations use the integer beta identity i! j! / (i+j+1)!.
    mass = dict.fromkeys(range(-outer, outer+1), 0)
    hats = {}
    fact = [factorial(i) for i in range(27)]
    for j, row in enumerate(cells, -outer):
        base = [v*comb(8, k) for k, v in enumerate(row)]
        cube = multiply(multiply(base, base), base)
        mass[j] += sum(c*fact[k]*fact[25-k] for k, c in enumerate(cube))
        mass[j+1] += sum(c*fact[k+1]*fact[24-k] for k, c in enumerate(cube))
        hats[j] = [3*sum(c*fact[k+r]*fact[10-k-r] for k, c in enumerate(base))
                   for r in range(3)]
    a = sum((n-2*j)*v for j, v in mass.items())
    d = sum((n+2*j)*v for j, v in mass.items())
    require(3*d > 2*n*n*fact[26]*s**3 and 2*d < a < 3*d, "moments")
    print("grid rows", len(knots), "matrix entries", len(knots)**2)
    show("center eta from force", Q(d, a))

    # Integer rows for the derivative kernel, at all knots and two exterior points.
    den = 2*n*d*d
    raw = []
    for i in knots:
        def h(j):
            return abs(n-i-j) - abs(i-j)
        def k(j):
            return abs(n+i+j) - abs(i-j)
        v = sum(k(j)*b for j, b in mass.items())
        raw.append([d*(d*h(j) + a*k(j)) + v*((n-2*j)*d - (n+2*j)*a) for j in cols])

    def weight(i):
        return 2**(8-abs(i)//n)

    def integral(row):
        # Scale the integral by 256 * 2n. Cells take their interior weight.
        bounded = sum((abs(row[j+outer+1]) + abs(row[j+outer+2]))
                      * 2**(8-abs(2*j+1)//(2*n)) for j in range(-outer, outer))
        for end, extra in [(1, 0), (-2, -1)]:
            bounded += 2*n*(2*abs(row[end]) + 3*n*abs(row[extra]-row[end]))
        return bounded

    point, index = max((Q(integral(row), 2*n*den*weight(i)), i)
                       for i, row in zip(knots, raw))
    show("upper estimate on ES", point)
    print("maximizing grid index", index)
    require(30 < point < 31, "reported grid estimate")
    # Direct dense multiplication B G. No distance recurrence or power-basis code.
    columns = list(zip(*raw))
    forced = defect = Q(0)
    scale = 2*n*fact[11]*s
    for i, b in zip(knots, matrix):
        t = [sum(x*y for x, y in zip(b, col)) for col in columns]
        forced = max(forced, Q(integral(t), 2*n*den*q*weight(i)))
        err = [((q if i == k else 0)-v)*den*scale for k, v in zip(knots, b)]
        for j in range(-radius, radius):
            l, m, r = hats[j]
            u, v = t[outer+1+j:outer+3+j]
            err[j+radius] += u*l + v*m
            err[j+radius+1] += u*m + v*r
        defect = max(defect, Q(sum(abs(x)*weight(k) for x, k in zip(err, knots)),
                               q*den*scale*weight(i)))
    show("weighted defect", defect)
    show("preconditioned forcing bound", forced)
    require(defect < Q(1, 10**7) and forced < 31, "matrix bounds")

    # Conservative thresholds from the analytic argument, including the revised bound.
    require(31 + Q(396, 8*n*n) < 32, "interior")
    require(54 + 96*15*Q(128, 10**6) < 55, "exterior")
    delta = (Q(5, 4)*12 + Q(3, 5)*96)/(8*n*n)
    cp = 1 + Q(5, 4)*31/(1-Q(1, 10**7))
    require(cp*delta < Q(627, 1000), "Neumann factor")
    lifted = cp/(1-cp*delta)
    require(lifted < 107, "inverse")
    rho, residual = Q(1, 10**11), Q(25, 10**15)
    require(residual + 61*rho < Q(25, 10**6)**2, "root")
    theta = 110*(Q(3, 2)*Q(25, 10**6)*61 + Q(5, 4)*153000*rho)
    fraction = theta + 110*Q(5, 4)*residual/rho
    require(theta < Q(26, 100) and fraction < Q(61, 100), "ball")
    for name, val in [("conservative projection factor", cp*delta),
                      ("conservative inverse bound", lifted),
                      ("contraction bound", theta), ("ball fraction bound", fraction)]:
        show(name, val)
    print("PASS. Row estimates and conditional scalar bounds only.")


if __name__ == "__main__":
    audit(Path(sys.argv[1]) / "force-check")
