# PC-844 · A second certificate from the contact force and its first moment

[Maksim Krutikov](https://orcid.org/0009-0004-2011-6630) · Independent researcher · ORCID 0009-0004-2011-6630 · [maxkrut](https://github.com/maxkrut)

Proposed computer-assisted argument for [Walter Lehn's problem](https://github.com/OpenRSI-Foundation/physics-commons/issues/88). OpenAI Codex (GPT-6) assisted in derivation, implementation and writing. The analysis and its correspondence to the verification code are open for review.

## Statement and dependence

There is a unit-speed finite-energy solution at **some** mass ratio

$$
0.34284578103588 < \eta < 0.34284578126392 .
$$

This enclosure uses this certificate alone. The [signed-overlap argument](../submission/proof.md) gives a narrower enclosure. Section 6 explains why the two witnesses agree if both arguments hold. Neither argument establishes global uniqueness or the conjectured sequence.

Here the only unknown is a continuous force on the entire real line. The reciprocal mass is a quotient of two moments. The two bead displacements are potentials of this force. The solver uses neither a jump condition nor an input mass. It shares the reflection ansatz and the polynomial seed with the first proof. It uses its own linearization, matrix, residual evaluation and exact verifier. Only [shape.json](shape.json) and [force-inverse.json](force-inverse.json) are inputs to [verify_force.py](verify_force.py).

## 1. Start with displacements

Write $f(z)=(z_+)^{3/2}$. Let $X$ consist of continuous real functions on $\mathbb R$ with finite norm $\|v\|=\sup_x |v(x)|/w(x)$ where $w(x)=2^{-\lfloor |x|\rfloor}$. This is complete by local uniform convergence and passage of the weighted bounds to the limit. Use a bond coordinate $t$ measured at the midpoint. Take $A\in X$ for the force from an even bead to the next odd bead. Seek its reflection for the next bond. Define

$$
a(A)=\int_{\mathbb R}(1/2-y)A(y)\,dy,\quad
d(A)=\int_{\mathbb R}(1/2+y)A(y)\,dy,\quad
r(A)=a(A)/d(A),\quad \eta=1/r(A).
$$

We work near a center with $d>1/3$ and $2<r<3$. Since $\int w=4$ and $\int |y|w=6$, both linear functionals have norm at most 8. Define the two accelerations and displacements by

$$
H_0(s)=A(1/2-s)-A(s+1/2),\qquad H_1(s)=r[A(s-1/2)-A(-s-1/2)],
\qquad Q_i(x)=\frac12\int_{\mathbb R}|x-s|H_i(s)\,ds .
$$

The $H_i$ are odd and have first moments $2a$ and $2rd$ by substitution. Thus $Q_i$ are odd, $C^2$, $Q_i''=H_i$, and their derivatives decay exponentially at both ends. At $+\infty$ the two displacements approach $-a$ and $-rd$ respectively. Equality of those limits gives precisely the moment quotient above.

The signed overlap $U(A)(t)=Q_0(t-1/2)-Q_1(t+1/2)$ therefore decays at both ends. By changing variables it is the full-line potential

$$
U(A)(t)=\int_{\mathbb R}[H(t,y)+rJ(t,y)]A(y)\,dy,\quad
H(t,y)=\frac{|1-t-y|-|t-y|}{2},\quad
J(t,y)=\frac{|-1-t-y|-|t-y|}{2}.
$$

Oddness gives $Q_1(x)-Q_0(x+1)=U(A)(-x-1/2)$. Solve the single equation

$$
F(A)=A-f(U(A))=0. \tag{1}
$$

At a zero both contact laws hold, including at a possible opening of a contact. For an even bead with coordinate $x$ the incoming and outgoing forces are $A(1/2-x)$ and $A(x+1/2)$. For an odd bead they are $A(x-1/2)$ and $A(-x-1/2)$. This verifies both of the original Newton equations with masses $1,\eta$ when $q_n(\tau)=Q_{n\bmod 2}(n-\tau)$. Both signed overlaps and velocities vanish at infinity. The energy sums converge absolutely. Summing the local energy and momentum balances over finite segments gives conservation in the limit since boundary powers and forces vanish uniformly on bounded time intervals. Section 5 gives $A(0)>0$, so at a time when a bond midpoint is zero the energy is positive.

### Bounds for the potential

For estimates use the outward integrals $Dg(x)=\int_x^\infty(s-x)g(s)\,ds$ for $x\ge0$ and $\int_{-\infty}^x(x-s)g(s)\,ds$ for $x<0$. These may have distinct limits at zero for arbitrary $g$. Their weighted bound on either side is $2/(\log 2)^2<9/2$ by $w(x\pm z)/w(x)\le 2\cdot 2^{-z}$ along the outward ray. Put

$$
D_r v=D[v(1-\cdot)+r v(-1-\cdot)-(1+r)v],\qquad
D_*v=D[v(-1-\cdot)-v].
$$

Since $w(\pm1-t)\le2w(t)$, the bounds are $\|D_r\|\le54$ for $2<r<3$ and $\|D_*\|\le15$, allowing separate one-sided values. For every admissible $A$, $U(A)=D_{r(A)}A$ on both rays. This follows by twice differentiating the potential and using its zero limit and zero derivative at the corresponding infinity. Its continuity follows from the potential formula itself. This representation also justifies the weighted Fréchet derivatives by the quotient rule. Composition with $f$ is $C^1$ on $X$ by the scalar bound $|f'(s)-f'(t)|\le(3/2)\sqrt{|s-t|}$ and $w\le1$.

## 2. Center and linearization

Take $A_0=p^3$ from the supplied continuous piecewise Bernstein polynomial $p$. Set $d_0=d(A_0)$, $r_0=r(A_0)$ and $b=3p/2$. Here $r_0$ is recomputed from scratch. The finite checks in §4 give

* $0\le p\le0.82$, $p(0)>1/2$, $p=0$ on $|x|\ge7$, $p\le 1/100$ on $|x|\ge6$, $\|A_0\|\le2$.
* $d_0>1/3$, $2<r_0<3$, and $e=\|U(A_0)-p^2\|<2.5\cdot10^{-14}$, using the computed upper bound for $e$ throughout.
* On every open grid cell $K$ with weight $w_K$, $(\sup_K b)\sup_{t\in K}|A_0(-1-t)-A_0(t)|\le(3/5)w_K$.

The contact-law derivative between $p^2$ and $U(A_0)$ is at most $5/4$ since $0.82^2+e<(5/6)^2$. Hence $\|F(A_0)\|\le(5/4)e$. Define

$$
q(v)=\frac{a(v)-r_0d(v)}{d_0},\quad
S v=U'(A_0)v=D_{r_0}v+(D_*A_0)q(v),\quad
L=1-bS.
$$

Here $\|q\|\le96$. For exact row integration use the equivalent continuous kernel of $S$ obtained by differentiating the full-line formula,

$$
G(t,y)=H(t,y)+r_0J(t,y)+V(t)\frac{(1/2-y)-r_0(1/2+y)}{d_0},
\quad V(t)=\int_{\mathbb R} J(t,y) A_0(y)\,dy . \tag{2}
$$

In isolation $V$ need not decay. The combination in (2) includes the moment correction and does decay as an operator into $X$.

## 3. From 337 rows to the whole space

Use $N=24$ and nodes $i/N$ for $-7N\le i\le7N$. Let $E$ evaluate at the nodes and $I$ linearly interpolate on $[-7,7]$. On vectors use $\max_i |c_i|/w(i/N)$. Interpolation has norm at most one because the weight inside a cell is the larger of the endpoint weights. Products $bIc$ extend continuously by zero outside. For $\|v\|\le1$,

$$
|(Sv)''(t)|\le 12 w(t)+96\,|A_0(-1-t)-A_0(t)|\le396 w(t).
$$

The scalar interpolation error is at most $1/(8N^2)$ times the supremum of the second derivative on each cell, by the two-point interpolation remainder. It vanishes at knots. The product bound of §2 yields

$$
\|b(S-IES)\|\le\delta=\frac{(5/4)12+(3/5)96}{8N^2}.
$$

As $\|ES\|<31$ by §4, the interior bound for $S$ is $31+396/(8N^2)$. For $|t|\ge7$, the outward integration in $D_*A_0$ only samples arguments of modulus at least 6. There $|A_0|/w\le128\cdot10^{-6}$ by support and the small-tail bound. The exterior bound is $54+96\cdot15\cdot128\cdot10^{-6}<55$. Use $\|S\|\le60$ globally.

To solve $(1-bIES)h=z$, write $h=z+bIc$ with $c=ESh$. Thus

$$
Mc=ESz,\qquad M=1-ESbI.
$$

The supplied rational matrix $B$ satisfies $\|1-BM\|<10^{-7}$ and $\|BES\|<31$ by §4. The first inequality implies invertibility of $M$ in finite dimensions. The second applies to arbitrary continuous weighted inputs. A geometric series gives

$$
C_P=1+\frac{(5/4)31}{1-10^{-7}},\qquad
\|(1-bIES)^{-1}\|\le C_P,\qquad
\|L^{-1}\|\le C_P/(1-\delta C_P)<110 .
$$

Here $\delta C_P<1$, so the last inequality follows by a second geometric series. The program also evaluates these bounds with the unrounded row estimates.

## 4. Reproduction and exact bounds

Run **python -I -B verify_force.py** from this directory. No external packages or network access are required. The executable comparisons use integers and fractions. The [transcript](check_output.txt) displays several diagnostics as floating-point approximations. The following is the correspondence between the formulas and the program.

1. **Shape.** Each row of nine integers divided by $2^{52}$ gives degree-eight Bernstein coefficients on a cell of length $1/N$. The second half of the stored data uses the outward coordinate, so both row order and coefficient order are reversed on the negative axis. The function **profile** checks support and all joins, including the origin. Coefficient extrema enclose polynomial ranges. For the product bound, the reflected source for cell $j$ is cell $-N-j-1$. Use the larger of the two differences of opposite cubic extrema, multiplied by $3\max p/2$. Weight checks inside open cells use the larger endpoint weight. At each integer the bound for $A_0$ follows by continuity from the outward cell.
2. **Potential.** Convert Bernstein coefficients to powers by forward differences. On each cell in coordinate $z\in[0,1]$ integrate $p^3$ against $1-z$ and $z$, adding the results to the two endpoints. This table integrates every piecewise affine test function exactly. The mass moments and both kernels at grid targets are of this type. All breaks $y=t,1-t,-1-t$ are grid points. The factors in the code use $26!$ to clear the integration denominators of degrees through 25.
3. **Residual.** Beyond $\pm8$, $U(A_0)$ vanishes by support and moment cancellation. On each interior cell its curvature is $A_0(1-t)+r_0A_0(-1-t)-(1+r_0)A_0(t)$. In **residual**, a power $c_k z^k$ contributes $c_k z^{k+2}/[N^2(k+1)(k+2)]$ before adding the affine part determined by the two potential values. Subtract $p^2$ and convert powers $d_i$ to Bernstein coefficients $\sum_{i=0}^k d_i\binom{k}{i}/\binom{26}{i}$ of degree 26. The endpoint coefficients are tested with the endpoint weights. This bounds the supremum between grid points as well.
4. **Rows.** For each output $i$, take $R(y)=G(i/N,y)$ or $R(y)=\sum_j B_{ij}G(j/N,y)$. Both are affine in $y$ on each grid cell and on each exterior ray past $\pm8$. The routine **row_sum** bounds $\int |R(y)|w(y)\,dy$ inside by the sum of each cell's length times its weight times the average absolute endpoint values. For each exterior ray let $R_*$ be the boundary value and $s$ the outward slope, evaluated with a point **outside** the interval. The remaining contribution is at most $(2|R_*|+3|s|)/256$ since $\int_0^\infty w=2$ and $\int_0^\infty y w(y)\,dy=3$. Divide by $w(i/N)$ to obtain the operator bounds. The table for the transformed rows evaluates $\sum_j B_{ij}|k-j|$ by first differences, increasing the slope by $2B_{ik}$ at each knot $k$.
5. **Matrix defect.** Write $T_i(y)=\sum_j B_{ij}G(j/N,y)$ and let $\phi_k$ be the nodal hats. Integrate exactly
$$
(1-BM)_{ik}=\delta_{ik}-B_{ik}+\int_{-7}^7 T_i(y)b(y)\phi_k(y)\,dy .
$$
Each cell uses the three integrals of $b$ against $(1-z)^2,z(1-z),z^2$ and the endpoint values of $T_i$. The maximum absolute row sum weighted by $w(k/N)/w(i/N)$ bounds the defect. These computations are in **arithmetic**. They do not assume that the inverse generator was accurate.

## 5. Contraction and mass

Work in the closed ball $\|A-A_0\|\le\rho=10^{-11}$. Here $1/d(A)<3.1$. The exact identity
$r(A)-r_0=q(A-A_0)d_0/d(A)$ implies $|r(A)-r_0|\le97\rho$. The computed $r_0$ is between 2.9 and 2.95, so the entire ball stays in $(2,3)$. Let $q_A=r'(A)$. Subtraction gives

$$
\|q_A-q\|\le \frac{8\rho\cdot96+8\cdot97\rho}{d(A)}<5000\rho,\qquad \|q_A\|\le97 .
$$

Since $U'(A)=D_{r(A)}+(D_*A)q_A$, we have

$$
\|U'(A)-S\|\le(15\cdot97+15\cdot2\cdot5000+15\cdot97)\rho
\le153000\rho,\qquad \|U'(A)\|\le61 .
$$

It follows that $\|U(A)-p^2\|\le e+61\rho<(25\cdot10^{-6})^2$. The square-root Hölder bound therefore gives

$$
\|F'(A)-L\|\le(3/2)(25\cdot10^{-6})61+(5/4)153000\rho.
$$

Multiplication by 110 makes the right hand side smaller than 0.26. Thus $A\mapsto A-L^{-1}F(A)$ is a contraction. The fraction of the ball radius used by its image is bounded above by

$$
0.26+110(5/4)(2.5\cdot10^{-14})/\rho<0.61.
$$

This proves existence and uniqueness within the stated force ball. In particular $A(0)>(1/2)^3-\rho>0$. The fixed point is interior. Inverting $r_0\pm97\rho$ and rounding outwards at $10^{-14}$ yields the displayed mass enclosure.

## 6. Cross-check with the signed-overlap proof

This section is optional. For a solution of the first certificate, $u''=A(1-t)+rA(-1-t)-(1+r)A(t)$ with $A=f(u)$. Integration against $t$ gives $0=2a(A)-2rd(A)$ since $u$ and $u'$ decay exponentially. The derivative decay follows from the outward integrals. The two certificates use identical $p$. Hence $\|u-p^2\|\le10^{-12}$ implies $\|A-p^3\|\le2\cdot10^{-12}$ by the mean value theorem. In particular $d(A)>0$ and the moment equation recovers the first proof's $r$. The potential $U(A)$ and $u$ have the same second derivative and vanish at both infinities, so they agree. This puts the first witness strictly inside the second uniqueness ball. The enclosures alone would not have sufficed to identify the waves.

## 7. Decay, momentum and energy

**Tail on the infinite line.** Define $T_k=\sup_{|t|\ge k}|U(A)(t)|/w(t)$ for the exact solution. For $k\ge7$, all sources in the outward integrals at $|t|\ge k+1$ have modulus at least $k$. There $|A|=|f(U(A))|\le T_k^{3/2} w^{3/2}\le T_k^{3/2}w$. Applying the same three-term bound as in §1 gives $T_{k+1}\le54 T_k^{3/2}$. Since $p=0$ outside the support, $54^2 T_7\le54^2(25\cdot10^{-6})^2<2\cdot10^{-6}$. Thus for every integer $j\ge0$,

$$
T_{7+j}\le54^{-2}(2\cdot10^{-6})^{(3/2)^j}.
$$

This double-exponential estimate concerns the signed overlaps of the true wave. It does not impose a compact cutoff.

**Invariants in the question's normalization.** Write $P$ for total momentum and $\mathcal E$ for total mechanical energy. Average the conserved quantities over a time interval of length two, the period up to a shift of two sites. Each sublattice sum becomes half a full-line integral by partition into translated intervals. Since velocities equal $-Q_i'$ and both displacements go from $a$ to $-a$, $P=(1+\eta)a=\int A$. Multiplying the two Newton equations by $Q_0,Q_1$ and integrating by parts gives

$$
\int[(Q_0')^2+\eta(Q_1')^2]\,dx=2\int A(t)U(A)(t)\,dt=2\int A^{5/3}.
$$

Indeed each bond contributes minus its force times its signed overlap to the sum of the two work integrals, and the two bond types have equal integrals by reflection. Boundary terms vanish by bounded displacements and decaying velocities. Including the sublattice factor, mean kinetic energy is $\tfrac12\int A^{5/3}$ and mean potential energy is $\tfrac25\int A^{5/3}$. Thus $\mathcal E=\tfrac9{10}\int A^{5/3}$. Since $0\le A,A_0\le1$,

$$
|P-\int p^3|\le4\rho,\qquad
|\mathcal E-\tfrac9{10}\int p^5|\le6\rho .
$$

The function **invariants** integrates $p^5$ up to degree 40 using $41!$ and gives the outward bounds

$$
1.317654440659\le P\le1.317654440740,\qquad
0.590762964913\le\mathcal E\le0.590762965034 .
$$

**Separate diagnostic on the approximate center.** At phases $\tau=j/24$ for $0\le j<48$, set $C(z)=\int_{-\infty}^z p^3$ and $P_0=\int p^3$. Direct integration of $H_i$ gives velocities at $x=n-\tau$ of $C(1/2-x)+C(x+1/2)-P_0$ on even sites and $r_0[P_0-C(x-1/2)-C(-x-1/2)]$ on odd sites. Sum the original lattice expressions with contact energy $(2/5)p(\pm(x+1/2))^5$ using plus for even $n$ and minus for odd $n$. Sites outside $-10\le n\le12$ contribute zero for this compact seed. The resulting momentum matches $P_0$ exactly. The maximum energy discrepancy from $(9/10)\int p^5$ is below $2\cdot10^{-15}$. These samples check conventions and indexing. Only the analytic arguments above justify the infinite-chain assertion.
