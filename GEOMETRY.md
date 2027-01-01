# Geometry of the viewer

The model uses complex coordinates $(z,w)$ on $S^3$, with $|z|^2+|w|^2=1$. The knot or link is $F^{-1}(0)$. A point outside this set lies in the unique open page with $\theta=\arg(-F)$. We render the closure of each page. The contours are level sets of $|F|$. The return map comes from carrying points continuously through this family. Its isotopy class on the open page is intrinsic, while individual paths depend on the transport.

| Knot or link | Field | Genus | Boundary circles | Period or numerical window |
| --- | --- | ---: | ---: | --- |
| Unknot | $z$ | 0 | 1 | 1 turn |
| Hopf link | $z^2+w^2$ | 0 | 2 | 2 turns |
| Trefoil | $z^2+w^3$ | 1 | 1 | 6 turns |
| Figure-eight | Lemniscate braid field, derived below | 1 | 1 | 5 turns sampled |
| Cinquefoil | $z^2+w^5$ | 2 | 1 | 10 turns |
| $6_2$, $6_3$, square knot | Critical-value braids | 2 | 1 | 3 turns sampled |
| $W(3,4)$ | Lemniscate braid | 3 | 1 | 3 turns sampled |
| $W(3,5)$ | Lemniscate braid | 4 | 1 | 3 turns sampled |
| $W(3,7)$ | Lemniscate braid | 6 | 1 | 3 turns sampled |
| Septafoil | $z^2+w^7$ | 3 | 1 | 14 turns |
| $T(3,4)$ | $z^3+w^4$ | 3 | 1 | 12 turns |
| $T(3,5)$ | $z^3+w^5$ | 4 | 1 | 15 turns |

For the unknot rotate $z$ by the page angle. For $F=z^p+w^q$ use the motion

$$
(z,w)\longmapsto(e^{i\theta/p}z,e^{i\theta/q}w).
$$

It multiplies $F$ by $e^{i\theta}$. This preserves the knot as a set, while individual boundary points can slide. The finite periods given above concern this choice of transport. One must distinguish it from monodromy up to isotopy fixing the boundary pointwise. For the Hopf link, for instance, the latter is a Dehn twist. A Dehn twist cuts along a circle, rotates once in a thin annular neighbourhood and rejoins the surface, fixing both edges.

For the torus examples the code triangulates angular patches using the ratio of the two radii that makes the imaginary parts of the summands cancel. Matching seams form a connected surface of Euler characteristic $p+q-pq$. The number of boundary components is $\gcd(p,q)$. For the marked loop, take the chord joining two neighbouring roots of unity in the $W$ plane. In $Z^p+W^q=1$ two consecutive $p$th roots of $1-W^q$ meet at the endpoints, making a closed curve. Scale $(Z,W)$ by $(s^{q/p},s)$ with positive $s$ until it lies on the unit 3-sphere, then apply the initial phase offset. This turns the chord into the displayed loop.

The camera first stereographically projects from $(1,0)\in\mathbb C^2$. It then compresses large radii by sending $X$ to $X/\sqrt{1+\|X\|^2/2.4^2}$. The projection pole lies on the 180° page. We fade the far end of that sheet. The rendering shows up to two layers of transparent surface per pixel and emphasises the knot and loop through folds. Geometry is sampled by triangles and polylines. Moving views use lower resolution. The viewer shows one page at a time. Changing the angle moves through the family of pages.

## Tracking the loop

For the trefoil and figure-eight, two signed winding numbers describe how a loop winds around the handle of the page. A full turn acts on those numbers by an integer matrix.

Let $B$ be the action of the return map on first homology. We take $a$ to be the displayed initial curve. Choose the second generator to be $Ba$ for the trefoil and $Ba-2a$ for the figure-eight. In both cases the intersection of $a$ with $Ba$ has magnitude one. For the trefoil the two successive branch chords share a single endpoint. In the local square-root coordinate their lifts meet transversely there. For the figure-eight the signed crossing test in test/check.js measures this pairing independently. We choose signs so the pairing with the second generator is positive.

The characteristic polynomial is $t^2-t+1$ for the trefoil and $t^2-3t+1$ for the figure-eight. In these bases the matrices are

$$
B_{3_1}=\begin{pmatrix}0&-1\\1&1\end{pmatrix},\qquad
B_{4_1}=\begin{pmatrix}2&1\\1&1\end{pmatrix}.
$$

The winding pair after $n$ turns is $B^n(1,0)^T$. The trefoil has $B^3=-I$, so its three-turn image traces the same loop in reverse.

The numerical 3D integrator advances with the phase gradient and straightens the loop locally within the current page. Each small step resamples the curve and projects the adjusted points back to the required phase on the unit sphere. This keeps excess folding under control. The bead labels a sample of the smoothed representative. At each figure-eight return the tests independently count algebraic intersections with the initial cycle and the proper arc described below, giving the two winding coordinates. The tests recover $(1,0),(2,1),(5,3),(13,8),(34,21),(89,55)$. The turn limits control sampling error and memory. They have no topological significance.

## Why the figure-eight pages form an open book

Use complex coordinates `(z,w)` on the unit 3-sphere. Put $r=|w|$, $t=\arg w$ and $u=z/(Lr^2)$, with $L>0$. For $w\ne0$, these coordinates identify the complement of the axis with $\mathbb C\times S^1$. The inverse uses

$$
r^2=\frac{2}{1+\sqrt{1+4L^2|u|^2}},\qquad z=Lr^2u,\qquad w=r e^{it}.
$$

Consider the three points in the complex plane

$$
u_j=\cos h_j+\tfrac{i}{2}\sin(2h_j),\qquad h_j=(2t+2\pi j)/3,\quad j=0,1,2.
$$

They trace the three-strand lemniscate braid with two repeats. Its closure is the figure-eight knot. This is the braid of [Bode, Dennis, Foster and King](https://arxiv.org/abs/1611.02563), equations (3)–(6). Here we compactify using the coordinate $z/r^2$.

The polynomial in these three roots is

$$
G(u,t)=u^3-\left(\tfrac9{16}+\tfrac{3i}{4}\sin 2t\right)u
-\tfrac7{16}\cos 2t-\tfrac i{32}\sin 4t.
$$

Multiplying by $L^3r^6$ gives the smooth field $F$ on the 3-sphere used in the code. This factor is positive off the axis, so the phases agree. On the axis we have $F=z^3$, hence the phase has nonzero derivative along the axis. On the knot, the three roots are simple, so the real and imaginary parts give two local normal coordinates. It remains to exclude critical points of the phase away from these sets.

### Critical points of the phase

At fixed $t$, the complex derivative of $G$ is nonzero except at $u=\pm\sqrt D/4$, where $D=3+4i\sin(2t)$. Everywhere else the phase varies in some planar direction. At each exceptional point we check the derivative of the critical value with respect to $t$.

Put $h=2t$, $s=\sin h$, $C=\cos h$, $R=|D|$ and $a=\Re\sqrt D=\sqrt{(R+3)/2}$. Take the square root with positive real part. At the positive critical point the rescaled value is

$$
V(h)=-32G(\sqrt D/4,t)=14C+i\sin(2h)+D^{3/2}.
$$

Differentiation gives

$$
\operatorname{Im}(\bar V V')
=28C^3+18RC+84a C^2+2a(6-R)(2C^2-1)
+24s^2 C^2/a+28s^2(6+R)/a.
$$

The bounds $3\le R\le5$, $\sqrt3\le a\le 2$, and $|RC|\le25/8$ imply that this expression is at least $126-28-18\cdot25/8-12>0$. For the third inequality, maximize $C^2(25-16C^2)$. At the negative critical point the rescaled value is $-V(\pi-h)$, so its angular derivative is strictly negative. The phase map is therefore a submersion everywhere off the knot. Removing a sufficiently small open tube and applying the proper submersion theorem, together with the local normal coordinates on the tube, gives the open book.

### Transport

Write $F=A+iB$. For a point $p\in S^3$, let $Z=(I-pp^T)(A\nabla B-B\nabla A)$. The velocity

$$
X(p)=\frac{A^2+B^2}{\|Z\|^2}Z
$$

advances the phase by one radian per unit time while minimizing speed in the round metric. The code integrates this choice of transport using a fourth-order Runge–Kutta method. Point trajectories depend on the choice of transport. The mapping class on the page is intrinsic.

### The figure-eight loop

Take $w$ real and restrict to the positive branch of $3(\Re u)^2-(\Im u)^2=9/16$. The imaginary part of $G$ vanishes there. Its real part is $-8x^3+9x/8-7/16$ for $x=\Re u$, strictly negative when $x\geq\sqrt3/4$. The two choices of sign of $w$ give arcs meeting smoothly at $w=0$. The explicit parametrisation is in src/cycle.js.

To see that the loop is essential, take a proper arc on the page with $w>0$. Start at the root $u=1$, follow the real axis to $-\sqrt3/4$, then follow $u=x+i\sqrt{3x^2-9/16}$ with decreasing $x$ until reaching the knot at $x=-1/2$. This arc crosses the loop exactly once and transversely at $u=\sqrt3/4$. Its intersection number with the loop is therefore $\pm1$.

The figure-eight uses $L=1.08$. Its mesh is generated by the sector method below. The 3D loop uses fourth-order Runge–Kutta time steps with adaptive curve subdivision and local smoothing, as described above.

### More weaving knots

Repeat the three-strand lemniscate braid $m$ times to obtain the closure of $(\sigma_1\sigma_2^{-1})^m$. For $m$ coprime to 3, its strand permutation is a three-cycle. The closure is a knot $W(3,m)$. For $m=2,4,5,7$ these are respectively $4_1$, $8_{18}$, $10_{123}$ and $14a19470$. The three Seifert discs and $2m$ bands of this homogeneous braid give Euler characteristic $3-2m$ and genus $m-1$. The page meshes independently give the same numbers.

In the figure-eight argument replace $2t$ by $mt$ throughout, so $h=mt$, and write

$$
g(s)=s\exp(\beta-\beta/s),\quad s=|w|^2,\quad u=\frac{z}{Lg(s)}.
$$

Here $g(0)=0$, $\beta=0$ for the figure-eight and $\beta=0.012$ for the other weaving knots. This is a valid coordinate chart for $w\ne0$ because $s+L^2|u|^2g(s)^2=1$ has a unique positive solution. Multiplication by $L^3g(s)^3$ turns the braid polynomial into a global smooth field. When $\beta>0$ the exponential and all its derivatives tend to zero faster than any power at $s=0$, so the angular terms extend smoothly by zero. The field is $z^3$ on the axis. Away from the axis the critical-value argument is unchanged, as the angular derivatives acquire only the positive factor $m/2$. This gives the open book for each $m$.

To draw the first loop use the same positive branch as for the figure-eight, this time in the two half-planes $\arg w=0$ and $2\pi/m$. The arcs meet at $w=0$, and the same proper arc on the page intersects the resulting loop exactly once.

For numerical sampling the mesher parametrises $S^3$ as $(\cos\psi\,e^{i\lambda},\sin\psi\,e^{it})$ for $0\leq\psi\leq\pi/2$. The $t$ circle collapses at the first endpoint and the $\lambda$ circle at the second. It samples one sector of width $2\pi/m$ in $t$, slices tetrahedra by the chosen phase, corrects the vertices by Newton iteration, rotates $m$ copies and identifies their common edges.


### Six-crossing homogeneous braids

The three additional genus-two examples are closures of three-strand braids. Write $a=\sigma_2$ and $b=\sigma_1^{-1}$. The words are `aababa` for $6_2$, `abbaab` for $6_3$ and `abbbaa` for the square knot. With $p$ letters $a$ and $q$ letters $b$, put $t=\arg w$, $L=0.52$ and $u=z/(L|w|^2)$. In each slice we prescribe the two critical values of a monic cubic to be

$$
V=-2(1+\zeta(t))e^{ipt},\qquad W=2(1-\zeta(t))e^{-iqt}.
$$

Here $\zeta$ is the degree-three trigonometric interpolant on the six event times $t_j=(2j+1)\pi/6$, with values $-0.42$ for $a$ and $+0.42$ for $b$. We use the sine term at frequency three. For these words, the sum of the constant magnitude and the three harmonic amplitudes is at most $0.42\cdot 7/3=0.98$. Thus the critical values stay nonzero. Their arguments coincide precisely at the event times, where their radii differ.

The difference $W-V$ has winding number zero. Indeed,

$$
(W-V)/4=e^{i(p-q)t/2}\left(\cos(3t)+i\zeta(t)\sin(3t)\right).
$$

On each interval $[j\pi/3,(j+1)\pi/3]$, the parenthesis makes a signed half turn, negative for $a$ and positive for $b$. This cancels the prefactor over the full period. Take a periodic cube root $D^3=(W-V)/4$ with $D(0)=1$. The cubic

$$
G(u,t)=u^3-3D(t)^2u+(V+W)/2
$$

has the desired values at $D$ and $-D$. Its phase varies in a planar direction where the complex derivative is nonzero. At the two critical points, the two phase velocities are precisely $p$ and $-q$. Hence the phase has no critical points. As before, $F=L^3|w|^6G$ extends to the axis by $F=z^3$.

To read the braid, continuously change the two angular speeds so that only the inner critical value moves during each event interval, keeping their relative angular speed at six. This deformation preserves the event times and avoids both collisions and the origin. Starting with radii equal at each interval endpoint, one critical value now goes around zero once inside the stationary one, and the cubic returns to its original coefficients. Encircling a simple critical value exchanges a pair of neighbouring roots by a half twist. The positive motion at the right saddle gives $a$, and the negative motion at the left saddle gives $b$. The code follows the roots directly and uses a periodic Hermite table for fast numerical evaluation of the coefficients.

Finally the initial marked loop joins the positive hyperbola branches $3(\Re u)^2-(\Im u)^2=3$ in slices $t=0$ and $t=\pi$ for $6_2$ or $t=2\pi/3$ for the other two examples. In these slices the cubic has real coefficients with $D^2=1$ and its restriction to the branch is negative real. The branches join at $w=0$. The proper arc between the middle and right real roots in the $t=0$ slice intersects the loop transversely once, so it is essential.


## Background

- [Bode, Dennis, Foster and King on lemniscate knots](https://arxiv.org/abs/1611.02563)
- [Di Prisa and Şavk on the Turk’s head knot family](https://www.sciencedirect.com/science/article/pii/S0723086926000241)
- [Culler, Jaco and Rubinstein on once-punctured torus bundles](https://marc-culler.info/static/home/papers/TorusBundles.pdf)
