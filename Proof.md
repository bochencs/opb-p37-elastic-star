# Construction and numerical evidence

## Constitutive law and equilibrium

The 23 decimal strings in `submission/star.json` specify the entire law. For each
sorted triple sum **distinct** permutations of the monomial, multiply by its
coefficient, then sum over triples. This gives a symmetric degree-six polynomial
in squared principal particle densities. Its central energy is approximately
1.0000000000000708. Dividing by that energy gives weighted coefficient norm
999.979904185247, below 1000. The raw coefficients also pass the individual caps.

Set $u=(\delta/\eta^{2/3})^2$, $v=\eta^{2/3}$. On $(u,v,v)$ the density is $F$,
and $p_r=2uF_1-F$, $p_t=2vF_2-F$. The normalized central pressure is 0.31682103;
the radial modulus $D=\delta\partial_\delta p_r$ is 1.31679042 and
$D+E=0.87233005$ with $E=\eta\partial_\eta p_r$. The regular center thus has
positive pressure, radial modulus and bulk response. The material generates the
anisotropy; it is not a separately specified function of radius.

With $g=1-2m/r$, the equations used are $m'=r^2 F$,
$\phi'=(m+r^3 p_r)/(r^2g)$, $\eta'=3(\delta/\sqrt g-\eta)/r$ and

$$p_r'=2(p_t-p_r)/r-(F+p_r)\phi',\qquad
\delta'=\delta(p_r'-E\eta'/\eta)/D.$$

The checker integrates from the regular central expansion to the first zero of
$p_r$. It computes $C=m(R)/R$. Tangential stress can remain positive there.

## A direction invisible to equilibrium

Write $M_{ijk}$ for the orbit sum. Expanding the squared Vandermonde gives

$$\Delta=M_{024}-2M_{033}-2M_{114}+2M_{123}-6M_{222}.$$

The factor $(x_2-x_3)^2$ makes the value and gradient vanish on the entire
spherical slice. Only the 22, 33 and mixed 23 Hessian entries survive there:
the first two equal $2(u-v)^4$ and the mixed entry is its negative. Thus the
restrictions of both pressure functions, and **all their derivatives along the
slice**, are unchanged by adding $a\Delta$. This covers the equilibrium and the
zero-frequency displacement/traction system. Central energy
is invariant too. Subtracting the 024 coefficient times $\Delta$ selects a unique
representative with that coefficient zero. Normalization leaves 21 shape variables.

## Exact angular reduction and amplitude selection

Use the pinned solver's normalized acoustic block. Let its diagonal endpoints
at $t=0,1$ be $(A_0,A_1)$ and $(B_0,B_1)$; the squared off-diagonal is
$k t(1-t)$. The scalar polarization has endpoints $(S_0,B_1)$. The only changes
are $B_0,S_0\mapsto B_0+ah,S_0+ah$ with $h=4v(u-v)^4/F_2\ge0$.

For a desired squared-speed clearance $e$, subtract $e$ from all endpoints.
Denote the shifted block endpoints by $X_i,Y_i$. With nonnegative endpoints,
divide the determinant by $t(1-t)$ in the open interval and set $s=t/(1-t)$:

$$X_0Y_0/s+X_1Y_1s+X_0Y_1+X_1Y_0-k.$$

Minimizing over positive $s$ gives the equivalent condition
$\sqrt{k}\le\sqrt{X_0Y_1}+\sqrt{X_1Y_0}$. This includes endpoint limits and
tests the full quadratic, not sampled directions. For $X_1>0$ the lower bound is

$$Y_0\ge [\max(0,\sqrt{k}-\sqrt{X_0Y_1})]^2/X_1.$$

The scalar requires $S_0+ah\ge e$. Applying the same reasoning to the complement
replaces each endpoint by one minus itself and reverses the amplitude sign.
`finish.py` requires strictly positive fixed shifted endpoints, checks zero slopes
directly, and intersects all remaining lower and upper bounds. The coefficient
box is intersected separately. For the weighted absolute sum, enumerate all 32
sign choices on the five affected orbits: their maximum equals the weighted
absolute sum on those orbits, so five-variable cancellation is handled exactly
in the algebra. A small numerical reserve is left below the norm cap.

For the final shape the two-mesh intersection at zero clearance was approximately
[-0.872099302185, -0.872099077488]. Bisection in clearance gave about 2.50e-7.
The midpoint of the interval at 95% of that clearance gave $a\approx-0.872099188335$.
The checker independently recomputed derivatives from the submitted decimals.

## Verification and scope

| Pinned solver diagnostic | 4096 | 8192 |
|---|---:|---:|
| Radius | 1.1536252951829056 | 1.1536252951883057 |
| Mass | 0.4549364840532272 | 0.4549364840532956 |
| Compactness | 0.3943537697663761 | 0.3943537697645894 |
| Minimum displacement | 0.740172494718 | 0.740172494464 |
| Normalized surface traction | 0.000116999382218 | 0.000116999507956 |
| Largest fractional step | 0.01242404 | 0.00624948 |
| Checker acoustic margin | 2.39833e-7 | 2.39787e-7 |
| Unshifted minimum complement determinant | 1.71358e-7 | 1.71312e-7 |

The regular zero-mode solution starts with displacement one and traction
$3(D+E)$ at the center. The checker tests positivity of displacement throughout
and of surface traction normalized by initial traction times absolute surface
displacement. Both exceed 1e-4 on both grids. This is the task's radial stability
test, not a computed eigenfrequency or a claim about nonspherical modes.

Across both audited profiles and the exact center, without the checker's
$10^{-7}$ acoustic tolerance shift,
diagonal entries exceed 2.49e-7, their complements exceed 2.50e-7 and the block
determinant exceeds 0.253. The minimum density exceeds 0.8598, tangential pressure
exceeds 0.2946, and density minus the larger pressure exceeds 0.4854. The radial
pressure is positive in the interior and vanishes at the located surface.
Squared stretches lie between 0.5038 and 1.2051. All conditioning, step and
profile checks passed. Compactness differs by less than 1.8e-12 between grids;
subtracting 0.000002 from the lesser gives **0.3943517697645894**.

These are numerical radial audits under the specified protocol, not rigorous
continuum enclosures, a proof of global optimality, or a bound on other materials.
