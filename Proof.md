# A finite certificate for symmetric three-body returns

The supplied checker certified 33/33 entries, scoring 100.0/100 at level A, milestone L4 (A = 30, B1 = 42, B2 = 28). The submitted file has SHA-256 `17ecc0868bb55090624be16ba4cda7468ee690dadf3c2c14d5797c6a1cf42516`.

## Return section

Use units in which each mass and the gravitational constant are one. Write $z=(r_1,r_2,w_1,w_2)$, with each entry planar, and put $r_3=-r_1-r_2$ and $w_3=-w_1-w_2$. Denote the collision-free Newtonian flow by $\phi_t$. At the initial point

```math
z_0(v)=((-1,0),(1,0),v,v)
```

the angular momentum is zero and the energy is $E=3\lVert v\rVert^2-5/2$. Both quantities are conserved. For the transposition $\sigma_k$ of the two labels other than $k$, set $R_k(r,w)=(-\sigma_k r,\sigma_k w)$. The force is odd and permutation equivariant. Thus $R_k\phi_t=\phi_{-t}R_k$ and $R_3z_0=z_0$.

Let $i<j$ be the labels other than $k$. The terminal condition is

```math
g_k(z)=\big(r_{k,x},r_{k,y},(w_i-w_j)\cdot r_i\big)=0.
```

It gives $r_i=-r_j$. Conservation of angular momentum then gives $r_i\times(w_i-w_j)=0$. The checker excludes $r_i=0$ at the endpoint, so the dot and cross conditions imply $w_i=w_j$. This is exactly the required fixed point of $R_k$.

Reflection about $t=\tau$ continues the arc to $2\tau$ with $z(2\tau)=R_kR_3z(0)$. This product acts by the identity for $k=3$ and by a three-cycle otherwise. Relabelling the same arc gives a collision-free periodic continuation with $T=2\tau$ or $6\tau$, respectively. This argument supplies a period without assuming it is minimal.

## Finite-dimensional equation

For $m$ segments, take $y_0=z_0(v)$ and the unknown vector $u=(v_1,v_2,\delta,y_1,\ldots,y_{m-1})$. The first $m-1$ lengths are fixed. The last length is $\delta$, so $\tau=\sum_{s=0}^{m-2}h_s+\delta$. Define

```math
G(u)=\left((y_{s+1}-\phi_{h_s}(y_s))_{0\le s<m-1},\quad g_k(\phi_\delta(y_{m-1}))\right).
```

There are $8(m-1)+3$ equations and as many unknowns. At a zero, uniqueness of the flow joins the arcs into the required return. For a single segment the matching block is empty.

For centre generation we eliminate the matching variables by forward integration, correct the three remaining unknowns and recover each node along that path. The proof retains **all** node coordinates as independent variables. Each matching row has a negative flow derivative at its start and an identity block at its end. The first flow derivative acts on the two common-velocity directions. The final time column is $Dg_k f$ at the endpoint, where $f$ is the Newtonian vector field.

## Enclosures and inclusion

The decimal strings specify dyadic centres after rounding at each entry's declared precision. For each integration step the checker bounds the state and its initial-data derivatives together. If $F$ denotes this augmented vector field, a box $B$ with

```math
Y+[0,h]F(B)\subset\mathrm{int}\thinspace B
```

encloses the entire step from the incoming enclosure $Y$. The distance bounds keep inverse powers away from singularities. A Taylor polynomial at $Y$ plus the order-$(p+1)$ coefficient evaluated on $B$ times the corresponding power of time bounds the endpoint. Repeating this operation bounds each flow and derivative. The box pass also evaluates the end of the last segment over the time uncertainty. Arithmetic in these checks uses integer midpoint-radius enclosures with outward rounding.

Let $\hat u$ be the submitted centre, $C$ the dyadic preconditioner formed from the midpoint Jacobian, and $b$ the componentwise upper bound on $|CG(\hat u)|$. The relative floor is zero. The inflation $\kappa$ is 3.5 for butterfly IV and 2 for all other entries. The checker rounds $\kappa b$ outward to strictly positive radii $r$ and forms $X=\hat u+[-r,r]$. Its second pass encloses $DG(X)$. For

```math
q=\max_i\frac{b_i+\sum_j |I-C\thinspace DG(X)|_{ij}r_j}{r_i}<1,
```

the map $u\mapsto u-CG(u)$ maps $X$ strictly into itself and is a contraction in the norm $\max_i |u_i|/r_i$. In particular $C\thinspace DG(\hat u)$ is invertible by the norm bound, hence $C$ is nonsingular. The unique fixed point therefore solves $G=0$. `krawczyk_ratio` records the maximum ratio; the strict comparisons use integer arithmetic before conversion to display values.

## Distinguishing the solutions

The signed area $A=(r_2-r_1)\times(r_3-r_1)$ vanishes at each collinearity. On consecutive steps where zero cannot be excluded from $A$, a uniform strict sign for $\dot A$ gives monotonicity. Opposite signs on the two sides isolate a unique interior zero. The inequalities $(r_i-r_k)\cdot(r_j-r_k)<0$ at a collinearity identify the middle body $k$. The two endpoint labels follow from symmetry.

The checker reflects the interior word, swaps the outer labels, and, for a three-cycle, appends the other two relabelled copies. Cyclic cancellation of equal neighbours followed by minimization over relabelling, cyclic shifts and reversal gives a word $w=u^j$ with primitive root $u$. The identity is the pair

```math
\left(u,\frac{T|E|^{3/2}}{j}\right).
```

The power $j$ is a property of the word. Under Newtonian length scaling by $a>0$, time scales by $a^{3/2}$ and energy by $a^{-1}$, leaving this key unchanged. Different roots or disjoint normalized-period intervals for the same root distinguish the returns. The reference names denote matches under the prescribed tolerance, not a uniqueness assertion for all trajectories bearing that name.

## Butterfly IV

The 64-segment system has 507 unknowns: two initial velocity components, the final flight time and 63 independent eight-component nodes. The checker reports the following values for the return with $k=3$ and word power $j=1$:

| Quantity | Checker output |
|:--|:--|
| Reference | butterfly IV |
| Period $T$ | `[79.4749538994971, 79.4749538994971]` |
| Scaled period $T^{\ast}$ | `[244.1722736531101, 244.17227365359847]` |
| Maximum preconditioned residual | `1.1112329932125805e-18` |
| Krawczyk ratio | `0.6156883506155794` |
| Steps, both passes | `38071` |
| Work, both passes | `9562786.775465205` |

The two period endpoints coincide at the displayed floating-point precision, not necessarily in the underlying enclosure. The ratio leaves about 38.4% of the weighted radius unused in the worst row. The checker identifies the return by its word and scaled period, not by the submitted label.

## Reproduction

The proof inputs are the single file `submission/orbits.json` and the supplied `tests/check.py`. Run the verification commands in `README.md`. The saved report provides each period interval, velocity centre and box radius, Krawczyk ratio, reduced word, root, power and normalized-period interval. Decimal centres and the preliminary floating-point cost estimates alone are not the existence test.

## References

1. M. Šuvakov and V. Dmitrašinović, “Three Classes of Newtonian Three-Body Planar Periodic Orbits,” *Physical Review Letters* **110**, 114301 (2013). DOI: `10.1103/PhysRevLett.110.114301`.
2. X. M. Li and S. J. Liao, “More than six hundred new families of Newtonian periodic planar collisionless three-body orbits,” *Science China Physics, Mechanics & Astronomy* **60**, 129511 (2017). DOI: `10.1007/s11433-017-9078-5`.
3. A. Chenciner and R. Montgomery, “A Remarkable Periodic Solution of the Three-Body Problem in the Case of Equal Masses,” *Annals of Mathematics* **152**, 881–901 (2000). DOI: `10.2307/2661357`.
4. T. Kapela and P. Zgliczyński, “The existence of simple choreographies for the N-body problem—a computer-assisted proof,” *Nonlinearity* **16**, 1899–1918 (2003). DOI: `10.1088/0951-7715/16/6/302`.
