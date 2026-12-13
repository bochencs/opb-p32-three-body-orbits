# Computational log

## Discovery

The inputs were the supplied task description, built-in reference records and equations of motion. The named searches used the rounded reference values only as starting guesses. The other searches used two deterministic midpoint grids:

| Grid | Velocity rectangle | Time cutoff | Accepted double-precision corrections before deduplication |
|:--|:--|--:|--:|
| 105 by 105 | $[0.05,0.75]^2$ | 14 | 4,806 |
| 200 by 200 | $[0.05,0.75]$ by $[0.38,0.74]$ | 32 | 11,670 |

The grids skip squared speeds at least 0.73. The second pass uses at most 190 scan steps per trajectory and tests only the two three-cycle reversors. The primary scan uses order 14. An area sign change triggers an interpolated time and a short reintegration. Small position and radial residuals trigger order-20 variational Newton correction. Repeated returns and alternative symmetric starting points occur often. `selection.txt` records the selected branches, not a list of certified solutions.

## Refinement and partitioning

The fixed-point propagator represents a real by a signed 320-bit integer divided by $2^{256}$. The local time variable is scaled by the step, normally $0.035d^{3/2}$ for instantaneous minimum separation $d$. Position coefficients give velocity coefficients by differentiation. For a pair displacement $D$, the series $s=D\cdot D$ and $U=s^{-3/2}$ satisfy $2sU'=-3s'U$, giving

```math
U_n=-\frac{\sum_{j=1}^n(j+2n)s_jU_{n-j}}{2ns_0}.
```

The high-precision correction uses numerical Jacobian columns and reuses the resulting matrix between refreshes. Taylor orders rise from 30 through 45 and 65 to 74, with a stopping residual below $10^{-57}$. For butterfly IV, the computed three-component residual norms were approximately $4.95\times10^{-7}$, $1.50\times10^{-14}$, $3.65\times10^{-20}$, $6.58\times10^{-39}$ and $9.59\times10^{-63}$. The final trajectory had 10,019 propagation steps. These are centre-generation diagnostics.

Most boundaries are spaced by the accumulated sum of $\Delta t/d^{3/2}$, evaluated with the end separation. The initial butterfly IV mesh used 48 local maxima of separation and 15 additional nodes. The 19 additional entries use seven one-segment, five two-segment and seven three-segment certificates.

## Validation runs

A preliminary three-entry check certified figure-eight, butterfly I and S01 in 78 seconds with six workers. It scored 18.5. The final parameters use a smaller number of segments for butterfly I and S01. Binary64 screening estimated the point and box widths, segment costs and crossing isolation for the full set.

The first full check began at 23:22:36 on December 13, 2026 (Asia/Shanghai). These digests identify the initial run.

| File | SHA-256 |
|:--|:--|
| `submission/orbits.json` | `a43ab1b70799bc5e1f9fedac96f85f10c3c6dbb3479e07e58f2d496bcf98c656` |
| `tests/check.py` | `b555b090ee517c6842aa03687f52e7bafb9320fb8b64fa744f23913932e72fd6` |

The eight-worker run took 3,069 seconds and certified 32 of 33 entries, scoring 98 (28 + 42 + 28). Butterfly IV reached the 240-second wall limit on segment 14 of the point pass. The next run began at 00:14:05 on December 14 with four workers and the identical input, reducing competition for CPU time within each segment.

The four-worker run finished in 4,694 seconds. Butterfly IV completed both passes (38,083 steps, 8,281,922.776516621 work units) but failed inclusion: the preconditioned residual was 8.994780139497697e-16 and the ratio was 32.9911197611564. The wall limit applies separately to each segment and pass, not to the orbit.

## Butterfly IV mesh selection

The checker allows 64 segments per orbit and 192 overall, both already in use. The old mesh's largest estimated derivative contributions came from zero-based segments 29–30 and 35–36, around trajectory rows 4552 and 5449 where the sampled pair separation fell to about 0.000029. Extra boundaries near periapsis increased sensitivity to the node coordinates. Instead, moving one boundary from the encounter around row 3687 to the arc around row 9518 and adjusting the remaining boundaries allowed smaller integration steps under the 85,000-unit limit per pass and segment.

An isolated order-31 trial with step factor 0.0385, 148 bits and inflation 2 finished in 1,892 seconds with a preconditioned residual of 4.884310173935853e-18 but failed at ratio 1.3013294245598312. Treating the midpoint inverse as exact had underestimated the ratio. Including the weighted defect of the rounded Gauss–Jordan inverse gave a prediction of 1.30125 for that same trial.

`BUTTERFLY_IV_ROWS` records the revised zero-based indices in the same 10,019-row trajectory. The two closest encounters now lie between rows 4493 and 4607, and 5390 and 5504. Moving the two outgoing boundaries seven rows later reduced the predicted inverse defect. The revised parameters are order 32, step factor 0.04056, precision 146 bits, inflation 3.5 and relative floor 0. Inflation reduces the residual term in the ratio at the cost of larger derivative enclosures. The aim was tighter inclusion, not a reduction in aggregate work.

The isolated six-worker run finished in 1,742 seconds and matched `butterfly IV` with ratio 0.6156883506155794, compared with the prediction 0.61587. The maximum preconditioned residual was 1.1112329932125805e-18. Both passes together used 38,071 steps and 9,562,786.775465205 work units, with all segments completing within the per-segment wall limit.

The initial velocity and summed flight time were unchanged. The other 32 entries compared equal to the initial submission, and reassembly from the stored trajectories reproduced the revised file byte for byte. Its SHA-256 is `17ecc0868bb55090624be16ba4cda7468ee690dadf3c2c14d5797c6a1cf42516`.

## Final verification

The six-worker check ran from 02:54:36 to 03:50:15 on December 14, 2026 (Asia/Shanghai), taking 3,339 seconds. The unmodified official checker used built-in records version `e9eaf2036dbc` and returned `valid: true`, level A, milestone L4, **33/33 certified and 100.0/100** (A = 30.0, B1 = 42.0, B2 = 28.0). The butterfly IV result matched the isolated run, including period `79.4749538994971` and scaled-period interval `[244.1722736531101, 244.17227365359847]`. The saved report is `check_output.txt`. The summary output was byte-identical under `-B`, `-BO` and `-BOO`.
