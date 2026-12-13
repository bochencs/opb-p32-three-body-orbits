# Planar equal-mass three-body orbits

**Official checker: 100.0/100, level A, milestone L4.** All 33 of 33 orbits certified. The score breakdown is A = 30.0, B1 = 42.0, B2 = 28.0. The local run used the checker's built-in records (`e9eaf2036dbc`) and took 3,339 seconds with six workers.

`submission/orbits.json` contains the multiple-shooting centres for 14 named orbits and 19 other returns. `Proof.md` describes the reduction and the numerical test. `check_output.txt` is the JSON output from the official checker. `log.md` records the computation.

Submission SHA-256: `17ecc0868bb55090624be16ba4cda7468ee690dadf3c2c14d5797c6a1cf42516`.

Butterfly IV matched the reference at period `79.4749538994971` with scaled period in `[244.1722736531101, 244.17227365359847]`. Its Krawczyk ratio was `0.6156883506155794`, with preconditioned residual `1.1112329932125805e-18` and work `9562786.775465205`. The isolated run took 1,742 seconds. The 240-second safety limit applies to each segment of each pass, not the entire orbit.

## Verify the submitted file

Run from the package root. Set `CHECKER` to the path of the supplied `tests/check.py`. Only Python's standard library is needed for verification.

```sh
export CHECKER=/path/to/tests/check.py
RSI_CHECK_WORKERS=6 python3 -B "$CHECKER" submission > check_output.txt
python3 -B summary.py
```

The checker writes the individual diagnostic lines to standard error. `summary.py` checks the saved result against the orbit names, counts, reference matches and score, and prints a Markdown table. The proof computation is the first command invoking `check.py`, not the summary.

## Regenerate the centres

The generation run used Apple Clang 21, Python 3.13.13, NumPy 2.5.5 and mpmath 1.3.0 on little-endian arm64. Use a fresh `scratch` directory: the batch driver reuses completed trajectories. The C++ fixed-point arithmetic requires `__uint128_t`. The shared library has the same filename on macOS and Linux.

```sh
mkdir -p scratch
clang++ -std=c++17 -O3 -Wall -Wextra -Werror -pthread scan.cpp -o scratch/scan
clang++ -std=c++17 -O3 -shared -fPIC flow.cpp -o scratch/flow.so
scratch/scan 105 14 7 > scratch/hits
scratch/scan 200 32 5 satellites > scratch/extra
python3 -B batch.py "$CHECKER"
python3 -B assemble.py
```

`scan.cpp` searches for near returns at signed-area crossings and corrects the two velocities and time using the variational equations. The second scan concentrates on short paths ending at the first or second reversor. With no arguments the executable reads trial rows `vx vy tau k` from standard input and applies Newton correction directly.

`selection.txt` identifies returns from the two scans by rounded scale-invariant period and velocity branch. `batch.py` uses the rounded initial guesses printed in the checker's built-in records for the named families. `shoot.py` and `flow.cpp` recompute the velocities, times and trajectories in high precision. `assemble.py` selects nodes from these trajectories. `settings.txt` stores `id:segments:order:step_factor:bits` and the output label. The B2 labels S01–S19 refer only to this package.

## Optional parameter screening

```sh
clang++ -std=c++17 -O3 -shared -fPIC predict.cpp -o scratch/predict.so
python3 -B tune.py $(cut -d' ' -f1 settings.txt)
DETAIL=1 python3 -B tune.py a9:64:32:.04056:146
```

`predict.cpp` and `tune.py` estimate the largest single-segment work, total point work, preconditioned residual, inclusion ratio, primitive word and normalized period per power. For butterfly IV, `derivatives.py` uses symmetric differences of the fixed-point flow to estimate the midpoint Jacobian. The tuner applies the checker's floating-point inversion and quantization to this approximation to estimate the error in the inverse. Binary64 endpoint derivatives alone were unreliable at the two closest encounters.

`DETAIL=1` reports point steps and work, the maximum outgoing state radius divided by the maximum incoming state radius, and each segment's maximum weighted derivative contribution. Those maxima need not occur in the same row. Only the official integer-interval calculation establishes inclusion.
