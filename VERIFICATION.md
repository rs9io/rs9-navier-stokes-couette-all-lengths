# Verifying the all-length proof

The [manuscript](manuscript/paper.pdf) gives the analytic argument. The [standalone verifier](replay.py) checks its finite inequalities using integers and rationals. It takes the same input for every channel length. No time integration, trial flow, floating-point tolerance or previous result is needed.

## Clean replay

Keep the complete distribution together. The tested environment is CPython 3.12.14, python-flint 0.9.0 and FLINT 3.6.0. From this directory, use [uv](https://docs.astral.sh/uv/) as follows.

```sh
uv venv --python 3.12.14 .venv
uv pip install --python .venv/bin/python python-flint==0.9.0
.venv/bin/python -I -B replay.py
```

Only installation needs network access. Independently check the 16 listed files with `shasum -a 256 -c SHA256SUMS` on macOS or `sha256sum -c SHA256SUMS` on Linux. [The manifest](SHA256SUMS) excludes itself. Matching checksums establish file integrity.

The program exits zero on success and ends with a JSON line. The expected measurements for this distribution are as follows.

| Field | Meaning | Expected |
|---|---|---|
| `manifest` | Number of listed files | 16 |
| `flint` | Library version in the tested installation | 3.6.0 |
| `edges` | Lower endpoints for $R_*,k_-,k_+$ in units of $10^{-11}$ | 17721418680183, 244791747276, 558075241883 |
| `leaves` | Terminal cones for the three polynomial tests | 157, 133, 62 |
| `stress_cap` | Rational upper bound for the sum of the two stress costs | 5795123521/10000000000 |
| `window_costs` | Costs for 50 pairs of narrow and wide windows | 100 |
| `pieces` | Frequency intervals for the two viscosity tests and the comparison | 50, 30, 30 |

Each upper endpoint in `edges` is one integer unit above the reported lower endpoint. The six `REJECT` lines are required. The verifier negates the low stress, doubles a single Jensen subtraction, transposes a wave interaction, swaps the two wave costs, removes the free-flux dissipation and tries the uncorrected energy test at Reynolds 177.215 and wavenumber 3.787. Each must fail the positive-pivot test. An unsuccessful pivot alone would be inconclusive for the flow. The energy-growth statement uses the determinant proof in Section 3.

## From numbers to inequalities

1. [energy.py](certificates/energy.py) bounds the entire determinant and its derivative by truncating the scalar recurrence with a rational tail. The signs and the shape argument in Section 3 locate the energy threshold and both edges.
2. [sector.py](certificates/sector.py) proves three homogeneous polynomial inequalities by recursive subdivision of the nonnegative orthant. Section 4 derives the reduction from the gradient of the rational function.
3. [model.py](certificates/model.py) reads [profiles.json](certificates/profiles.json), constructs clamped wall polynomials, integrates exact moments and bounds the two omitted contributions. The first data row contains the three scales, then three rows each for the two wave profiles and the low profile. Every entry is an integer in millionths. The row order and phases are specified in Section 4.
4. [windows.py](certificates/windows.py) reconstructs the velocity stresses, both reflected subtractions and the 100 positive matrix tests of Section 5. The rows of [costs.csv](certificates/costs.csv) store symmetric matrices of order 114 in units of $1/(4\cdot10^{13})$. Each line has 6,555 integers, the lower triangle in row order. Cells run from −4 to 5. The low contribution at −5 is included at 5 by reflection, doubling the corresponding low stress. Within each cell the five subintervals run from left to right. Each subinterval gives the narrow-window form first and the wide-window form second. The two endpoint tests control the combined stress for every intermediate value of the local derivative. Section 7 proves the integer test, including the reserve for all rounding errors.
5. [spectrum.py](certificates/spectrum.py) reconstructs the signed frequency costs and eliminates the wall remainder with the Section 6 bound. The extra column for arbitrary flux at zero is checked separately. The verifier interpolates in the Bernstein basis over 30 closed intervals and subdivides where necessary. The degree bounds in Section 7 justify the interpolation. All coefficient matrices must pass. An extra rational evaluation tests the reconstruction on each interval.

The proof relies on correct execution of Python and FLINT integer and rational operations. The differential equation, the infinite-dimensional reduction, the lower bound on the observation count and the argument for spatially nondecaying data are mathematical arguments in the [paper source](manuscript/paper.tex). The numerical checks establish the finite inputs to those arguments.

## Optional PDF reproduction

```sh
.venv/bin/python -I -B replay.py --paper
```

After the checks this compiles the [vector figure](manuscript/figures/frequencies.tex) and [paper](manuscript/paper.tex) in a temporary directory and compares both PDFs byte for byte. It uses Tectonic 0.17.0 with cached TeX resources and `SOURCE_DATE_EPOCH=1797465600`. To populate a new cache, compile `frequencies.tex` in `manuscript/figures` and then `paper.tex` in `manuscript` in a separate working copy. Different fonts or TeX resources may alter the PDF bytes. The default mathematical replay has no TeX dependency.
