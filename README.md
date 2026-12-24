# EnKF_testing

Configurable 1D synthetic experiments for the stochastic and square-root
analysis schemes in [EnKF_analysis](https://github.com/geirev/EnKF_analysis).
The state and observation-error fields use
[EnKF_sampling](https://github.com/geirev/EnKF_sampling).

## Requirements and compilation

The code requires the **updated module version** of EnKF_analysis (including
`lib/m_analysis.F90` and its updated makefile), EnKF_sampling, GNU Fortran,
GNU make, BLAS, LAPACK and FFTW3. Python 3 is used only for the smoke tests.

On Ubuntu:

```bash
sudo apt install gfortran make libblas-dev liblapack-dev libfftw3-dev python3
```

Place the three projects alongside one another. The testing directory may
be called EnKF_testing_updated, EnKF_testing, or any other name.

```text
projects/
  EnKF_analysis/
  EnKF_sampling/
  EnKF_testing_updated/
```

From the testing project root:

```bash
make -j
make DEBUG=1 -j check
```

From `src/`, the same commands work. The executable is
`build/testEnKF` relative to the project root. `make` builds but does
not install; use `make install` if desired (default: `$HOME/bin`).
The compiler, library locations and build directory are configurable:

```bash
make -j ANALYSIS_DIR=/path/to/EnKF_analysis \
        SAMPLING_DIR=/path/to/EnKF_sampling BUILD=/path/to/build
make DEBUG=1 check
```

Relative overrides are interpreted from `src/`; absolute paths are
recommended. Both libraries are built automatically in separate subdirectories
of BUILD, checked for source updates on every make invocation, and linked
after the application objects. Switching DEBUG or compiler flags causes a
rebuild. `make clean` removes the project's generated build files and owned
library/module subdirectories, without removing files in the sibling repos.
This build uses double-precision default real (`-fdefault-real-8`); any
custom compiler flags must preserve a compatible real kind across both libraries
and the application. `LIBS`, `LIBDIR`, `LINKFLAGS`, `FFLAGS`, `CF90`,
`F90FLG`, `CPPFLAGS`, `BINDIR`, and `BUILD` may be overridden.

## Running the experiments

Use a separate run directory to keep output files from different experiments
distinct. They are replaced on each run in the same directory.

```bash
mkdir -p run/small
cd run/small
../../build/testEnKF ../../config/small.in
```

Or from the project root:

```bash
make run CONFIG=config/small.in
```

The latter writes into `run/` (override RUN_DIR with an absolute path).
With no filename the executable reads `infile.in` in the working directory
if present, otherwise uses the built-in large-experiment defaults.
The effective configuration is saved as `experiment_used.in`.

The supplied namelists:

| File | Purpose |
|---|---|
| `small.in` | Quick diagonal covariance example with all modes, plots, and no truncation |
| `gaussian.in` | Common correlated measurement-error covariance |
| `misspecified.in` | Same truth, observations and prior as gaussian.in; assume diagonal errors |
| `local.in` | Periodic distance localization and random rotation |
| `adaptive.in` | Correlation-threshold localization and multiplicative inflation |
| `default.in` | Original-size 1024-grid-point, 2000-member experiment |
| `performance.in` | Matched-covariance timing comparison; no Tecplot output |

For Monte Carlo experiments, repeat a namelist in separate directories with
different integer `seed` values. Each run holds the truth, observations,
prior and observation perturbations fixed across all requested algorithms.
Changing the assumed covariance does not regenerate the prior or observations.
The random rotation RNG state is restored before each algorithm, making
the results independent of the order of modes on a given compiler/library build.
Exact random streams are not guaranteed across different Fortran implementations.

### Namelist options

```fortran
&experiment
 nx=1024, nrens=2000, nrobs=50, ne=10
 nmodes=8, modes=10,11,12,13,21,22,23,0
 covmodel='gaussian', analysis_covmodel='same'
 obsvar=0.25, rd=40.0, rh=40.0, dx=1.0
 const=4.0, inivar=1.0
 truncation=0.99
 lsymsqrt=.true., lrandrot=.false.
 inflate=0, infmult=1.0
 local=0, robs=200.0, obstreshold=0.0
 seed=12345, batch_size=256
 ndump=100, write_tecplot=.true.
/
```

- `nx`, `nrens`, `nrobs`: number of grid points, ensemble members and direct
  observations; `nrobs<=nx`. Use an even nx for the sampling library's FFT grid.
- `ne`: total observation perturbations divided by nrens; the
  total is M=nrens*ne. The sample covariance uses M-1.
- `nmodes`, `modes`: number of distinct requested algorithms, followed by the
  actual list (up to eight, including integer 0 for mode 00).
- `covmodel`: true observation-error covariance, diagonal or gaussian.
  `analysis_covmodel`: assumed model; same, diagonal or gaussian.
- `obsvar`, `inivar`: nominal observation/forecast error variances;
  `rh`, `rd`: sampling correlation lengths with grid spacing `dx`.
- `truncation`: retained variance fraction in (0,1]; set 1 for algebraic
  equivalence tests. Mode 10 and mode 00 do not truncate the whitened system.
- `lsymsqrt` is retained for compatibility; the updated library always
  applies a symmetric square root. `lrandrot` controls mean-preserving rotation.
- `inflate`: 0 off, 1 multiplicative standard-deviation scale, 2 adaptive
  stochastic-reference scale, 3 deterministic reference mean-variance scale.
  `infmult` is the multiplier defined by the analysis library.
- `local`: 0 global; 1 distance cutoff on the periodic grid, using physical
  distance (grid separation times dx, strictly less than robs); 2 absolute
  correlation cutoff (strictly greater than obstreshold). The threshold is
  evaluated on the prior, never on partially updated state.
- `batch_size`: maximum number of Gaussian observation fields generated
  together. The final error samples are centered and normalized over all M
  members together, not separately per batch.
- `write_tecplot`: disable all Tecplot output for timing/Monte Carlo runs.
  `ndump`: maximum number of ensemble members written per case; 0 disables
  individual ensemble files while retaining solutions and observations.

The observed truth is generated independently conditional on the sampled
first guess, using the same nominal prior-error covariance as the ensemble.
The sampling library uses random Fourier phases and fixed spectral amplitudes;
the fields have the intended smooth periodic covariance approximately, but
are not exact multivariate Gaussian draws. In particular, do not interpret
a single realization as a calibration test. Sample normalization gives the
prescribed sample variance, but correlation estimates are finite-ensemble
estimates.

## Covariance conventions and analysis schemes

Write A for the state ensemble, N for its number of members, H for the
direct observation operator, S = HA - mean(HA), and d for the observations.
The unnormalized observation anomalies S, centered E and the innovation
d - mean(HA) are used by `m_analysis`. Stochastic innovations are
D = d + Ep - HA, with Ep the first N columns of E centered independently
of the entire M-member perturbation ensemble. All scaling is shared by the
state-observation anomalies, error perturbations and innovations.

| Mode | Update | Covariance used |
|---|---|---|
| 10 | Stochastic, exact whitened/diagonal solve | Prescribed diagonal for diagonal model; sampled diagonal only for Gaussian model (label 10_diag) |
| 11 | Stochastic, observation-space eigen solve | Prescribed diagonal or shared sampled Gaussian R |
| 12 | Stochastic, projected subspace | Shared sampled R |
| 13 | Stochastic, projected error-ensemble subspace | Shared centered E |
| 21 | Deterministic, observation-space square root | Prescribed diagonal or shared sampled Gaussian R |
| 22 | Deterministic, projected subspace | Shared sampled R |
| 23 | Deterministic, projected error-ensemble subspace | Shared centered E |
| 00 | Stochastic, covariance whitening then mode 10 | Shared sampled R |

For diagonal errors, the exact diagonal modes 10/11/21 use prescribed obsvar;
12/13/22/23/00 use the finite-sample covariance of the shared E, which in
general contains nonzero off-diagonal sampling errors. Thus not every pair
uses exactly the same numerical R. For Gaussian errors, the full and projected
schemes use the same sampled covariance, rather than independently generated
estimates. Mode 10_diag is intentionally only a diagonal approximation to
that R (with the common correlated stochastic perturbations); use the
misspecified experiment for consistently diagonal assumed error samples.
Mode 00 uses SVD whitening with all numerically resolved directions. When
R is singular, it is a projected solve, not the inverse of a full-rank R.

When the same covariance and retained subspace are used, 12/13 and 22/23
should agree. With diagonal R and no truncation, 10/11 should agree
memberwise and those stochastic means should agree with the 21 mean.
Full and projected inversion are not in general identical when truncation
is active or the covariance couples retained and discarded subspaces.
Do not expect exact stochastic and deterministic sample covariances to agree
for finite samples. The default truncation of 0.99 is intentional and can
also make mode 00 differ from mode 11.

For large N and small observation dimension, mode 11 can be substantially
faster than mode 10; each named mode is retained for transparent benchmarking,
rather than silently dispatching to a different solver.

Localization uses the same scaled innovation and selected covariance as the
corresponding global analysis. It builds dense R only for the modes and
selected rows requiring it (10/13/23/00 need no dense R in the wrapper).
Identical observation neighborhoods share one transformation, including its
inflation and rotation. The grouping uses a logical mask proportional to
nx*nrobs and a simple search; it is designed for this 1D experiment and may
need a different grouping data structure for much larger systems.
Random rotations share the library's serial cached rotation; the wrapper
does not support concurrent independent calls with rotation enabled.

## Output

- `diagnostics.csv`: posterior-mean RMSE relative to truth, RMS ensemble
  spread, change from prior mean (RMS), observation-space RMSE (unwhitened,
  in physical observation units), RMSE relative to prior RMSE, and
  measured CPU/wall time for the complete wrapper only.
- `residuals.csv`: pairwise RMS differences of posterior means and
  standard deviations (absolute and divided by prior RMS spread). The two
  absolute residual tables are also printed. Neither routine modifies
  variance arrays.
- `solutions.dat`: Tecplot block zones for mean and standard deviation;
  labels are generated from the actual requested cases.
- `observations.dat`: separate Tecplot observation zone.
- `ensemble_<case>.dat`: selected ensemble members, mean and **variance**.
- `experiment_used.in`: effective namelist.

No compiled binaries, generated module files, archives or experiment output
are distributed in this ZIP.

## Numerical tests

```bash
make DEBUG=1 -j check
```

The small deterministic fixture validates the Kalman gain, posterior mean
and full sample covariance, all mode pair comparisons with the appropriate
covariance, independent centering of stochastic innovations, E immutability,
global/local equivalence for every mode, empty local updates, adaptive
zero-variance guards, periodic distances, grouped local analysis against
independent active-observation solves, rotation invariants, inflation,
and batched sampling. The smoke tests run five namelists in isolated temporary
directories, check output case labels, finite diagnostics, exact prior spread,
and matched versus misspecified prior/observation invariance. Failures
produce nonzero exit status. The core library's own regression is still
available with `make -C ../EnKF_analysis/lib check` from this project's root.

## Migration from the uploaded source

The new driver replaces both original experiment loops with the explicit
mode list. Duplicate m_ensmean.F90 and m_ensvar.F90 are removed from the
application; the routines are imported from EnKF_analysis. mod_dimensions.F90
is replaced by the runtime m_config.F90, and m_getD.F90 is no longer needed
(vector indexing and PACK are used instead). Remove those obsolete files
from your existing checkout rather than leaving stale copies. The supplied
source.files and depends.file are maintained explicitly; there is no need to
run the old dependency generators. The testing wrapper is shared by its
driver and regression suite. The sibling repositories are not changed or
vendored; the testing-specific wrapper builds on the m_analysis interface,
including the whitening helper from the updated example.

### Verification of this revision

GNU Fortran 14.2: the deterministic suite passed 124 numerical assertions
and all five experiment smoke tests in both debug (bounds and floating-point
exception checks) and optimized builds. The optimized default-size experiment
completed all eight modes with 1024 grid points, 2000 ensemble members,
50 observations and 20000 observation-error samples. Its true/assumed
error covariance was Gaussian. Timings depend on the host and linked BLAS;
there is no fixed speedup claim. Other compilers and BLAS implementations
were not tested.
