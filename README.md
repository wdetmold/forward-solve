# luscherology forward solver

This branch contains the standalone `luscherology_spectrum` driver for
finite-volume two-particle spectra. It supports arbitrary integer boost
vectors, integer `(J,S,l)` channels through `l=6`, polynomial diagonal inverse
K-matrix elements, physical off-diagonal couplings, unequal masses, and all
finite-volume mixing induced between the selected partial waves.

The driver finds roots independently with eigenvalue flow plus Brent
refinement, determinant rescans, and singular-value minimization. Accepted
double-precision roots can then be refined with DDFUN double-double arithmetic.
MPFR preserves high-precision constants and output formatting without reducing
the refined values to `double`.

## Dependencies

- CMake 3.24 or newer
- C++11 compiler
- Fortran compiler, tested with `gfortran`
- BLAS and LAPACK
- MPFR and its `pkg-config` metadata

On Ubuntu, the corresponding development packages are typically provided by
`cmake`, `g++`, `gfortran`, `libopenblas-dev`, `liblapack-dev`, `libmpfr-dev`,
and `pkg-config`.

## Build and test

```bash
cmake -S . -B build -DCMAKE_BUILD_TYPE=Release
cmake --build build -j 16
ctest --test-dir build --output-on-failure
```

For the current MacPorts setup:

```bash
cmake -S . -B build -DCMAKE_BUILD_TYPE=Release \
  -DCMAKE_Fortran_COMPILER=/opt/local/bin/gfortran-mp-14
cmake --build build -j 16
```

The only executable produced is `build/luscherology_spectrum`.

## Phase-shift convention

Each diagonal channel is supplied as

```text
--channel J,S,l:c0,c1,...
```

and represents

```text
p^(2l+1) cot(delta_l) = c0 + c1 p^2 + c2 p^4 + ... .
```

Repeat `--channel` for every included partial wave. A direct physical
barrier-removed inverse K-matrix coupling between zero-based channel indices is

```text
--coupling i,j:c0,c1,...
Ktilde^-1_ij = c0 + c1 p^2 + ... .
```

Coupled channels must have equal `J` and parity. Odd and even partial waves can
still mix through finite-volume geometry when parity is absent in an unequal-
mass moving frame.

## Example

This spin-zero S+D example uses boost `(1,2,2)` and requests eleven levels:

```bash
./build/luscherology_spectrum \
  --boost 1 2 2 \
  --L 7.8 \
  --m1 1.3 \
  --m2 2.7 \
  --channel 0,0,0:-1.42857142857142857142857142857143,1.4,2.1 \
  --channel 2,0,2:0.0909090909090909090909090909090909,5.0 \
  --nlevels 11
```

The default run performs isolated DD refinement with four workers. Useful
controls include:

```text
--dp-only
--dd-workers N
--scan-points N
--rescan-points N
--u2-min VALUE
--u2-max VALUE
--zeta-abstol VALUE
--zeta-reltol VALUE
```

Run `./build/luscherology_spectrum --help` for the complete interface. Input
constants are retained as text for DD conversion, so provide all physically
known digits directly on the command line.

## Provenance

This solver started from the zeta-function, center-of-mass kinematics, and
matrix utilities in
[`cjmorningstar10/TwoHadronsInBox`](https://github.com/cjmorningstar10/TwoHadronsInBox).
Those components were adapted while developing the arbitrary-boost coupled
solver. The original work is described in:

> C. Morningstar et al., *Estimating the two-particle K-matrix for multiple
> partial waves and decay channels from finite-volume energies*, Nuclear
> Physics B **924** (2017) 477-507,
> [doi:10.1016/j.nuclphysb.2017.09.014](https://doi.org/10.1016/j.nuclphysb.2017.09.014).

The vendored DDFUN sources are by David H. Bailey. Their upstream README and
disclaimer are retained in `src/ddfun/`. The project is distributed under
GPL-3.0-or-later; see `LICENSE`.
