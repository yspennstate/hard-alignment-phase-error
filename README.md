# A half-step phase error of the hard-alignment estimator in multireference alignment

Yitzchak Shmalo

DOI: [10.5281/zenodo.24449509](https://doi.org/10.5281/zenodo.24449509) (all versions); version 1.0: [10.5281/zenodo.24449510](https://doi.org/10.5281/zenodo.24449510)

In multireference alignment one observes noisy copies of a signal in R^d, each cyclically shifted by an unknown random
amount. The quasi maximum likelihood estimator aligns the observations jointly and averages them. Its power spectrum
is biased, and Bandeira asked whether its Fourier phases are consistent once the power spectrum is corrected. They
are not. For d equal to 6, 7, 10 or 11 and the truth a unit sinusoid of frequency one, at every sufficiently large
fixed noise level the phase of the first Fourier coefficient of the estimate converges to the set of midpoints between
consecutive shifts of the true phase. With the true Fourier magnitudes restored, its distance to the nearest shift of
the truth converges to 2 sin(pi/(2d)). The same failure holds on an open set of signals whose nonconstant Fourier
coefficients are all nonzero. The deciding sign is that of an explicit Gaussian integral, enclosed in rigorous bounds
for every d from 3 to 11.

- `main.tex`, `main.pdf`: the paper.
- `certify.py`: the interval certificate for the integral I_d, d = 3, ..., 11 (Python standard library only).
  Run with `python certify.py`; its output is `certificate.txt`.
- `check_coefficients.py`: a floating-point recomputation of I_d by a Cauchy contour sum and Gauss-Legendre
  quadrature (needs `mpmath` and `numpy`).
- `check_quadrature.py`: direct numerical integration of the expectation in the paper (needs `mpmath`).

See `CREDITS.md` for the work this paper builds on.
