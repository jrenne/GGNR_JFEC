# Inference and simulation design

These notes document the calculations behind the supplied numerical results.
See [the main README](../README.md) for dependencies, execution examples, and
output-directory options, and [the output index](OUTPUTS.md) for paper items.

## Empirical Hessian and local uncertainty bands

`code/inference/hessian_sandwich.R` separately computes the negative Hessian
H and monthly score contributions. Both standard-error columns use the full
inverse of the positive-definite negative Hessian H. The White column uses the contemporaneous score outer
product; Hessian--HAC uses a Bartlett covariance of centered scores with 12
monthly lags. All matrices use sum normalization: V = H^-1 S H^-T, without
an additional factor of sample size. The full transformation Jacobian maps
30 free coordinates to 34 reported economic quantities, including innovation
scales determined by the four fixed empirical moment targets.

For numerical derivatives, the current nominal-rate formula is kept unchanged
at the evaluation point: below zero it stays zero, while above zero it follows
the perturbed shadow rate. All states and prices are recomputed. Optimization
retains the original max specification. The negative Hessian is evaluated in a
nonsingular linear rescaling of the 30 free coordinates and transformed back
by the full chain rule. It is positive definite at the supplied estimate. No
eigenvalues are clipped or directions removed. The default balanced-coordinate
step is 0.001, with an automatic check at half that step; override
`GGNR_HESSIAN_STEP` and `GGNR_INFERENCE_DIR` for a separate calculation.

The two calibrated measurement-error quantities are also tabulated, with zero
conditional variance: additional CPI measurement error is zero and PTR SD is
0.20 annualized percentage point. Four empirical moment targets determine the
two unconditional means and the innovation scales of m and u. Their estimation
uncertainty and uncertainty about the calibrations are not included in these
conditional standard errors. The full Jacobian retains the dependence of the
moment-derived scales on every free parameter.

State and premium bands use nonlinear propagation of the full Hessian--HAC
covariance. Five independently seeded batches provide 5,000 admissible joint
Gaussian parameter draws in the estimation coordinates. Each draw reruns the
original nonlinear IEKF, draws the full state from its conditional Gaussian
filtering distribution at each date, and recomputes prices and premia.
The pointwise 68% and 90% bands are empirical quantiles; the solid curve is
the unchanged plug-in estimate and is not a simulated median. Every filter
starts from its stationary state distribution; early states therefore have
a shorter observation history than later states.

The distribution is restricted to the model's admissible domain: covariance
stationarity and positive innovation variances consistent with the four fixed
moment targets. Rejected proposals and their reasons are recorded. Numerical
errors other than these explicit domain violations stop the calculation.
The Gaussian parameter covariance is not diagonalized by deleting directions:
all positive eigenvalues and all cross-covariances are retained. Only tiny
floating-point negative zeros in conditional *state* covariances are removed.

The complete simulation is implemented in `code/inference/nonlinear_uncertainty.R`.
The default build uses its compact archive and replays three stored draws
independently in `code/validation/uncertainty_alignment.R`. Fresh generation
records batch-based Monte Carlo precision as well as admissibility counts.
The calculation preserves the empirical estimate and parameter standard errors;
it is not a bootstrap or a nominal finite-sample coverage guarantee.

## Small-model parameter-coverage experiment

Two independent AR(1) factors have persistences 0.995698 and 0.983372 and
innovation scales 0.174020 and 0.055077 annualized percentage point, calibrated
to the empirical estimate. Each sample contains 415 months. Means are known,
and physical and risk-neutral dynamics coincide. The five estimated
coordinates are two logit persistences and the logs of two innovation scales
and a common observation-error scale. Observations are nominal and real
yields at 12 and 60 months and inflation. Relative observation-error scales
are fixed: generating SDs are 0.02056 pp for nominal yields, 0.10 pp for real
yields, and 3.2558 pp for inflation. The last quantity represents the omitted
transitory inflation components in this small model; it is not an additional
CPI measurement error in the empirical model.

There are 500 reference samples targeting a 15% stationary probability of a
negative shadow rate and 500 sensitivity samples targeting 50%, changing only
the real-rate mean. The inflation mean is 2%. Realized lower-bound frequencies
are 13.8% and 48.7%. All five parameters are re-estimated. Nominal 95% Wald
intervals use the local Hessian--HAC sandwich, central differences of 0.0002
in log/logit coordinates, and 12 Bartlett lags. Reference coverage ranges
from 91.0% to 93.2%. No bias correction is applied or replication discarded.

A second version of each reference sample uses numerical bond prices while
retaining its states, observation errors, and initial parameter perturbation.
Both versions are estimated using the analytical pricing formula. Numerical
prices use a deterministic Feynman--Kac recursion on a 961-by-961 stationary
state grid, 160-point Gaussian quadrature and cubic interpolation. The current
short-rate kink is handled analytically in interpolation. The grid refinement
check (641/96 versus 961/160) changes yields by at most 0.0005 bp over 10,000
sampled states. Independent antithetic simulation at the boundary confirms
the timing and price calculation. The grid and code are supplied.

For reproducibility, seed 20310100 plus the replication number generates
states, observation noise and a Gaussian initial-parameter perturbation.
The BFGS initial fit uses 300 iterations, tolerance 1e-9 and an evaluation
limit of 2,400. Invalid intervals trigger Nelder--Mead then BFGS refinement
(4,000 iterations, tolerance 1e-12, derivative step 1e-5, limit 20,000), for
both matched price versions. A BFGS cross-start check then starts each price
version from its counterpart's estimate (700 iterations, limit 6,000); the
higher-ZLB version uses its own estimate. Invalid fits receive the same final
refinement. Only objective improvements are retained. All 1,500 published
fits have optimizer code zero, positive local negative Hessians and valid
intervals. Each fit has five rows in `replications.csv`; summaries retain
the complete denominators. A checkpoint makes fresh calculations resumable.

## Filtering versus parameter coverage

The six-state filtering exercise uses 200 samples of 415 months with the
empirical observation-availability masks. Parameters are known. It compares
EKF, IEKF and UKF errors against simulated latent states. The separate
parameter experiment estimates five coordinates in a two-factor model.
Its paired price-generation comparison measures the effect of the analytical
pricing approximation in that model.

## Omitting 2020

All observations in calendar 2020 are treated as missing, including the short
rate used for moment targets; state transitions continue through the gap.
The four empirical moment targets are recalculated and all 30 free parameters
are re-estimated, retaining the baseline specification and PTR calibration.
The supplied estimate is `estimates/omit_2020.rds`. The default build evaluates
it on the masked data and redraws the comparison. It does not substitute
baseline parameters. `estimate_robustness.R` provides optional re-estimation
into a separate directory. Optimization uses the original piecewise criterion;
a local refinement can follow its natural lower-bound boundaries without
adding economic restrictions. The supplied robustness point satisfies the
local tangential score check; its local negative Hessian is positive definite.
These are local numerical checks, not a claim of global optimality.
