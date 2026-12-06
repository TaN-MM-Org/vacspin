# Changelog

Every physical claim added in any release is pinned by a test against
an exact result, a published measurement, or two independent code
paths; the release notes on GitHub carry the full anchor lists.

## 0.12.0 (2026-12-06)

### Added

- `exact_emission` (`vacspin.cqed`) and `CavityInterface.exact()`: where
  one excitation of the emitter goes at any coupling, from the exact
  one-excitation equations of the emitter, the cavity and the
  spin-flip line (NumPy only): the cavity share, the cyclicity, the
  mean emission time, the share within a window and the emission
  profile, with `eta_exact`. It works where the bad-cavity budget
  refuses (strong coupling), and agrees with it where the budget holds.
- Example 12.

### Changed

- The test extras include SciPy, so the comparison with a direct
  integration runs in continuous integration (the package itself still
  needs NumPy only).

## 0.11.1 (2026-12-03)

Documentation only: no code, results or printed output changed.

### Changed

- The README is now a short overview: what the package does, how to
  install it, a first example and where to read on. The rest moved
  into `docs/`, with the same text apart from the wording changes
  below: `examples.md` and `tutorials.md` (the examples keep their
  numbers), `guide.md` (the words used, units and conventions),
  `reference.md` (every function), `checks.md` (how the results are
  checked, and the corrections of earlier versions) and `limits.md`
  (when the package refuses an input, and what it does not do). The
  "What changed" summaries left the README; the full notes stay in
  this file. `docs/` ships in the source distribution, and the tests
  that compare printed output with the documentation now read the
  README and `docs/` together.
- Plainer wording: the double hyphen used as a dash is replaced by a
  colon, a comma or parentheses, and units use American spelling.
- The README introduction no longer tags questions with the version
  that added them, and says in words what the Purcell factor is.

## 0.11.0 (2026-11-25)

The readout as a full jump process with spin relaxation, spin
relaxation in the four-level model, lifetime fits with a measured
instrument response, and two input fixes. Every result of 0.10.0 is
unchanged, and no number printed in the README or the tutorials
changes.

### Added

- `fidelity(..., repeated_flips=True)`: the spin as a two-state jump
  process for the whole window. While bright it gives counts at eta R
  and turns dark at R / (Lambda + 1); while dark it gives leak counts
  at eta leak R and turns bright at leak R Lambda / (Lambda + 1), any
  number of times. This removes the two shortcuts of the default model
  (a bright spin that has turned dark stays dark and gives no leak
  counts; a dark spin turns bright at most once and keeps its leak
  counts). The distributions come from the generating function of the
  jump process, 2 x 2 and in closed form, inverted by a discrete
  Fourier transform over a count range set by a Chernoff bound on that
  generating function (less than 1e-10 left beyond it, so the fidelity
  is within 1e-9 as before); the means are closed forms. A window whose
  mean count is near 10^4 or more is refused (the bound needs room for
  about 27 times the mean of a bright record that ends in a flip, and
  the range stops at 2^18), where the default model still works. The
  default (False) is unchanged. For example 3's confocal readout with
  leak = 1e-4 the default gives 0.722 and the jump model 0.752; a
  simulation of the jump process lands 1.1 standard errors from 0.752
  and 40 from 0.722.
- `fidelity(..., t1_s=...)` (with `repeated_flips=True`): ground-state
  spin relaxation, 1 / (2 T1) in each direction. The driven bright spin
  is in its ground state only for the share 1 - s / (2 (1 + s)) of the
  time, so its relaxation rate is scaled by that share, which makes the
  model agree with the four-level model. Equal rates hold well above
  h f_q / k_B (0.18 K for a 3.7 GHz qubit).
- `optimal_window`, `required_window` and `required_efficiency` take
  `repeated_flips` and `t1_s` and pass them to `fidelity`. With T1 the
  fidelity has a peak even without background or leak.
- `four_level_counts(..., t1_s=...)` and `fidelity_four_level(...,
  t1_s=...)`: relaxation jumps |dn> <-> |up> at 1 / (2 T1) each way,
  which emit no photon. Without `t1_s` every result is bit for bit the
  same.
- `fit_lifetime_histogram(..., irf=...)`: fits the decay convolved with
  a measured instrument response on the same (equal) bins. The response
  is taken as constant within each bin, and the expected counts are
  then exact: the share of a decay started evenly over one bin that
  falls in bin j is 1 - phi(y) for j = 0 and
  phi(y) (1 - e^-y) e^(-(j - 1) y) after, with y = w / tau and
  phi(y) = (1 - e^-y) / y. `amplitude` is then the total number of
  decay counts. A time offset between response and decay is not
  fitted.
- README example 10 (the jump model and T1 on the confocal readout)
  and example 11 (a lifetime fitted with and without the response).

### Changed

- Documentation: the plain lifetime fit is not biased by decay left
  over from earlier pulses as long as the fitted bins lie within one
  pulse period: that leftover has the same exponential shape and only
  adds A e^(-T / tau) / (1 - e^(-T / tau)) to `amplitude`. 0.10.0 listed
  it as not modeled. Test: `test_leftover_decay_from_earlier_pulses`.
- README: the intro, examples 10 and 11, the package overview, the
  refusals, the checks, a 0.11.0 correction note and "Limits" (the size
  of the default model's shortcuts, T1 now an input, the lifetime fit
  with a response); the test count (now 240; 0.10.0 had 199).

### Fixed

- `field_on_circle` returned [nan, 0, nan] for a NaN angle and, for a
  negative size, the field pointing the other way. It now refuses a
  non-finite angle and a negative or non-finite size, as
  `field_from_axis` does. Test:
  `test_field_on_circle_refuses_bad_inputs`.
- A field that is not three numbers stopped with NumPy's matmul error
  (two or four components) or a `TypeError` (a 3 x 3 array) in
  `solve`, `qubit_frequency`, `cyclicity`, `transition_table`, `c_line`
  and `rabi_rate` (static and drive field). It is now a `ValueError`
  that names the expected vector; a (3, 1) column still works and gives
  the same result. Test: `test_field_must_hold_three_numbers`.

### Not included

- The jump model in `fit_readout_histograms`. A likelihood needs every
  probability to keep its relative accuracy far in the tails, and the
  Fourier inversion gives only absolute accuracy (about 1e-16). The fit
  keeps the default model, which is the same for its default leak = 0.
- Unequal relaxation rates (spin relaxation at temperatures near or
  below h f_q / k_B, where it mostly goes one way), and the coherence
  time T2: no model here uses them.
- A fitted time offset between the instrument response and the decay,
  and the noise of a measured response in the error bars.
- Pile-up corrections in lifetime fits, charge-state jumps in the
  four-level model, the strong-coupling regime, emission budgets for
  SiV- and GeV-, and a PbV- parameter set: each needs a model or a
  source this release does not have.

### Checks (tests)

- `tests/test_jump_model.py` (32 tests). Jump model: without leak it
  equals the default model's separate closed form (1e-13; measured
  1.4e-15); with equal count rates in both states (leak = 1) it is
  Poisson, with and without T1 (1e-13; measured 1.1e-15); the closed-form
  means equal an RK4 integration of the rate equations (1e-9; measured
  1.2e-14); the distributions equal an RK4 integration of the
  photon-number-resolved rate equations (1e-9; measured 6e-14); a
  simulation of 400 000 shots per state matches the fidelity and the
  means within 5 standard errors (measured 1.8) in three cases; with T1
  `optimal_window` finds the peak of a 400-point scan; the search
  functions reach their targets. Four-level model with T1: an RK4
  integration of its master equation with relaxation jumps (1e-7;
  measured 8e-15), and the two-state jump model for a cyclicity-40 line
  with T1 = 2 us (bright mean 1e-3, dark mean 1e-2 at 1 us and 2e-3
  after; measured 5e-4, 6e-3, 1.1e-3, 2.6e-4). The count range: the
  real generating function behind its Chernoff bound against a separate
  matrix exponential (1e-12; measured 5e-15); with four times the range,
  less than 1e-10 lies beyond it (measured 8e-13) in six cases; a 1 ms
  window with about 9600 counts equals the default model without leak
  (1e-12; measured 1.3e-16).
- `tests/test_lifetime_irf.py` (7 tests): the response kernel against
  brute-force averaging over 200000 start times (1e-10; measured 8e-16
  to 5e-12) and its slope against central differences (measured 1e-10);
  a one-bin response equals the plain fit from the next bin (1e-9;
  measured 1e-13); the exact expected histogram returns lifetime,
  amplitude and background (1e-7; measured 2e-11, 9e-12, 4e-10); a
  smooth Gaussian response, from the closed-form distribution of a
  Gaussian start plus an exponential delay, costs 3e-5 of the lifetime
  (allowed 1e-3); 200 simulated experiments give pull mean -0.08 and
  spread 0.96; decay left over from 60 earlier pulses leaves the
  lifetime unchanged (1e-8; measured 9e-12).
- `tests/test_fixes_0_11_0.py` (2 tests): the two fixes above; both
  fail with 0.10.0.

## 0.10.0 (2026-11-10)

Failed spin preparations in the readout calibration, the D line in the
cavity budget measured from two lifetimes, and five small fixes. No
result changes by more than 3 parts in 10^7, and no number printed in
the README or the tutorials changes.

### Added

- `fit_readout_histograms(..., prep_error_bright=..., prep_error_dark=...)`
  and the names `"prep_error_bright"` and `"prep_error_dark"` in
  `vary`: the share of the bright histogram's shots in which the spin
  started dark, and of the dark histogram's shots in which it started
  bright. The histograms are fitted with (1 - e_b) P_bright + e_b P_dark
  and (1 - e_d) P_dark + e_d P_bright. Each share must lie in [0, 0.5);
  a varied one left at None starts from a scan of its histogram's
  likelihood; a fit whose share runs to 0 is refused with the advice to
  hold it at 0. `ReadoutFit.f0` (a new property) is
  1 - e_b - e_d, the `f0` that turns the readout's own fidelity into
  the measured one. Left out, nothing is modeled and `values` keeps its
  three keys, as before. Tests (tests/test_preparation_error.py): in
  the well-separated limit the closed-form binomial and Poisson
  maximum-likelihood estimates and error bars (derived in the test) to
  1e-7 and 1e-6; the exact expected histograms (1e12 shots, from the
  distributions of `vacspin.readout`) return all five parameters to
  1e-6 in two cases, one with leak; over 150 simulated experiments the
  pulls have means within 0.25 and spreads within 15 % of 1, and 95 %
  of p-values exceed 0.01; 20 % failed preparations are found within 3
  error bars (p > 0.01, against p < 1e-6 without the share); the
  fidelity of the mixed distributions, maximized over thresholds in
  the test, equals `fidelity(..., f0=1 - e_b - e_d)` to 1e-12 in three
  cases; the error bar of `f0` equals its closed form to 1e-8.
- `purcell_from_lifetimes(..., delta_partner_hz=..., include_d_line=True)`:
  the exact inverse of `CavityInterface(..., include_d_line=True)`.
  The shortening is split between the C line and the D line,
  F_C = 1 + (zeta - 1) / (a + b L) with b = eta_q eta_DW (1 - eta_BR) and
  L = 1 / (1 + (2 delta / kappa)^2); the cooperativity and `g_hz` are
  those of the C line, and `f_partner` (F_D) is added. The error bar of
  `kappa_hz` reaches F_C through L. At the revised study's design point
  the default inverse gives F_C = 28.78 and this one 28.00 (the
  design). Tests (tests/test_purcell_d_line.py): the forward budget's
  zeta, cooperativity, beta, F_C, g_hz and F_D to 1e-12 at Q_L = 300,
  870 and 3000; the covariance against central finite differences to
  1e-6; the error bars against 400000 sampled inputs within 2 %.
- README example 9 (failed preparations: 7.6 +/- 0.7 % and
  2.7 +/- 0.3 % found for 8 % and 3 % simulated; fidelity at 50 us
  0.906 for the readout, 0.864 as measured) and a continuation of
  example 8 (F_C from the two lifetimes, with and without the D line).

### Fixed

- `xi_pol_overlap()` defaulted to the rounded angle 54.7356 degrees and
  returned 0.666666497 instead of the documented 2/3. The default is
  now arccos(1/sqrt 3) to full precision, and the overlap 2/3 to
  round-off. Budgets built on the default move by less than 3 parts in
  10^7; README example 2: F_C 19.2918796 before, 19.2918842 after; eta
  0.61431583 before, 0.61431586 after; fidelity in 50 ns 0.999637702
  both (difference 1.3e-11). Test:
  `test_xi_pol_overlap_default_is_two_thirds`.
- `poisson_pmf` and `geometric_pmf` took any `kmax`: -1 gave an empty
  array, 2.9 was cut to 2 (three values), and infinity raised
  `OverflowError`. They now refuse a `kmax` that is not a whole number
  of at least 0 with a `ValueError` (10.0 and NumPy integers work as
  before). Test: `test_pmf_kmax_must_be_a_whole_number`.
- `design_fields` cut a fractional `n_pick` down (2.9 picked 2
  points); it now refuses it. Test:
  `test_design_fields_refuses_a_fractional_n_pick`.
- `fit_readout_histograms` with a dark histogram that has counts while
  the background is held at 0 refused with a message that blamed the
  starting values ("start closer"), and printed a model mean equal to
  the measured one (5.021 and 5.021 in the test case). The message now
  names the dark histogram and the background. Test:
  `test_dark_counts_with_the_background_held_at_zero_are_named`.
- `fit_spin_parameters` at a `strain_scale` other than 1 returns the
  unscaled strain, so the fitted set reproduces the data only at that
  scale, but its `reference` left the scale out. It now records it
  (for example `strain_scale=1.3`); at 1 the reference is unchanged.
  Test: `test_spin_fit_reference_records_the_strain_scale`.

### Changed

- The `polarization_rate` docstring states that `delta_over_gamma` is
  the angular detuning over the decay rate (equivalently, the detuning
  in Hz over the linewidth gamma / (2 pi) in Hz).
- README: example 9 and the example 8 continuation, the new checks, the
  refusals, the corrections above and an updated "Limits" (failed
  preparations can be fitted; the D-line inverse); the test count (now
  199; 0.9.0 had 177).
- CI: the test workflow runs on `ubuntu-24.04` instead of
  `ubuntu-latest`, which no longer offers Python 3.9.

## 0.9.0 (2026-10-22)

The four-level readout of the revised source study, and its D-line
term in the cavity budget. With both, the package reproduces the
study's 98.8 % single-shot fidelity in 100 ns. Every result of 0.8.1
is unchanged.

### Added

- `vacspin.fourlevel` (exported at top level): `c_line(params, b_lab)`
  and `CLine` give the four C-line transitions (A1, B2, A2, B1) at a
  field and strain: dipole strengths, qubit frequency, excited
  splitting, the A1-B2 detuning, both cyclicities and the C-D spacing.
  `four_level_counts` gives the exact detected-count distributions of
  the bright and the dark spin from the four-level master equation of
  the study (full counting statistics: the generating function on the
  unit circle, inverted by a discrete Fourier transform; the count
  range is set by a Chernoff bound so that wrap-around stays below
  1e-12). It includes the dark spin's own line B2, which gives counts
  without switching the spin on, every spin flip, and optional extra
  homogeneous width, quasi-static spectral diffusion (averaged before
  the threshold on a grid refined until no probability changes by more
  than 1e-7), laser detuning and background.
  `fidelity_four_level` gives the fidelity at the best or a given
  threshold, with both error probabilities and a preparation factor.
  Tests (tests/test_fourlevel.py): the mean bright count equals the
  integral of Torrey's closed-form excited population (to 1e-8, three
  drive strengths and the critically damped s = 1/8); the
  spectral-diffusion average equals a dense average over 241 laser
  detunings (to 2e-7 at 1 GHz FWHM, where 9 Gauss-Hermite points are
  off by more than 1e-4); a detuned dark spin emits at the Lorentzian rate
  (to 1e-3); a dark spin without light gives the Poisson background
  (to 1e-12); a time integration of the photon-number-resolved master
  equation, written separately in the test, gives the same
  distributions (to 1e-7); the two-state model agrees where it applies
  (0.2 % at 1 us, 0.1 % at 3 us, 1e-4 once the spin has flipped); the
  study's own code (commit c83302e, with its separate Hamiltonian)
  gives the same C line (to 1e-9) and fidelities (0.98823431 at
  100 ns and 0.99012995 at 508 ns, to 1e-10; extra width and
  background to 1e-9; spectral diffusion to 1e-5, the difference of the
  study code's 9-point Gauss-Hermite average); and the paper's printed
  results: 98.8 % in 100 ns, 99.0 % at 508 ns, and its confocal check
  (83.3 % with 3.8 bright and 0.22 dark counts at eta = 0.2 %, 89.8 %
  at 0.4 %).
- `CavityInterface(..., include_d_line=True)`: the partner line of
  `delta_partner_hz` is the D line, and its cavity-added emission
  `eta_q eta_DW (1 - eta_BR) (F_D - 1)` (`d_term`, also in `summary()`)
  enters `zeta`, `gamma_cav`, `beta = (zeta - 1) / zeta` and `eta`, as
  in the study's Eq. 1. The same term enters the spin-flip channel, so
  the broad cavity keeps the bare cyclicity. Tests: Eq. 1 to 1e-14;
  the study code's `zeta = 10.500891`, `beta = 0.904770`,
  `eta = 0.319508` within 2e-5; with the default (False) every budget
  number equals what the released 0.8.1 printed for eight stored cases,
  exactly (a comparison of 564 random designs, run once outside the
  test suite, also found every number equal).
- `field_from_axis(params, b_mag_t, misalign_deg, azimuth_deg=0.0)`: a
  field at a given angle from the center's symmetry axis; azimuth 270
  degrees is the study's misalignment plane.
- README example 8: the study's design point from the spin model to
  the four-level readout (0.9882 in 100 ns), and why the two-state
  model must not be fed the B2 light (0.5327).

### Changed

- README: "Limits" now says when to use the four-level model and the
  D-line term instead of naming them as missing; "How the results are
  checked" lists the new checks; the test count is updated (0.8.1
  still said 147; there are now 177).

## 0.8.1 (2026-10-22)

The source study was revised. This release cites the revised
manuscript and checks the package against it. No code changed; every
result is the same as in 0.8.0.

### Added

- `tests/test_revised_study.py`: the package against the numbers
  printed in the revised manuscript (Mahim, Rahman and Mohsin, "Fast
  single-shot readout of tin-vacancy spins with an overcoupled diamond
  nanocavity on thin-film lithium niobate", submitted to Optics
  Express, 2026; data doi:10.5281/zenodo.23507013). At 112 mT, 9
  degrees from the spin axis, for four azimuths: qubit frequency 3.684
  GHz (paper: 3.68), excited splitting 4.412 GHz (paper: 4.40), A1-B2
  detuning 0.7285 GHz (paper: 0.73), cyclicity 2180 (paper: 2180);
  0.501 GHz detuning at 77 mT (paper: 500 MHz). The Q_L = 870 cavity
  at the paper's F_C = 28 (the paper's F_C = 1 + F_cav xi_pol xi_pos
  with F_cav = 81 is F_max = 82 in vacspin's form): F_D = 3.36 (paper:
  3.4), g = 6.74 GHz (paper: 6.8), g / kappa = 0.0121 (paper: 0.012),
  the bare cyclicity kept to 0.1 %, and a detected-photon efficiency
  of 0.319 (paper: 32 %). The paper's Eq. 1, evaluated in the test,
  gives its 10.5 times faster decay (0.43 ns) and beta = 91 %;
  vacspin's zeta (10.23) is smaller by exactly the D-line term it
  leaves out, and its beta (0.902) is lower as a result.

### Changed

- README, CITATION.cff (new `references` entry) and the docstrings of
  `vacspin`, `vacspin.cavity` and `fidelity` cite the revised
  manuscript and its data DOI. The Q_L = 500 design point (F_C about
  19, efficiency about 65 %, fidelity 98.5 %) is now named as that of
  the study's original submission; `tests/test_integration.py` keeps it
  as a regression test of the whole chain.
- README "Limits" names two differences from the revised study: the
  cavity-enhanced emission of the D line is not added to `zeta`,
  `beta` and `eta`, and the model has no input for light the dark spin
  scatters through its own line B2 (a `leak` excitation switches the
  dark spin on with probability Lambda / (Lambda + 1)), so the revised
  study's four-level readout fidelity (98.8 % in 0.1 us) is not
  reproduced. The `leak` docstring of `fidelity`
  says the same.

## 0.8.0 (2026-10-18)

Lifetime histograms and the cavity budget they measure, the readout
errors of each spin state at the threshold you use, a refusal for
fields too weak to split the qubit, a faster readout loop, and a third
worked tutorial.

### Added

- `fit_lifetime_histogram(counts, bin_edges_s, background, t_start,
  tau_start)` and `LifetimeFit` (`vacspin.lab`, exported at top
  level): the excited-state lifetime from a time-resolved photon
  histogram (time-correlated single photon counting), one exponential
  plus a constant background, by Poisson maximum likelihood (Fisher
  scoring with a line search), with large-sample error bars and a
  Pearson goodness of fit. `t_start` fits only the bins after the
  excitation pulse and the timing response. It refuses malformed
  counts or edges, fewer than 10 counts or too few bins, a background
  that ends at zero, a lifetime that runs outside 1e-3 of the narrowest
  bin to 1000 times the window, an amplitude that runs to zero, an
  error bar above a quarter of the lifetime or amplitude, and
  non-convergence. Tests: the closed-form maximum likelihood lifetime
  of a background-free histogram, w / ln(1 + 1 / k_mean) (the bin index
  is geometric; derived in the test), to 1e-9 relative, and its error
  bar tau^2 (1 - p) / (w sqrt(N p)) to 1e-6; the exact expected
  histogram (scaled to 1e12 counts) returns the truth to 1e-8; the
  score equations hold at the fit; over 200 simulated experiments the
  pulls have a mean within 0.25 and a spread within 15 % of 1; two
  lifetimes fitted as one give p < 1e-6.
- `purcell_from_lifetimes(tau_ref_s, tau_cav_s, ...)`
  (`vacspin.cavity`, exported): the inverse of `CavityInterface` for
  two measured lifetimes (cavity tuned away, cavity on resonance):
  zeta = tau_ref / tau_cav, C = zeta - 1, beta = C / (1 + C); with an
  `EmissionBudget` also F_C = 1 + C / a, and with `kappa_hz` also
  g = (1/2) sqrt(C kappa / (2 pi tau_ref)), each with first-order error
  bars and the covariance. Accepts numbers with error bars or two
  `LifetimeFit` results. Refuses a cavity lifetime that is not shorter
  than the reference, bad inputs, and a cooperativity known to worse
  than a quarter of its value. Tests: given the lifetimes of a
  `CavityInterface` design it returns that design's zeta, C, beta, F_C
  and g_hz to 1e-12 relative (Q = 50, 500, 5000); error bars exact
  where linear, and within 2 % of 400000 sampled inputs otherwise.
- `fidelity(..., threshold=N)`: the fidelity at a given whole-number
  threshold instead of the best one, and two new keys in every result,
  `error_bright` (a bright shot gives fewer than N counts) and
  `error_dark` (a dark shot gives N or more), from the count model
  without `f0`. Existing keys and values are unchanged. Tests: Poisson
  distribution function and complement (from `lgamma`) to 1e-9, the
  geometric 1 - p^N to 1e-10, the threshold-1 closed form
  e^(-N tau) P0 to 1e-12 relative, and a scan of 39 fixed thresholds
  peaks at the best threshold.
- `propagate_uncertainty` also takes a `LifetimeFit` (keys `tau_s`,
  `amplitude`, `background_rate`). Tests: own error bar (1e-9
  relative), the decay rate 1/tau (1e-6), A C A^T (1e-8).

### Fixed

- `cyclicity` and `rabi_rate` returned numbers set by round-off at a
  field too weak to split the qubit pair. At zero field each Kramers
  pair is exactly degenerate, so its two states are any orthonormal
  pair; at 1e-15 T the splitting is below the eigensolver's round-off,
  and at 1e-12 T only about 100 times above it. Example, SnV- set at
  53 degrees (weak-field limit from degenerate perturbation theory:
  cyclicity 7.85, Rabi rate 5.93 MHz for a 0.6 mT drive along lab x):
  before, the cyclicity was infinite at zero field, 1.1e34 at 1e-15 T
  and 9.06 at 1e-12 T, and the Rabi rate 2.5 MHz at 1e-15 T; after, a
  `ValueError` that says the field does not resolve the pair. The
  refusal applies when the pair (the qubit pair, and for `cyclicity`
  also the excited pair it uses) is split by less than 1e-8 of the
  largest energy of its manifold, where the eigenvector round-off eps
  E_max / d would exceed about 2e-8; for the SnV- set that is below a
  few microtesla (at most 6 uT in the lab x-z plane). SiV- and GeV-
  without strain also refuse a field perpendicular to their axis,
  where the qubit stays degenerate at any strength. Results at fields
  that split the pairs are unchanged. Tests:
  `test_unresolved_doublet_is_refused`,
  `test_weak_field_values_equal_degenerate_perturbation_theory` (30
  uT, 12 directions, 1e-5 relative) and
  `test_threshold_matches_its_definition`.

### Changed

- Packaging: a `MANIFEST.in` adds `examples/`, `CHANGELOG.md`,
  `CITATION.cff` and `CONTRIBUTING.md` to the source distribution, so
  the tutorial tests run from an unpacked sdist instead of being
  skipped. No new dependency.
- Type hints on `fidelity`, `cyclicity` and the new functions.
- Documentation: README sections for the new tools, their checks,
  refusals and limits; a 0.8.0 correction note; the intro and Contents
  list the new questions and the third tutorial. README examples 1 to 7
  print the same numbers as in 0.7.0, and the two earlier tutorials
  the same output. Test count 147 (122 before).

### Performance

- The bright-count recurrence inside `fidelity` (`_bright_pmf`) runs
  on Python floats instead of NumPy scalars: the same IEEE double
  operations in the same order. The test holds it to the 0.7.0 loop,
  kept in the test, for 200 random cases within 1e-12 of the largest
  value (`test_bright_pmf_equals_the_0_7_0_loop`). Measured CPU time,
  median of 5 runs (3 for `optimal_window`), same machine, Python
  3.13, NumPy 2.5.3: the recurrence at 100 / 1000 / 10000 counts 0.117
  / 0.950 / 7.63 ms -> 0.050 / 0.379 / 2.41 ms (2.3x / 2.5x / 3.2x);
  `fidelity` of the cavity design point with a 10 us window 17.9 ms ->
  11.6 ms (1.5x); `optimal_window` of the same readout with the
  default range up to 10 ms 3.45 s -> 2.41 s (1.4x). Readouts with few
  counts (the confocal 50 us case, 0.21 ms) are not faster.

### Tutorials

- `examples/tutorial_lifetime_to_readout.py`: from two simulated
  lifetime histograms (cavity tuned away and on resonance, fixed seed)
  to both lifetimes, the measured lifetime shortening, cooperativity,
  beta, Purcell factor and coupling rate against the Q_L = 500 design,
  the best readout window, the fidelity with its error bar from the
  two fits, and the errors of each spin state at the best threshold
  and at threshold 1. Runs in under a second; its output is in the
  README and its docstring, and `tests/test_tutorials.py` runs it and
  checks the numbers (within 3 error bars of the simulated truth).

## 0.7.0 (2026-10-17)

The readout window with the highest fidelity, error bars on anything
predicted from a readout calibration, a refusal for cavities with a
Purcell factor below 1, faster spin fits, and two worked tutorials.

### Added

- `optimal_window(eta, lam, gamma, s, leak, noise_rate, f0, tau_min,
  tau_max)` (`vacspin.readout`, exported at top level): the readout
  window with the highest single-shot fidelity, for readouts whose
  fidelity rises and then falls (background or leak). An 80-point
  log scan plus a golden-section search around the best point; returns
  the `fidelity` result at that window plus `tau`. It refuses when
  there is no peak inside the range (the fidelity at `tau_max` within
  1e-9 of the best, as without background and leak; or the best at
  `tau_min`), `eta = 0`, and bad `tau_min`/`tau_max`. Tests: with a
  threshold of one photon and background rate N, setting the slope of
  F(tau) = 1/2 + e^(-N tau) (1 - P0(tau)) / 2 to zero gives the closed
  form tau* = ln(1 + a/N) / a, a = R/(Lambda + 1) + eta R (derived in
  the test); in three cases the window matches it to 1e-5 relative and
  the fidelity to 1e-10. With a leaking dark spin and at the cavity
  design point, no window of a 400-point scan or of a fine scan within
  5 % beats it (beyond 1e-12).
- `propagate_uncertainty` now also takes a `ReadoutFit` from
  `fit_readout_histograms`; the function then receives a dict with
  `eta`, `lam` and `noise_rate`. Same first-order propagation
  J cov J^T, one-sided only where a step leaves the model's range.
  Tests: exact for linear quantities (own error bar to 1e-9 relative;
  full covariance and A C A^T to 1e-8 relative; one-sided at eta = 1);
  the Poisson-limit closed form 2 sqrt(m/N) for a predicted mean count
  (1e-6 relative); the fidelity at an unmeasured window within 5 % of
  the spread over 2000 parameter sets drawn from the fit's
  uncertainty; over 150 simulated experiments of the counting process
  the pulls have a spread within 20 % of 1 and a mean within 0.25.

### Fixed

- `CavityInterface` with an ideal Purcell factor below 1 and any
  overlap returned a negative photon share. Cause: with
  F_max = (3/4 pi^2) Q/V < 1, F_C = 1 + (F_max - 1) xi < 1, so
  `beta = a (F_C - 1) / zeta` < 0. Example: Q_L = 1000, V = 100
  (lam/n)^3 (F_max = 0.760), xi_pol = 2/3, xi_pos = 0.5, eta_wg = 1:
  before,
  `beta = eta = -0.0281` and `g_hz = cooperativity = NaN` (with a
  RuntimeWarning), and `require_valid()` blamed "weak_coupling";
  after, a `ValueError` naming F_max and the condition
  Q/V >= 4 pi^2/3. With no overlap (F_C = 1, beta = 0) and with
  `beta_form="transition"` nothing changes; a guard keeps F_max = 1 up
  to round-off at beta in [0, 1e-12] (tested). Every result with
  F_max >= 1 is unchanged. Test:
  `test_cavity_with_f_max_below_one_is_refused`.

### Changed

- A NaN or infinite `strain_scale` is refused with a `ValueError` that
  names it, in `solve`, `qubit_frequency`, `cyclicity`,
  `transition_table`, `rabi_rate` and the `vacspin.lab` fits (before:
  NumPy's `LinAlgError` "Eigenvalues did not converge"). Test:
  `test_non_finite_strain_scale_refused`.
- `rabi_rate` refuses a drive field with a NaN or infinite component
  (before: it returned NaN). Test:
  `test_rabi_rate_refuses_non_finite_drive`.
- Type hints on `solve`, `rabi_rate`, `propagate_uncertainty` and the
  new function.
- Documentation: README sections for the new tools, a Tutorials
  section, the refusals, the checks, a 0.7.0 correction note and a
  limit for `optimal_window`; the examples header now says the outputs
  were printed with 0.7.0 (it said 0.5.0, although example 2 already
  showed the 0.6.0 numbers). README examples 1 to 7 print the same
  numbers as in 0.6.0. Test count 122 (103 before).

### Performance

- The `vacspin.lab` fits evaluate all observations at once: one
  rotation of every field and one stacked `eigvalsh` per manifold,
  instead of a Python loop over points. Each Hamiltonian is built with
  the same arithmetic as `h_manifold`; on the maintainer's machine the
  results are bit-identical to 0.6.0 with NumPy 1.22.0 and 2.5.3, and
  the test holds them to the kept point-by-point path within 1e-12 GHz
  (150 random designs, three centers) and the fit, planner and
  propagation results to 1e-12 relative
  (`test_batched_observables_equal_the_pointwise_path`). Measured CPU
  time, median of 3 runs of 15 calls each, same machine, Python 3.13,
  NumPy 2.5.3: `fit_spin_parameters` (6 points, 2 parameters)
  68.2 ms -> 25.6 ms (2.7x); `parameter_information` (20 points,
  4 parameters) 7.5 ms -> 1.75 ms (4.3x); `design_fields` (8 of 20)
  17.2 ms -> 4.9 ms (3.5x); the 400-fit Monte Carlo test 15.6 s ->
  6.3 s (2.5x). The whole suite (wall time, median of 3 on a shared
  machine) went from 32 s for 103 tests to 18 s for 122.

### Tutorials

- `examples/tutorial_readout_window.py`: from simulated bright and
  dark count histograms (fixed seed) to the calibrated efficiency,
  cyclicity and background, the best window and its fidelity, each
  with an error bar, checked against the closed-form window.
- `examples/tutorial_spin_to_readout.py`: from simulated qubit and
  orbital frequencies of a strained SnV- center to the fitted
  spin-orbit and strain constants, the cyclicity and qubit frequency
  at a readout field, the Q_L = 500 cavity budget, the best window and
  the fidelity with the calibration's error bar carried through.
- Each runs in under a second; their output is in the README and in
  each script's docstring, and `tests/test_tutorials.py` runs both
  and checks the printed numbers.

## 0.6.0 (2026-10-10)

The photon share of the cavity mode now counts only the emission the
cavity adds, an opt-in full-Zeeman microwave drive, and citation
corrections.

### Changed

- `CavityInterface`: `beta`, `g_hz` and `cooperativity` now use
  `F_C - 1` instead of `F_C`. The coupled line decays `F_C` times faster
  with the cavity than without it (Lee et al., arXiv:2511.05740, Eq. 2);
  only the added part goes into the cavity mode, while its normal
  emission still goes where it went before. With no overlap at all
  (`xi_pos = 0`), 0.5.0 gave `beta = 0.342` (the radiative fraction) and
  a nonzero `g`; both are now exactly 0. The budget now obeys the
  bad-cavity relations `zeta = 1 + C` and `beta = C / (1 + C)`. For
  README example 2, `beta` goes from 0.909 to 0.862, `eta` from 0.648 to
  0.614, `g` from 7.52 to 7.32 GHz and the cooperativity from 6.60 to
  6.26; the 50 ns fidelity printed there goes from 0.99966 to 0.99964.
  For the companion study's design point (test suite), `eta` goes from
  0.6486 to 0.6150 and the best-window fidelity from 0.9813 to 0.9802.
  `f_max`, `f_c`, `f_c2`, `zeta`, `gamma_cav`, `lambda_cav` and
  `kappa_hz` are unchanged. `beta_form="transition"` gives the 0.5.0
  numbers. Test: `test_only_the_cavity_added_emission_goes_into_the_mode`.

### Added

- `rabi_rate(..., full_zeeman=True)`: drives with the same Zeeman terms
  as the static Hamiltonian, including the orbital factor `f_g` and the
  anisotropy `(1 + 2 delta_g)`. The default is unchanged: the
  spin-Zeeman drive of Rosenthal et al., PRX 13, 031022 (2023), Eq. B10,
  which the paper writes with `f_g = delta_g = 0`. For the SnV- set at
  the readout field and a 0.6 mT drive, the full form changes the rate
  by -3.6 % (lab x), +4.1 % (lab y), +1.7 % (lab z) and +18.8 % (along
  the symmetry axis). Test: `test_rabi_rate_full_zeeman_option` (equal
  to the default with no orbital or anisotropy terms, and equal to the
  matrix element of `H(b0 + b_drive) - H(b0)`).

### Fixed (documentation)

- `cavity.py` said it followed Lee et al. "Eqs. 1-10". Lee et al.
  give the decay-rate budget (Eqs. 1-3) and the polarization overlap
  (Eqs. 6-10); the quantum efficiency, the ideal Purcell factor and the
  position overlap are not in that paper. The text now says which part
  comes from where.
- `gev_bhaskar2017`: the splittings were called "unstrained", but
  Bhaskar et al., PRL 118, 223603 (2017) do not report the strain of
  their emitters. The word is removed, and the docstring says the set
  treats the splittings as pure spin-orbit. The numbers are unchanged.
- Rosenthal et al., arXiv:2403.13110 is now also cited by its journal
  version, Phys. Rev. X 14, 041008 (2024).
- Packaging: the license is now given as the SPDX expression
  `license = "Apache-2.0"` with `license-files = ["LICENSE"]`, and the
  old license table and license classifier are gone. Building no longer
  prints setuptools' deprecation warnings (their support ends on
  2027-02-18). Building from source now needs setuptools 77 or newer;
  installing the package is unchanged.

## 0.5.0 (2026-10-10)

Readout calibration from a lab's own photon-count histograms, a
goodness-of-fit test for both fits, and two fixes in the inverse
readout tools.

### Added

- `fit_readout_histograms` and `ReadoutFit` (`vacspin.lab`, exported
  at top level): fit the detection efficiency `eta`, the cyclicity
  `lam` and the background `noise_rate` (any subset) to measured
  bright and, optionally, dark single-shot count histograms by
  maximum likelihood, using the same count distributions as
  `fidelity`. Fisher scoring from a method-of-moments start;
  large-sample error bars (inverse expected information); a Pearson
  goodness-of-fit test with bins pooled to at least 5 expected shots.
  It refuses malformed histograms, fewer than 10 shots, parameters
  the data cannot tell apart, an error bar above a quarter of the
  fitted value, a best fit at eta = 1, and non-convergence. Tests:
  closed-form maximum-likelihood values and error bars in the Poisson
  limit, the joint bright/dark Poisson limit (full covariance) and the
  geometric limit (to 1e-6 relative); 300 experiments simulated from
  the counting process (pull spread within 15 % of 1); a wrong model
  (20 % failed preparations) gives p < 1e-6; the likelihood's count
  distributions equal `fidelity`'s to 1e-12 and keep relative accuracy
  in the far tail (log-space quadrature, 1e-6 relative); the
  moment start recovers exact parameters.
- `SpinFit.p_value` (chi-squared tail probability of the fit) and
  `SpinFit.residuals_ghz` (measured minus fitted values). The new
  field has a default, so a `SpinFit` built by hand as before still
  works. Tests: residuals against `qubit_frequency` (1e-9 GHz);
  p-value against exp(-chi2/2) for 2 degrees of freedom (1e-14); the
  chi-squared tail function against erfc and numerical integration.
- README example 7 (readout calibration) and a p-value line in
  example 5.

### Fixed

- `required_window` refused a reachable target when the fidelity
  peaks between two points of its 60-point search grid. Confocal
  readout of example 3 (eta 0.002, Lambda 2244, s = 10, background
  4000/s, tau_max 1 s), target 0.876: before, `ValueError` "unreachable
  (best 0.8757)"; after, 15.52 us (the peak is 0.8763 at 16.8 us). It
  now searches finely (log-spaced scan plus golden section) around
  the best grid point before refusing. Test:
  `test_required_window_finds_a_peak_between_grid_points` (closed-form
  threshold-1 fidelity; the returned window equals the closed-form
  crossing to 1e-5 relative).
- `required_efficiency` returned its search start eta = 1e-6 whenever
  that already reached the target. Lambda = 1e6, gamma = 1/(4.5 ns),
  tau = 0.1 s, s = 1, target 0.7: before 1e-6, after 6.668e-7
  (closed form 6.668e-7). The
  lower end now moves down by factors of 1000 until it falls short.
  Test: `test_required_efficiency_below_the_search_start`.

### Changed

- `required_window` and `required_efficiency` refuse a target
  fidelity that is not a real number with a `ValueError` naming it
  (a string such as "0.9" raised `TypeError` before).
- `xi_pol_overlap` refuses a NaN or infinite angle (it returned NaN).
- `load_observations_csv` reads the file as UTF-8 with an optional
  byte-order mark and skips empty lines, so a file saved by a
  spreadsheet as "CSV UTF-8" loads (its header was refused before).
- Type hints on `required_window`, `required_efficiency`,
  `xi_pol_overlap` and the new functions.
- Documentation: README sections for the new tools, their checks and
  refusals; test count 101 (84 before). No other result changes: the
  README examples 1 to 6 print the same numbers as in 0.4.0.

## v0.4.0 - 2026-09-30

Exact readout statistics for both spin states, error bars on anything
predicted from a fit, stricter inputs, and fits about five times
faster.

### Added

- `propagate_uncertainty(fit, func)` (`vacspin.lab`, exported at top
  level): the value, 1-sigma error bar and covariance of any number
  or array computed from a `SpinFit`'s parameters (a qubit frequency
  at an unmeasured field, a cyclicity, a splitting), by first-order
  error propagation J cov J^T with central-difference slopes.
  The step is relative to the parameter's value, or to its error bar
  when that is larger; the slope is one-sided only when the lower
  point is not a valid parameter set (e.g. at ups = 0), and any error
  raised by `func` itself reaches the caller. Tests: exact for linear
  quantities (own error bar to 1e-9 relative; sigma/sqrt(n) to
  1e-9 GHz; A C A^T to 1e-8 relative; one-sided at ups = 0 to 1e-6
  relative) and within 5 % of the spread of 4000 parameter sets
  sampled from the fit's Gaussian uncertainty for a nonlinear
  prediction.
- `fidelity` returns three more keys: `n_bright_total` and
  `n_dark_total` (means of the full bright and dark count
  distributions it uses) and `truncation_bound` (a guaranteed bound,
  at most 1e-9, on the error from tracking finitely many counts).
- README example 6 (error bars on predictions) and a leak case in
  example 3.

### Fixed

- `fidelity` left the detector background out of the bright state's
  count distribution, although detector dark counts and stray light
  do not depend on the spin and `readout_counts` includes the
  background in the bright mean. The background is now
  convolved exactly into the bright distribution. The old result was
  too low, badly so when the background is comparable to the signal.
  Test: without spin flips and leak, `fidelity` equals the
  best-threshold Poisson closed form to 1e-9 (fails on 0.3.1).
- The dark switch-on channel was a 24-point sum over switch times,
  added to the background error and capped at 1. When the switch
  happens early in the window the sum missed most of it. It is now
  evaluated exactly: the bright time after a switch has an atom at
  zero plus a two-exponential density, and its Poisson mixture is
  computed in closed form (a Poisson tail, or a stable recurrence
  when the switch-on rate is fast), then convolved with the
  background. Tests: direct double numerical integration (1e-6 per
  value), normalization (1e-12), closed-form mean (1e-9 relative),
  and 400 000-shot Monte Carlo of the counting process in three
  cases (within 5 standard errors).
- The mean bright count eta (Lambda + 1)(1 - exp(-Gp tau)) lost
  digits for very large cyclicity; now computed with `expm1`
  (`readout_counts` and `fidelity`). Test: matches the series limit
  to 1e-12 for Lambda = 1e9 to 1e15.
- `required_window` returned 1 ns whenever the 1 ns grid point already
  reached the target; it now searches below it. Test: the closed-form
  shortest window of a flip-free emitter (to 1e-5 relative).
- Non-finite inputs are refused instead of producing NaN or infinity:
  every number in `SpinParameters`; `qubit_frequency_perpendicular`;
  `purcell_max`, `lorentzian_suppression`; `CavityInterface` (`Q`,
  `V`, `omega_q_hz`, and `delta_partner_hz`, which must also be
  positive); `leak`, `noise_rate`, mean counts, `polarization_rate`
  inputs (arrays still accepted), `tau_max`; `entanglement_rate`.
  `CavityInterface` with `Q = 0` raised `ZeroDivisionError`; it now
  raises `ValueError`.

### Changed

- `h_manifold` builds the Hamiltonian from Kronecker products
  computed once at import, and the `lab` observables diagonalise only
  the manifold they need, for eigenvalues only. Same matrices (tested
  against the term-by-term construction to 1e-12 GHz; the lab path
  against `solve` to 1e-9 GHz). The Monte Carlo error-bar test went
  from 89 s to 16 s; the whole suite from 93 s to about 22 s.
- `required_window` stops scanning at the first window that reaches
  the target (same result; fewer evaluations).
- `fidelity(nt_switch=...)` is ignored and gives a
  `DeprecationWarning`; the argument is kept so old calls still run.
- `fidelity` raises `ValueError` when keeping its 1e-9 accuracy bound
  would need more than 2^18 counts (a very long window with a very
  high background); 0.3.1 silently truncated at 8000 counts.
- `snv_emission().reference` now gives the full Goerlitz et al.
  citation (New J. Phys. 22, 013048 (2020)) and credits Lee et al.
  for the zero-phonon line. Values unchanged.
- Documentation: the confocal example's eta = 0.2 % is now described
  as chosen to reproduce the paper's ~4 bright counts with this
  package's mean-count formula; the paper's own fitted efficiency is
  about 0.1 % (0.3.1 implied 0.2 % was the paper's value).

- Documented (README Limits, `readout_counts` and module docstrings)
  and tested: `fidelity` gives the bright spin the background but no
  leak counts, because the leak is off-resonant scattering of the
  dark spin; `readout_counts` keeps its source's bookkeeping and adds
  the whole dark mean, leak included, to the bright mean. With
  leak > 0 they differ by exactly eta leak R tau.

### Behavior changes

With `noise_rate = 0` and `leak = 0` the two distributions reduce to
the 0.3.1 ones (the background convolution is with a point mass at
zero counts and there is no switch-on), so those results are
unchanged up to round-off. With
background or leak, `fidelity` and the inverse tools change
(0.3.1 -> 0.4.0):

- 150 signal counts on 200 background counts, no flips
  (eta 0.5, tau 4.05 us, noise 4.94e7/s, s = 2): 0.500000 -> 0.999998.
- eta 0.05, tau 2 us, noise 2e5/s, s = 2, no flips: 0.98516 -> 0.98805.
- Confocal readout of example 3 (eta 0.002, Lambda 2244, tau 50 us,
  s = 10, noise 4000/s): 0.82566 -> 0.84076 (with f0 = 0.935:
  0.80449 -> 0.81861); window for 85 %: 9.35 us -> 8.81 us.
- Same with leak = 0.01: 0.7181 (threshold 2) -> 0.5001
  (threshold 14). A 400 000-shot Monte Carlo of the model's counting
  process gives 0.492 +/- 0.001 at the old threshold 2, which the old
  value missed, and 0.500 at the new threshold 14 (tested within 5
  standard errors).
- eta 0.3, Lambda 500, tau 2 us, leak 1e-3, no background:
  0.94544 -> 0.94425.
- Cavity design point (Q = 500, computed leak 0.0037, 1000 counts/s,
  s = 2), windows 10/20/30/50/100 ns: 0.97102/0.98182/0.97780/
  0.97014/0.95573 -> 0.97090/0.98134/0.97707/0.96893/0.95336; at
  100 ns with f0 = 0.99: 0.95117 -> 0.94883; window for 85 %:
  3.5282 ns -> 3.5291 ns. The integration test's thresholds (> 98 %
  at the best window, > 94 % at 100 ns) still hold.
- `readout_counts` bright mean at Lambda = 1e15 (eta 0.5,
  tau 4.05 us, s = 2): 149.99113 -> 149.99999999998 (series limit
  150 (1 - 7.5e-14)).
- `required_window(0.6, eta=0.9, lam=1e15, gamma=1.6e9, s=10)`:
  1.0e-9 s -> 3.409e-10 s (closed form 3.409e-10 s).
- `CavityInterface(q_loaded=0, ...)`: `ZeroDivisionError` ->
  `ValueError`; NaN or infinite inputs listed above now raise
  `ValueError`.

### Tests

- 84 tests (62 before); new file `tests/test_readout_exact.py`, new
  tests in `test_hamiltonian.py`, `test_lab.py` and
  `test_params_remote.py`. `test_observables_match_solver_paths` now
  compares the lab path with `qubit_frequency` to 1e-9 GHz (the
  tolerance the README already stated) instead of bit equality: the
  two now use different LAPACK routines and differ by ~2e-13 GHz.
- Verified locally on Python 3.9 and 3.11 (current NumPy) and on the
  oldest-dependencies setup (Python 3.10, NumPy 1.22.0,
  pytest 7.0.0); on 3.10 and 3.11 also with warnings turned into
  errors. All README examples re-run and match their printed output.

## v0.3.1 - 2026-09-22

A review release: three input and unit fixes, a wider CI, and a
rewritten README.

### Fixed

- `CavityInterface.g_hz` multiplied the cavity linewidth `kappa_hz`
  (Hz) by the radiative decay rate (1/s) without the factor 1/(2 pi),
  so `g_hz` (and `g_mhz` in `summary()`) was too large by sqrt(2 pi),
  about 2.5 times, and the `weak_coupling` check could refuse designs
  that meet its stated condition g < kappa/10 (for example Q_L = 3000,
  V = 0.68 with the SnV- budget, xi_pol = 2/3 and xi_pos = 0.5). The decay rate now enters as the
  linewidth gamma/(2 pi) in Hz, as the bad-cavity check already did.
  The Purcell factors, efficiencies, lifetime, cyclicity and
  cooperativity are unchanged.
- `readout_counts` accepted a negative `leak` or `noise_rate` and
  returned a negative dark count; it now refuses them, as `fidelity`
  already did.
- The readout functions accepted non-finite `gamma`, `tau` or `s`:
  `fidelity` returned NaN for `tau = inf` and failed with an unrelated
  integer-conversion error for `gamma = NaN`. They now refuse
  non-finite values with a clear message.

### Tests

- New: `test_coupling_rate_in_consistent_hz_units` (test_cavity.py),
  `test_readout_counts_refuses_negative_background` and
  `test_non_finite_rates_and_windows_refused` (test_readout.py). Each
  fails on 0.3.0.
- `test_purcell_formula_and_identity` now checks
  F_C = 4 g^2 / (kappa gamma_rad) with every rate in Hz.
- 62 tests (59 before).
- CI now also runs Python 3.10 (the matrix skipped it), and a new
  `oldest-dependencies` job runs the suite on Python 3.10 with
  NumPy 1.22.0 and pytest 7.0.0, the lowest versions allowed.

### Changed

- README rewritten for readers outside the field: a guide to the
  terms, units and conventions, six runnable examples with their exact
  output, every public name, the refusals, and each test's real
  tolerance.
- Docstrings: `vacspin.params` said "Two sets ship" (three centers
  ship); the `vacspin.readout` module docstring gave the geometric
  limit's mean as eta Lambda, while the code and test use
  eta (Lambda + 1).

### Corrections to earlier notes

- v0.2.0 said the greedy design "obeys the exact rank-one determinant
  identity and its recomputed greedy rule". The identity is tested on
  random matrices, not on `design_fields`, and no test recomputes the
  greedy rule; the test checks that the chosen set is at least as
  informative as 30 random subsets of the same size.
- Several earlier notes and the old README called checks "exact" or
  "machine precision" that the tests hold to a tolerance (for example
  the Kramers degeneracy to 1e-9 GHz, the dipole sum rule to 1e-10,
  the Poisson and geometric limits to 1e-10, the Purcell identity to
  1 part in 10^9), and "400 seeded Monte Carlo experiments match the
  reported error bars" means within 15 %. The measured SnV- values are
  reproduced within 0.2 % (splitting), 2 % (qubit frequency) and 10 %
  (cyclicity); the Rabi check is a 1-20 MHz window. The README now
  gives each tolerance.
- The old README said the readout statistics use "no numerical
  quadrature". That holds for the bright-count distribution; the
  dark-state switch-on channel is a numerical sum over 24 switch times.
- The old README said CI runs Python 3.9-3.14; 3.10 was missing until
  this release.

## v0.3.0 - 2026-09-18

The third measured center, and a future-proofing pass.

- `gev_bhaskar2017()`: the germanium-vacancy center with its
  measured unstrained orbital splittings -- 152 GHz ground, 981 GHz
  excited, zero-phonon line 602 nm (Bhaskar et al., PRL 118, 223603
  (2017)) -- shipping, as for SiV-, only what its source states:
  strain and orbital quenching are sample-specific, deliberately
  zero, and fittable from your own frequencies with `vacspin.lab`
  (context: Siyushev et al., PRB 96, 081201(R) (2017) measured
  170 GHz on a strained emitter; Senkalla et al., PRL 132, 026901
  (2024) measured 24.1 ms coherence below 300 mK).
- PbV- documented but not shipped, on purpose: the ground splitting
  is measured (~3900 GHz; Wang et al., ACS Photonics 8, 2947 (2021),
  confirmed by Chen et al., arXiv:2605.27841 (2026)), the excited
  splitting is not -- and this package does not ship half a
  parameter set.
- CI now also runs on Python 3.14.
- Anchors: GeV values locked to their source; the zero-strain
  closed form Delta = lam exact for both manifolds through the full
  solver; the dipole sum rule and the exact aligned-field
  protection hold for the new center.

## v0.2.0 - 2026-09-17

Lab adaptability: plan, measure, calibrate -- fit the spin parameters
of YOUR sample from YOUR measurements, with honest error bars, and
know before spending beam time whether a planned experiment can
determine them at all.

- `lab.fit_spin_parameters`: fit any subset of the ten spin parameters
  to measured qubit frequencies and orbital splittings versus field
  (pure NumPy Levenberg-Marquardt), returning a ready-to-use
  `SpinParameters` whose mandatory `reference` records the fit and the
  base set, plus per-parameter error bars, the full covariance and a
  chi-squared when measurement errors are supplied.
- `lab.parameter_information`: the same (J^T W J) matrix before any
  data exists -- predicted error bars for a planned design, and an
  identifiability verdict instead of a surprise after the beam time.
- `lab.design_fields`: greedy D-optimal selection of the most
  informative subset of candidate observations (Pukelsheim, Optimal
  Design of Experiments, SIAM (2006)), refusing candidate lists that
  cannot identify the parameters.
- `lab.save_observations_csv` / `load_observations_csv`: a plain,
  checked CSV contract for observation records; round trips are exact.
- Anchors: noiseless fits recover the cited SnV- truth to numerical
  precision; the exact linear case (ups = 0 zero-field splitting) hits
  the textbook sigma/sqrt(n) closed form; planner and fit covariance
  agree as two code paths of one matrix; 400 seeded Monte Carlo
  experiments match the reported error bars; the zero-field
  lam-versus-ups degeneracy is refused via an exact rank argument; the
  greedy design obeys the exact rank-one determinant identity and its
  recomputed greedy rule.

## v0.1.0 - 2026-09-17

First release: the general-purpose engine distilled from the
SnV-on-TFLN interface study (Mahim, Rahman and Mohsin, submitted to
Optics Express, 2026), generalized to any group-IV color center and
any cavity.

- `hamiltonian`: the shared group-IV effective Hamiltonian (spin-orbit
  + strain/Jahn-Teller + spin and orbital Zeeman; Rosenthal et al.,
  PRX 13, 031022 (2023), Eqs. B1-B5) in pure NumPy, with the exact
  frame rotation, the closed-form zero-field splitting and the
  perturbative transverse-field qubit frequency (Eq. B9).
- `transitions`: dipole operators (Eq. B12), the full 16-transition
  table, cyclicity (Eq. B15), microwave Rabi rates, field sweeps.
- `params`: cited sets with mandatory provenance -- the SnV- device
  values of Rosenthal et al. (2023) with Thiering-Gali quenching, the
  SnV- emission budget (arXiv:2403.13110; Goerlitz et al.; Lee et
  al., arXiv:2511.05740), and the unstrained SiV- splittings of Hepp
  et al., PRL 112, 036405 (2014) -- each shipping only what its
  source states.
- `cavity`: the transition-resolved Purcell budget (F_max, F_C, the
  detuned spin-flipping partner, lifetime factor zeta, beta, the full
  detection chain eta, cavity-boosted cyclicity, g and cooperativity
  with F_C = 4 g^2 / (kappa gamma_rad) as an identity), and
  `require_valid()`: the bad-cavity, weak-coupling and
  spin-selectivity conditions refuse instead of extrapolating.
- `readout`: exact single-shot counting statistics -- the bright
  record as a Poisson process terminated by the spin flip, in CLOSED
  FORM (an incomplete-gamma recurrence, no numerical quadrature),
  dark counts with off-resonant scattering and dark-state switch-on,
  optimal integer threshold -- plus the threshold-1 closed form
  (Eq. A20) and the inverse tools `required_efficiency` and
  `required_window` with honest refusals.
- `remote`: the Barrett-Kok two-photon heralding budget
  (PRA 71, 060310(R) (2005)), with its intrinsic factor 1/2 stated
  as a ceiling, not an engineering loss.
- Anchors (asserted, never stored): Hermiticity and exact Kramers
  doublets; the closed-form splitting vs full diagonalisation; the
  measured SnV- landscape reproduced with no free parameters
  (902.98 GHz splitting, 3.677 GHz qubit frequency, cyclicity 2244
  and 8.6 at their measured field angles, MHz Rabi scale); the exact
  aligned-field cyclicity divergence; the Purcell identity as an
  exact round trip; exact Lorentzian and overlap limits; the bright
  distribution's machine-precision Poisson and geometric limits; the
  measured confocal operating point (n_b ~ 4 at eta = 0.2%)
  reproduced; inverse-tool round trips and refusals throughout.
