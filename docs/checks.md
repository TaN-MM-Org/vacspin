# How the results are checked

247 automated tests run on every push and pull request, on Python 3.9,
3.10, 3.11, 3.12, 3.13 and 3.14, and once more on Python 3.10 with the
oldest versions the package allows (NumPy 1.22.0, pytest 7.0.0). The
numerical checks compare the package with an exact formula, a
published measurement, or a second calculation done a different way.
The rest check that the refusals fire, plus one check that the version
numbers agree and one that every exported name exists. The main
checks, with the tolerances the tests actually use:

**Spin Hamiltonian and transitions**

- The Hamiltonian is Hermitian (equal to its own conjugate transpose,
  as any energy matrix must be) for 20 random inputs (to 1e-12).
- At zero field each manifold is two degenerate pairs (to 1e-9 GHz),
  and their gap equals the closed-form zero-field splitting (to 1 part
  in 10^9), for 10 random parameter sets with strain.
- The frame rotation keeps vector lengths (to 1e-12) and is
  orthonormal (a pure rotation, to 1e-12).
- The approximate transverse-field qubit frequency agrees with full
  diagonalisation within 2 % at 50 mT.
- Without strain, a field along the axis splits the qubit by exactly
  `gamma B` (to 1e-9 GHz), and a sideways field splits it by less than
  1 % of that.
- Scaling the strain moves the ground splitting along the closed form
  (to 1 part in 10^9).
- The 16 transition strengths from each ground state add up to 3 (to
  1e-10) for SnV- and SiV- at three fields, and for GeV- at two.
- For a field exactly along the symmetry axis the cyclicity is above
  10^12 for SnV-, SiV- and GeV- (for SnV- the spin-flip strength is
  also checked to be below 1e-20).
- The Rabi rate is zero without a drive, exactly doubles when the
  drive doubles (to 1 part in 10^12), and lies between 1 and 20 MHz for
  a 0.6 mT drive (measured: about 6.25 MHz).
- With `full_zeeman=True` and no orbital or anisotropy terms, the Rabi
  rate equals the default one (to 1 part in 10^13). With them, it
  equals the matrix element of `H(b0 + b_drive) - H(b0)` built from
  the full ground Hamiltonian at two fields (to 1 part in 10^9).
- The Hamiltonian built from precomputed matrices (since 0.4.0, for
  speed) equals the term-by-term construction for 50 random inputs
  (to 1e-12 GHz).
- Weak fields (since 0.8.0): at 30 uT in 12 directions the cyclicity
  and the Rabi rate equal degenerate perturbation theory (the Zeeman
  operator diagonalized inside the zero-field pairs, a separate
  calculation) to 1 part in 10^5; at 53 degrees that limit is 7.85 and
  5.93 MHz. At 1e-15 T, 1e-12 T and zero field both functions refuse
  (0.7.0 returned 1.1e34, 9.06 and infinity for the cyclicity), as
  they do for SiV- in a field perpendicular to its axis, and the
  refusal sits where the qubit splitting crosses 1e-8 of the largest
  ground energy (1 % above it passes, 1 % below refuses).

**Against published measurements (SnV-, no fitted numbers)**

- Ground splitting within 0.2 % of 902.98 GHz; excited within 0.2 % of
  3000 GHz.
- Qubit frequency within 2 % of the measured 3.677 GHz at 125 mT,
  147 degrees.
- Cyclicity within 10 % of 8.6 at 53 degrees, 180 mT, and within 10 %
  of 2244 for a 180 mT field tilted 9 degrees from the axis.
- The confocal readout of arXiv:2403.13110: a bright-minus-dark mean
  count between 3 and 5 (measured about 4), the dark count equal to
  the stated 0.2 (to 1e-9), and a threshold-1 fidelity between 0.82
  and 0.92 with a preparation factor `f0 = 0.935` (measured 0.874).
- The GeV- and SiV- values equal their sources exactly, and so do
  their closed-form zero-field splittings; for GeV- the full solver
  also gives 152 and 981 GHz (to 1e-9 GHz).

**Cavity**

- `purcell_max` gives exactly 1 for `Q/V = 4 pi^2 / 3` (to 1e-12),
  and the coupling
  rate satisfies `F_C - 1 = 4 g^2 / (kappa gamma_rad)` with every rate
  in Hz (to 1 part in 10^9); `g_hz` also equals the angular-unit value
  divided by 2 pi and the cooperativity equals `F_C - 1` times the
  radiative fraction (to 1 part in 10^12). The same holds with `F_C`
  for `beta_form="transition"`.
- The budget obeys `zeta = 1 + C` and `beta = C / (1 + C)` (to 1e-12)
  at Q = 10, 500 and 10^5; with no overlap `beta`, `g`, `C` and `eta`
  are exactly 0, and the old form gives `beta` equal to the radiative
  fraction. The two forms differ only in `beta`, `g`, `C` and `eta`.
- The Lorentzian (the cavity's response versus detuning) is 1 on
  resonance, 1/2 at `delta = kappa/2` (to
  1e-12), and below 1e-9 far away; the polarisation overlap is 2/3 (to
  1e-6) at the default angles and 0 for a dipole along the normal.
- `beta` and `eta` stay in (0, 1] for Q from 10 to 10^7, `beta` rises
  with Q and passes 0.99, and `zeta` follows its formula (to 1e-12).
- The cavity-boosted cyclicity is at least the bare one, follows its
  formula (to 1 part in 10^9), and grows by less than 5 % for a very
  broad cavity (Q = 10).
- `require_valid()` passes at Q = 500 and refuses at Q = 2 x 10^7.
- Since 0.7.0: a cavity with `F_max = 0.760` (Q = 1000, V = 100) is
  refused, while with no overlap it still gives `beta = 0`, the
  `"transition"` form keeps its formula (to 1e-15), and
  `F_max = 1` up to round-off gives `beta` between 0 and 1e-12.

**Exact emission at any coupling (new in 0.12.0)**
- The probabilities of all routes add up to 1 (1e-12); at resonance
  without the flip line the cavity share is 4 g^2 kappa /
  ((kappa + gamma)(4 g^2 + kappa gamma)) (1e-12); for very strong
  coupling it is kappa / (kappa + gamma); with g = 0 nothing goes
  through the cavity, the cyclicity is lambda0 and the mean time the
  bulk lifetime.
- Against a direct integration of the one-excitation equations (with
  SciPy, when installed): the cavity share, the share within a window,
  the spin-flip probability (1e-8), the mean emission time (1e-7) and
  the emission rate at two times (1e-8).
- In the bad-cavity regime the exact cavity share and cyclicity agree
  with `CavityInterface.beta` and `lambda_cav` (1e-3, Q = 500); at
  Q = 1e5, where `require_valid` refuses, the budget's cyclicity is more
  than three times the exact one.
- The NumPy Lyapunov solver satisfies its equation for 20 random
  matrices (1e-10), and the matrix exponential satisfies
  exp(A/2)^2 = exp(A), matches the eigen-decomposition and, with
  SciPy, `scipy.linalg.expm` (1e-12).

**Readout statistics**

- The Poisson and geometric distributions add up to 1 (to 1e-12 and
  1e-9) and have the right means (to 1e-9 and 1e-6 of `1 + mean`).
- With almost no spin flips, the bright-count distribution equals the
  Poisson distribution (to 1e-10 per value).
- When flips always end the record, it equals the geometric
  distribution with mean `eta (Lambda + 1)` (to 1e-10); the
  per-emission version with mean `eta Lambda` differs by more than
  1e-4 but less than `10 / Lambda^2`.
- Where the best threshold is 1, `fidelity` equals `1 - P(no bright
  photon)/2` (to 1e-9) and agrees with the closed form of Eq. A20
  within 0.02.
- The fidelity stays in [0.5, 1] and rises with `eta`.
- `polarization_rate` reaches `gamma/2` at strong drive (within
  `1e-3 gamma`), falls below 1e-4 of its value at a large detuning, and
  scales as `1/(1 + Lambda)` (to `1e-12 gamma`).
- `required_efficiency` returns an efficiency that reaches the target
  (and half of it does not); `required_window` returns a window that
  reaches it while a window 0.1 % shorter does not; both refuse
  unreachable targets.
- `required_window` below its 1 ns search grid: for an emitter without
  spin flips or background the shortest window has the closed form
  `ln(1 / (2 (1 - F))) / (eta R)`; the result agrees to 1 part in 10^5.
- Background in the bright state: without spin flips and leak both
  states are Poisson, and `fidelity` (value and threshold) equals the
  best-threshold Poisson closed form (to 1e-9), in two cases including
  150 signal counts on 200 background counts.
- The mean bright count for very rare spin flips (cyclicity 10^9 to
  10^15) matches its series limit `eta R tau (1 - Gp tau / 2)` (to 1
  part in 10^12).
- The dark switch-on distribution matches a direct double numerical
  integration over the switch and flip times (to 1e-6 per value, two
  cases covering both evaluation branches), sums to 1 (to 1e-12), and
  its mean equals the numerically integrated survival function times
  the count rate (to 1 part in 10^9), in four cases.
- Monte Carlo: 400 000 simulated shots per spin state of the counting
  process; the fidelity at the returned threshold and the mean bright
  and dark counts agree with `fidelity` within 5 standard errors, in
  three cases
  (slow switch-on, switch-on within the first microsecond, and the
  cavity design point).
- `readout_counts` and `fidelity` differ, as documented, only by the
  leak counts `eta leak R tau` in the bright mean (to 1e-12 relative;
  zero without leak).
- `required_window` when the fidelity peaks between two points of its
  search grid: with few counts the best threshold is 1 and the
  fidelity has the closed form `1/2 + e^(-N tau) (1 - P0(tau)) / 2`
  (`N` the background rate, `P0` the probability of no signal
  photon). For a target between the best grid value and the true
  peak, the returned window equals the closed-form crossing (to 1
  part in 10^5); 0.4.0 refused the target.
- `optimal_window` (since 0.7.0): with a threshold of one photon and
  background rate `N` the fidelity peaks at the closed form
  `tau* = ln(1 + a / N) / a`, `a = R / (Lambda + 1) + eta R` (from
  setting the slope of `1/2 + e^(-N tau) (1 - P0(tau)) / 2` to zero).
  In three cases the returned window equals it (to 1 part in 10^5)
  and its fidelity equals the closed form (to 1e-10). With a leaking
  dark spin, and at the cavity design point, no window of a 400-point
  scan or of a fine scan within 5 % of the result does better (beyond
  1e-12). Without background or leak it refuses, as it should.
- `required_efficiency` below its search start of `eta = 1e-6`:
  without background the fidelity is `1 - P0(eta)/2` in closed form,
  and the returned efficiency equals the closed-form one (to 1 part in
  10^5); 0.4.0 returned 1e-6.
- A given threshold and the two errors (since 0.8.0): without spin
  flips, `error_bright` and `error_dark` equal the Poisson distribution
  function and its complement (summed independently from `lgamma`, to
  1e-9) at six thresholds in two cases, and the fidelity equals
  `f0 (1 - (error_bright + error_dark) / 2) + (1 - f0) / 2` (to
  1e-15); when every bright record ends in a flip, `error_bright`
  equals the geometric `1 - p^N` (to 1e-10); at threshold 1 with flips
  and background it equals `e^(-N tau) P0` (to 1 part in 10^12). In
  three cases a scan of 39 fixed thresholds peaks at the best
  threshold with the best fidelity (to 1e-12).
- The bright-count loop on Python floats (since 0.8.0, for speed)
  equals the 0.7.0 loop, kept in the test, for 200 random cases (to
  1e-12 of the largest value; it performs the same operations in the
  same order).

**The source study's original design point** (Q = 500 cavity, from
the stated inputs of the study's original submission, with the qubit
frequency computed by the package)

- Purcell factor within 5 % of 19, inside the valid regime. With
  `beta_form="transition"` (that version's form) the detection
  efficiency is within 5 % of that version's 0.65 (0.6486); the default
  gives 0.6150, smaller by exactly `(F_C - 1) / F_C`.
- With the off-resonant leak that version computed (the spin-flipping
  line A2 at the full strength of A1; it left out the dark spin's own
  line B2, which the revised study finds dominant) and a 1000 counts/s
  background:
  fidelity above 98 % at the best of four windows (10, 20, 30,
  50 ns); above 94 % at 100 ns with `f0 = 0.99`; and lower when `eta`
  is halved.
- The window needed for 85 % fidelity is more than 100 times shorter
  with the cavity than confocally.

**The revised source study** (since 0.8.1; `Q_L = 870`, against the
numbers printed in the revised manuscript, with each tolerance stated
in the test)

- At 112 mT, 9 degrees from the spin axis, for four directions around
  that axis: qubit frequency 3.684 GHz (paper: 3.68), excited-state
  splitting 4.412 GHz (paper: 4.40), A1-B2 detuning 0.7285 GHz (paper:
  0.73) and cyclicity 2180 (paper: 2180). At 77 mT the A1-B2 detuning
  is 0.501 GHz (paper: 500 MHz). The two spin-conserving lines A1 and
  B2 have the same strength (to 0.1 %).
- The cavity at the paper's `F_C = 28`. The paper writes
  `F_C = 1 + F_cav xi_pol xi_pos` with `F_cav = 81`; vacspin writes
  `F_C = 1 + (F_max - 1) xi_pol xi_pos`, so the test sets
  `F_max = 82` (with `F_max = 81`, vacspin gives `F_C = 27.67`). Then:
  D-line Purcell factor 3.36 (paper: 3.4) with the D line 0.90 THz
  away, coupling 6.74 GHz (paper: 6.8), `g / kappa = 0.0121` (paper:
  0.012), and the bare cyclicity kept by the broad cavity (to 0.1 %).
- Detected-photon efficiency 0.319, within 0.005 of the paper's 32 %,
  about 100 times the confocal 0.1 to 0.4 %. The paper's decay rate
  (its Eq. 1), evaluated in the test, also adds the cavity-enhanced
  emission of the D line: it gives the paper's 10.5 times faster decay
  (0.43 ns) and `beta = 91 %`. By default vacspin leaves that term
  out, so its `zeta` (10.23) is smaller by exactly that term, and its
  `beta` (0.902) is lower as a result; `include_d_line=True` (since
  0.9.0) adds it (below).
- The revised study's readout fidelity (98.8 % in 0.1 us) comes from
  its four-level model, which vacspin has since 0.9.0 (below).

**Four-level readout and the D line** (since 0.9.0;
`tests/test_fourlevel.py`)

- Against closed forms: for a resonantly driven two-level emitter the
  mean bright count is `eta gamma` times the integral of Torrey's
  excited population (to 1e-8, at s = 0.3, 1 and 4, and at the
  critically damped s = 1/8, where the eigenvector route is
  ill-conditioned and the Taylor route takes over); a dark spin
  driven 0.73 GHz off resonance emits at the Lorentzian rate
  `(gamma/2) s / (1 + s + (2 Delta / gamma)^2)` (to 1e-3, the start-up
  transient); a dark spin with no light gives the Poisson background
  alone (to 1e-12).
- Against a second algorithm: the photon-number-resolved master
  equation, written separately in the test and integrated in time
  (RK4), gives the same count distributions at the study's design
  point to 1e-7.
- Against the two-state model: with a dark spin that scatters almost
  nothing, the bright mean agrees within 0.2 % at 1 us and 0.1 % at
  3 us (a driven emitter emits more regularly than a Poisson process),
  and both reach `eta (Lambda + 1)` once the spin has surely flipped
  (to 1e-4).
- Against the study's own code (commit c83302e, its separate
  Hamiltonian and its own counting statistics): the C line at the
  reference field (qubit 3.677 GHz, A1-B2 detuning 0.72713 GHz,
  cyclicities 2179.68 and 2132.06, to 1e-9); the readout at 100 ns,
  0.98823431 (to 1e-10), and at the study's best window of 508 ns,
  0.99012995 (to 1e-10); extra width and background (to 1e-9), and
  two cases with spectral diffusion (to 1e-5: the study code averages
  over 9 Gauss-Hermite points).
- The spectral-diffusion average against a dense average over 241
  fixed laser detunings done in the test: to 2e-7 at 1 GHz FWHM, where
  a 9-point Gauss-Hermite rule is off by more than 1e-4.
- Against the paper: 98.8 % in 100 ns and 99.0 % at 508 ns; the
  confocal check of the source experiment (eta = 0.2 %, 50 us,
  0.2 background counts): 83.3 %, 3.8 bright and 0.22 dark counts, and
  89.8 % at eta = 0.4 %; the whole chain, spin model to cavity (with
  the D line) to readout, gives 0.98823.
- The D-line term equals the study's Eq. 1 (to 1e-14), and the study
  code's `zeta = 10.500891`, `beta = 0.904770` and `eta = 0.319508`
  within 2e-5 (the two codes take the cavity frequency at 619.0 and
  618.9 nm). Without `include_d_line` every budget number equals what
  the released 0.8.1 printed for eight stored cases, exactly.

**Your own sample** (`vacspin.lab`)

- The observables equal `qubit_frequency` and the closed-form
  splittings (to 1e-9 GHz).
- A fit to noise-free synthetic data, started 8 % and 15 % off,
  recovers `lam_g` and `ups_g` to 1 part in 10^5.
- In a linear case the error bar equals `sigma / sqrt(n)` (to 1e-6
  GHz), from both the fit and the planner, and the two agree to 0.1 %
  in a nonlinear case.
- Over 400 seeded synthetic experiments, the scatter of the fitted
  values matches the reported error bars within 15 %.
- For zero-field data only, the information matrix has rank one (it
  carries information about only one combination of the two
  parameters: its second singular value is below 1e-10 of the first);
  the planner reports the design as not identifiable, and the fit and
  the design tool refuse it.
- The greedy design's chosen set is at least as informative as each
  of 30 random subsets of the same size. (The rank-one determinant
  identity behind the greedy rule is checked on random matrices.)
- A CSV round trip returns identical values.
- The batched evaluation of all observations at once (since 0.7.0,
  for speed) equals the 0.6.0 point-by-point path for 150 random
  designs of all three centers (to 1e-12 GHz), and a fit, the planner
  and the error propagation give the same numbers either way (to 1
  part in 10^12).
- The faster eigenvalue-only path used by the fits equals the full
  solver for all three observables, 20 random fields and strain
  scales (to 1e-9 GHz).
- `propagate_uncertainty` is exact where it should be: a fitted
  parameter returns its own error bar (to 1e-9 relative), the
  zero-field splitting at zero strain returns `sigma / sqrt(n)` (to
  1e-9 GHz), and a fixed linear combination `A x` returns
  `A C A^T` (to 1e-8 relative). For a nonlinear prediction (the qubit
  frequency at a new field) it agrees within 5 % with the spread of
  4000 parameter sets drawn from the fit's uncertainty. At a
  parameter boundary (zero strain) the slope is taken one-sided and
  is still right for a linear quantity (to 1e-6 relative), and an
  error raised by your own function reaches you instead of being
  hidden.

**Readout calibration from your histograms** (`fit_readout_histograms`,
since 0.5.0)

- Poisson limit (no spin flips, no background): the fitted `eta` is
  the mean count divided by `R tau`, and its error bar is
  `sqrt(mean / N) / (R tau)` for `N` shots (both to 1 part in 10^6).
- Bright and dark histograms in the Poisson limit: the fitted `eta`
  and background, and their full covariance, equal the closed forms
  from the two Poisson means (to 1 part in 10^6).
- Geometric limit (spin flips always end the record): the fitted
  `eta` is the mean count divided by `lam + 1`, with the geometric
  error bar `sqrt(m (1 + m) / N) / (lam + 1)` (to 1 part in 10^6).
- 300 simulated experiments of 2000 shots each, simulated from the
  counting process itself and fitted from the automatic start: the
  spread of (fit minus truth) / error bar is within 15 % of 1 for
  both `eta` and `lam`, its mean within 0.25, and the goodness-of-fit
  p-value is above 0.01 in at least 95 % of them.
- A wrong model is caught: with 20 % failed preparations among 5000
  bright shots the p-value is below 10^-6, while correctly prepared
  shots give a p-value above 0.01.
- The fit's count distributions equal those `fidelity` uses (to
  1e-12), and keep their relative accuracy far in the tail, where
  they are below 10^-17 (against log-space numerical integration, to
  1 part in 10^6).
- The automatic start returns the true `eta`, `lam` and background
  from the exact expected histogram (to 1 part in 10^6).
- The chi-squared tail probability equals `erfc(sqrt(x/2))` and
  `exp(-x/2)` for one and two degrees of freedom (to 1e-14) and the
  numerically integrated density for 3, 4, 7, 10 and 31 (to 1e-9).
- `SpinFit.residuals_ghz` equals the measured values minus
  `qubit_frequency` of the fitted parameters (to 1e-9 GHz), and
  `SpinFit.p_value` with two degrees of freedom equals
  `exp(-chi2/2)` (to 1e-14).
- A CSV file with a byte-order mark and trailing empty lines loads to
  exactly the values written.
- Error bars on predictions from a readout fit (since 0.7.0): a fitted
  parameter returns its own error bar (to 1e-9 relative), all three
  return the fit's covariance and a linear combination `A x` returns
  `A C A^T` (to 1e-8 relative), and at `eta = 1` the one-sided slope is
  still exact. In the Poisson limit the error bar of a predicted mean
  count equals the closed form `2 sqrt(m / N)` (to 1 part in 10^6).
  For the fidelity at an unmeasured window it agrees within 5 % with
  the spread over 2000 parameter sets drawn from the fit's
  uncertainty. Over 150 simulated experiments of the counting process,
  (prediction minus true fidelity) / error bar has a spread within
  20 % of 1 and a mean within 0.25 of 0.
- The tutorials run, print the numbers documented here, and land
  within 3 error bars of the simulated truth (for the lifetime
  tutorial: both lifetimes, the design's Purcell factor and coupling
  rate, and the fidelity of the simulated lifetimes).

**Lifetimes and the measured cavity budget** (since 0.8.0)

- Without background, with equal bins of width `w` and a window of 40
  lifetimes, the bin index of a count is geometric, so the maximum
  likelihood lifetime is `w / ln(1 + 1 / k_mean)` (`k_mean` the mean
  bin index) with the error bar `tau^2 (1 - p) / (w sqrt(N p))`,
  `p = e^(-w / tau)`. The fit equals both (to 1 part in 10^9 and
  10^6).
- The exact expected histogram (background, and a decay that starts
  at 0, fitted from 0.5 ns on), scaled to 10^12 counts and rounded,
  returns the true lifetime, amplitude and background (to
  1 part in 10^8).
- At the fit the Poisson score equations hold (computed from scratch
  in the test, to 1e-6 of the total count) and the fitted counts add up
  to the measured ones (to 1 part in 10^9).
- 200 simulated experiments (a 0.62 ns lifetime, 4000 decays, 400
  background counts, 16 ps bins): (fit minus truth) / error bar has a
  mean within 0.25 of 0 and a spread within 15 % of 1, and at least
  95 % of the p-values are above 0.01. Two lifetimes fitted as one give
  a p-value below 10^-6.
- `propagate_uncertainty` with a `LifetimeFit` returns the lifetime's
  own error bar (to 1e-9 relative), `sigma / tau^2` for the decay rate
  `1 / tau` (to 1e-6 relative) and `A C A^T` for a linear combination
  (to 1e-8 relative).
- `purcell_from_lifetimes` given the lifetimes of a `CavityInterface`
  design returns its `zeta`, cooperativity, `beta`, `F_C` and `g_hz`
  (to 1 part in 10^12) at Q = 50, 500 and 5000; its error bars are
  exact where a result is linear in one lifetime, and within 2 % of the
  spread of 400000 sampled inputs elsewhere, with the right
  correlation (to 0.01).

**Failed preparations** (since 0.10.0; `tests/test_preparation_error.py`)

- Against closed forms: when the bright spin almost never gives zero
  counts (Poisson mean 30) and the dark spin never gives any, a failed
  preparation is visible in every shot, and the likelihood splits into
  two binomial shares and one Poisson mean. The fitted shares, `eta`
  and their error bars equal those closed forms (to 1e-7 and 1e-6),
  with correlations below 1e-6.
- The exact expected histograms (1e12 shots per state, built from the
  count distributions that `fidelity` uses, mixed and rounded) return
  all five parameters from the automatic start (to 1e-6), in two
  cases, one with a leaking dark spin.
- 150 simulated experiments of 3000 bright and 3000 dark shots with
  overlapping histograms: (fit minus truth) / error bar has a mean
  within 0.25 of 0 and a spread within 15 % of 1 for all five
  parameters, and at least 95 % of the p-values are above 0.01.
- 20 % failed preparations among 5000 bright shots: without the share
  the p-value is below 10^-6; with it the fit passes (p above 0.01) and
  finds the 20 % within 3 error bars.
- The fidelity measured with failed preparations, computed in the test
  threshold by threshold from the mixed distributions, equals
  `fidelity(..., f0 = 1 - e_b - e_d)` (to 1e-12, same threshold), in
  three cases. The error bar of `f0` equals the closed form from the
  fit's covariance (to 1e-8 relative). Without preparation errors
  every fit is the same as before.

**The measured cavity budget with the D line** (since 0.10.0;
`tests/test_purcell_d_line.py`)

- Given the lifetimes of a `CavityInterface` design with
  `include_d_line=True`, `purcell_from_lifetimes(...,
  include_d_line=True)` returns its `zeta`, C-line cooperativity,
  `beta`, `F_C`, `g_hz` and D-line Purcell factor (to 1 part in
  10^12), at cavity linewidths of 1.6, 0.56 and 0.16 THz. At the
  revised study's design point it gives `F_C = 28.00`, where the
  default inverse gives 28.78.
- Its error bars match those built from central finite differences of
  the inverse (to 1e-6 relative) and the spread of 400000 sampled
  inputs (within 2 %, with the right correlation to 0.01).

**The readout as a jump process, and spin relaxation** (since 0.11.0;
`tests/test_jump_model.py`)

- Exact limits: without leak the jump model gives the default model's
  distributions, which come from a separate closed form (to 1e-13;
  measured 1.4e-15), and the same fidelity and means; when both spin
  states give counts at the same rate (`leak = 1`) the count is
  Poisson however often the spin changes, with and without T1 (to
  1e-13; measured 1.1e-15).
- The closed-form means against an RK4 integration of the two-state
  rate equations written in the test (to 1e-9; measured 1.2e-14), in
  four cases with leak, two with T1.
- The distributions against an RK4 integration of the
  photon-number-resolved rate equations, also written in the test
  (to 1e-9; measured 6e-14).
- Simulation of the jump process, 400 000 shots per spin state in
  three cases: the fidelity and both means within 5 standard errors
  (measured: within 1.8). For example 10's leak of 1e-4 the simulation
  lies 1.1 standard errors from the jump model and 40 from the default
  model.
- With T1 and no background or leak the fidelity has a peak, and
  `optimal_window` finds it (no window of a 400-point scan does better);
  `required_window` and `required_efficiency` return values that reach
  the target in the jump model while 0.1 % less does not; a given
  threshold returns the errors of the same distributions.
- The four-level model with T1 against an RK4 integration of its
  photon-number-resolved master equation with the relaxation jumps,
  written in the test (to 1e-7; measured 8e-15), and against the
  two-state jump model for a bright line with cyclicity 40 and
  T1 = 2 us (bright mean within 1e-3, dark mean within 1e-2 at 1 us and
  2e-3 at 3 and 20 us; measured 5e-4, 6e-3, 1.1e-3 and 2.6e-4: the
  start-up of the optical cycle, which the rate model leaves out).
  Without `t1_s` the four-level results are bit for bit the same.
- The count range of the jump model: the real generating function
  behind its Chernoff bound equals a separate matrix exponential (to
  1e-12; measured 5e-15) and the Poisson closed form for equal count
  rates; with four times the chosen range, less than 1e-10 lies beyond
  it (measured 8e-13) in six cases; a 1 ms cavity window with about
  9600 counts equals the default model without leak (to 1e-12;
  measured 1.3e-16).

**Lifetime with the instrument response** (since 0.11.0;
`tests/test_lifetime_irf.py`)

- The response kernel (a decay started at a time spread evenly over
  one bin) equals brute-force averaging over 200000 start times (to
  1e-10; measured 8e-16 to 5e-12), its slope equals central
  differences (measured 1e-10 relative), and it sums to 1.
- With the whole response in one bin, the fit from the next bin on
  equals the plain fit there (lifetime, error bar and background to
  1e-9; measured 1e-13), as it must: after that bin the model is a
  plain exponential.
- The exact expected histogram for a Gaussian-shaped response (built
  with the brute-force kernel, scaled to 1e12 counts) returns the
  lifetime, amplitude and background (to 1e-7; measured 2e-11, 9e-12
  and 4e-10).
- For a smooth Gaussian response (40 ps in 16 ps bins) the exact
  expected counts (from the closed-form distribution of a Gaussian
  start plus an exponential delay) give the lifetime to 3e-5; the
  test allows 1e-3. A plain fit from 0 without the response is off by
  200 %.
- 200 simulated experiments with that response: pull mean -0.08,
  spread 0.96 (allowed: within 0.25 and 15 %), 98 % of p-values above
  0.01.
- Decay left over from 60 earlier pulses (period 5 ns, about 8
  lifetimes) leaves the plain fit's lifetime unchanged (to 1e-8;
  measured 9e-12) and raises the amplitude by exactly
  `1 / (1 - e^(-T / tau))` (measured 2e-14).

**Inputs**

- NaN and infinite values are refused across the parameter classes,
  the cavity, readout and remote-entanglement functions (with array
  input to `polarization_rate` still accepted), and since 0.5.0 by
  `xi_pol_overlap`; a target fidelity must be a real number.
- Since 0.10.0 (`tests/test_fixes_0_10_0.py`): `xi_pol_overlap()`
  equals 2/3 (to 1e-15); a `kmax` or `n_pick` that is not a whole
  number is refused; a dark histogram with counts and no background in
  the model is named as the cause; and the reference of a spin fit
  records a `strain_scale` other than 1.
- Since 0.11.0 (`tests/test_fixes_0_11_0.py`): `field_on_circle`
  refuses a NaN or infinite angle and a negative or non-finite size,
  and a field that is not three numbers is refused with a message that
  says so (a (3, 1) column still works, with the same result).

## Corrections in earlier versions

**0.11.0 refuses two kinds of malformed field input.** No result
changes.

- `field_on_circle` returned `[nan, 0, nan]` for a NaN angle (which
  failed only later, in the solver), and for a negative size a field
  pointing the other way. It now refuses both, as `field_from_axis`
  already did.
- A field that is not three numbers stopped with NumPy's matmul error
  (two or four components) or a `TypeError` (a 3 x 3 array). It is now
  a `ValueError` that names the expected vector.

**0.10.0 fixes five small problems.** None changes a result by more
than 3 parts in 10^7.

- `xi_pol_overlap()` used the rounded angle 54.7356 degrees as its
  default, so it returned 0.66666650 instead of the documented 2/3.
  The default is now arccos(1/sqrt 3) to full precision. Any budget
  built on the default moves by less than 3 parts in 10^7: for
  example 2, `F_C` goes from 19.2918796 to 19.2918842, `eta` from
  0.61431583 to 0.61431586, and the fidelity in 50 ns from
  0.999637702 to 0.999637702 (a change of 1.3e-11). No printed number
  in this README or in the tutorials changes.
- `poisson_pmf` and `geometric_pmf` returned an empty array for a
  negative `kmax`, cut a fractional `kmax` down (2.9 gave three
  values, for k = 0 to 2), and raised `OverflowError` for an infinite
  one. They now refuse a `kmax` that is not a whole number of at least
  0. `design_fields` likewise cut `n_pick = 2.9` down to 2 points; it
  now refuses it.
- `fit_readout_histograms` with a dark histogram that has counts,
  while the background is held at 0 (`noise_rate` left at None and not
  varied), refused with a message that blamed the starting values and
  printed a model mean equal to the measured one. It now says that the
  dark histogram has counts the model cannot give, and to fit
  `noise_rate`.
- `fit_spin_parameters` at a `strain_scale` other than 1 returns the
  unscaled strain, so its parameter set reproduces the data only at
  that scale. Its `reference` did not say so; it now records the
  `strain_scale`.

**0.8.0 refuses a cyclicity or Rabi rate at a field too weak to split
the qubit.** At zero field each pair of states is exactly degenerate,
so its two states can be any pair, and the cyclicity and Rabi rate
depend on the direction from which the field goes to zero. At 1e-12 T
the pair is split by only about 100 times the round-off of the
calculation, and the states it returns are off by about a percent;
at 1e-15 T the split is below the round-off. Up to 0.7.0 both functions returned
whatever pair the eigensolver happened to pick: for the SnV- set at
53 degrees the cyclicity came out infinite at zero field, 1.1e34 at
1e-15 T and 9.06 at 1e-12 T, where the weak-field limit is 7.85, and
the Rabi rate came out 2.5 MHz at 1e-15 T instead of 5.93 MHz. Both
now refuse a pair split by less than 1e-8 of the largest energy of its
manifold (for SnV-, fields below a few microtesla). Every result at a
field that splits the pairs is unchanged.

**0.7.0 refuses a cavity whose Purcell factor is below 1.** For a
large-volume resonator, for example Q_L = 1000 and V = 100
`(lam/n)^3`, the ideal Purcell factor `F_max = (3 / 4 pi^2) Q / V` is
0.760. Then `F_C = 1 + (F_max - 1) xi` is below 1, and the share of
photons in the cavity mode, `a (F_C - 1) / zeta`, is negative. 0.6.0
returned `beta = eta = -0.0281` and `g_hz = NaN` there, and
`require_valid()` then blamed weak coupling. `CavityInterface` now
refuses with a message that names `F_max`. With no overlap
(`xi_pos = 0`) nothing changes, and `beta_form="transition"` is
unchanged. Every result with `F_max >= 1` is unchanged.

Also in 0.7.0: a NaN or infinite `strain_scale` gave NumPy's
"Eigenvalues did not converge", and a NaN Rabi drive gave a NaN rate.
Both are now refused with a message that names the input.

**0.6.0 changed what counts as a photon into the cavity mode.** The
coupled line decays `F_C` times faster with the cavity than without
it (Lee et al., arXiv:2511.05740, Eq. 2). Only the added part,
`F_C - 1`, goes into the cavity mode. Up to 0.5.0, `beta`, `g` and the
cooperativity used `F_C`, so they counted the line's normal emission
as cavity photons. With no overlap at all, `beta` was 0.342 instead
of 0. For the design point of example 2, `beta` drops from 0.909 to
0.862, `eta` from 0.648 to 0.614, `g` from 7.52 to 7.32 GHz and the
cooperativity from 6.60 to 6.26. The fidelity of the test suite's
design point drops from 0.9813 to 0.9802 (best of four windows). The
Purcell factor, lifetime, linewidth and cyclicity do not change.
`beta_form="transition"` gives the old numbers.

**0.5.0 fixed two problems in the inverse readout tools.** Both only
changed answers in edge cases; every other result is unchanged.

- `required_window` scans 60 windows, each about 31 % longer than the
  last, and refused when none of them reached the target. But the
  fidelity can peak between two of them. For the confocal readout of
  example 3 the best grid value is 0.8757 (at 18.7 us), while the
  true peak is 0.8763 (at 16.8 us), so a target of 0.876 was refused
  as unreachable. The function now searches finely around the best
  grid point before refusing, and returns 15.52 us for that target.
- `required_efficiency` started its search at `eta = 1e-6` and
  returned 1e-6 whenever that already reached the target, instead of
  the smallest efficiency. For cyclicity 10^6, a 0.1 s window and a
  target of 0.7 it returned 1e-6; the closed form, and now the
  function, give 6.668e-7.

**0.4.0 fixed four problems in the readout model and the inputs.**

- `fidelity` left the detector background (`noise_rate`) out of the
  bright spin's counts, although detector dark counts and stray light
  do not depend on the spin, and this package's own `readout_counts`
  includes them in the bright mean.
  Background counts can only help the bright state pass the
  threshold, so the old fidelity was too low, sometimes badly: with
  150 signal counts on 200 background counts it returned 0.500
  instead of 0.999998.
- The dark switch-on channel was a 24-point sum over switch times and
  was added to the background error and capped at 1. When the switch
  happens early in the window the sum missed most of it: for the
  confocal readout with `leak = 0.01` (example 3) 0.3.1 gave 0.718,
  while the model's exact value and a Monte Carlo simulation give
  0.500. It is now evaluated exactly and combined with the background
  exactly.
- The mean bright count `eta (Lambda + 1)(1 - exp(-Gp tau))` lost
  digits for very large cyclicity (relative error 6e-5 at 10^15); it
  now uses `expm1`.
- NaN or infinite inputs could pass silently and give NaN or infinite
  results (for example a NaN spin-orbit constant, `purcell_max(nan,
  1)`, `entanglement_rate(inf, 0.5)`), and `CavityInterface` with
  `Q = 0` stopped with a `ZeroDivisionError`. These are now refused
  with a clear message. `required_window` returned 1 ns whenever the
  target was already reached at 1 ns; it now finds the shorter window.

What changed in numbers: see the "Behavior changes" note in
[CHANGELOG.md](../CHANGELOG.md). With no background and no leak every
result is unchanged.

**0.3.1 fixed three problems found in a review of 0.3.0.**

- `CavityInterface.g_hz` mixed units: it multiplied the cavity
  linewidth in Hz by the decay rate in 1/s, which made the reported
  coupling rate (`g_hz`, and `g_mhz` in `summary()`) too large by
  `sqrt(2 pi)`, about 2.5 times, and made the weak-coupling check
  refuse some designs it should have accepted. It now uses the decay
  linewidth in Hz, `gamma / (2 pi)`, as the bad-cavity check already
  did. The Purcell factor, efficiencies, lifetime, cyclicity and
  cooperativity are unchanged. If you used `g_hz` or the
  `weak_coupling` verdict from 0.3.0 or earlier, please re-check them.
- `readout_counts` accepted a negative `leak` or `noise_rate` and
  returned a negative dark count; it now refuses them, as `fidelity`
  already did.
- The readout functions accepted an infinite window, decay rate or
  saturation parameter (for example `fidelity` returned NaN for
  `tau = inf`); they now refuse non-finite values with a clear message.

Also in 0.3.1: the CI matrix now includes Python 3.10, and a CI job
tests the oldest allowed dependencies.

The full history is in [CHANGELOG.md](../CHANGELOG.md).
