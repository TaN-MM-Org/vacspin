# Limits, and when it refuses

## When it refuses, and why

`vacspin` raises an error instead of guessing when:

- a parameter set has no real `reference` (fewer than 8 characters), a
  number that is not finite (NaN or infinity), a spin-orbit constant
  that is not positive, a negative strain, a lifetime or wavelength
  that is not positive and finite, or an efficiency outside (0, 1];
- the magnetic field is not finite, `strain_scale` is negative or (since
  0.7.0) not finite, a Rabi drive field is not finite (since 0.7.0), or
  the sideways field given to `qubit_frequency_perpendicular` is
  negative or not finite;
- a manifold or field-plane name is unknown;
- a cavity's `Q` or `V` is not positive and finite, an efficiency or
  overlap is outside [0, 1], the bare cyclicity is not finite and
  positive, or the qubit frequency or `delta_partner_hz` is not
  positive and finite, or `beta_form` is not `"purcell"` or
  `"transition"`; since 0.7.0 also a cavity whose ideal Purcell factor
  `F_max` is below 1 (`Q / V` below `4 pi^2 / 3`, about 13.2) when the
  emitter overlaps the mode, with the default `beta_form`;
- `require_valid()` finds the interface outside the bad-cavity,
  weak-coupling or spin-selective regime (and, when
  `delta_partner_hz` is given, the partner-selectivity condition); it
  names every failed condition;
- a readout input is out of range: `eta` outside [0, 1], a cyclicity
  that is not finite and positive, a decay rate, window or saturation
  parameter that is not positive and finite, a `leak` or `noise_rate`
  that is negative or not finite, `f0` outside (0, 1], or mean counts
  that are negative or not finite;
- `fidelity` would need count distributions wider than 2^18 = 262144
  counts to stay within its 1e-9 accuracy bound (a very long window
  with a very high background);
- a target fidelity is outside (0.5, 1), or cannot be reached (by any
  efficiency up to 1, or any window up to `tau_max`, which must be
  finite and longer than 1 ns); the message gives the best value found;
- a detection efficiency is outside [0, 1] or the attempt rate is not
  positive and finite (remote entanglement);
- in `vacspin.lab`: an unknown observable kind or parameter name, a
  repeated or empty `vary`, fields of the wrong shape or not finite,
  measurement errors that are not positive, too few observations for
  the parameters (and, without `sigmas_ghz`, for an error scale), a
  design that cannot tell the parameters apart, an `n_pick` outside
  its range, a fit that does not converge (`RuntimeError`), a CSV
  file with a wrong header, a short row, a non-numeric value or no
  data, or (in `propagate_uncertainty`) a function that returns a
  non-finite value or slope;
- in `fit_readout_histograms`: a histogram that is not a 1-D array of
  whole numbers of shots, or holds fewer than 10 shots; an unknown or
  repeated name in `vary`; a fixed `eta` or `lam` without a value; a
  bright mean count not above the background; a background to fit with
  no dark counts, or with neither a dark histogram nor a starting
  value; starting values that give zero probability to an observed
  count; parameters the histograms cannot tell apart; a fitted value
  whose error bar is more than a quarter of the value; a best fit at
  `eta = 1`; or a fit that does not converge (`RuntimeError`);
- a target fidelity that is not a real number (since 0.5.0, for
  example the string `"0.9"`), or a polarization angle in
  `xi_pol_overlap` that is not finite;
- in `optimal_window` (since 0.7.0): no peak inside the range (the
  fidelity at `tau_max` is within 1e-9 of the best found, as without
  background and leak, where it never falls; or the best is at
  `tau_min`), `eta = 0`, or `tau_min` and `tau_max` that are not
  finite with `0 < tau_min < tau_max`;
- in `propagate_uncertainty` with a `ReadoutFit`: a function that
  returns a non-finite value or slope, or a covariance that does not
  match the fitted parameters;
- in `cyclicity` and `rabi_rate` (since 0.8.0): a field too weak to
  split the qubit pair (and, for `cyclicity`, the excited pair it
  uses), that is, split by less than 1e-8 of the largest energy of its
  manifold. Then the two states of the pair are set by round-off, not
  by the field. At zero field this always happens, and for a center
  without strain or orbital terms (the SiV- and GeV- sets) also in a
  field perpendicular to its axis. For the SnV- set it happens below a
  few microtesla (at most 6 uT for fields in the lab x-z plane);
- in `fidelity` (since 0.8.0): a `threshold` that is not a whole
  number of counts from 1 to 2^18;
- in `fit_lifetime_histogram` (since 0.8.0): counts that are not a 1-D
  array of whole numbers; bin edges that are not finite and strictly
  increasing, or not one more than the counts; fewer than 10 counts, or
  too few bins for the fit to have a spare degree of freedom; a
  `t_start` or `tau_start` that is not a finite number (and a positive
  one, for `tau_start`); no counts above the background; a best fit
  whose background ends at zero (refit with `background=False`); a
  lifetime that runs below 1e-3 of the narrowest bin or above 1000
  times the fitted window, or an amplitude that runs to zero (no decay
  this fit can measure); a lifetime or amplitude whose error bar is
  more than a quarter of the value; parameters the histogram cannot
  tell apart; or a fit that does not converge (`RuntimeError`);
- in `purcell_from_lifetimes` (since 0.8.0): a lifetime that is not
  positive and finite, an error bar that is negative or not finite, an
  error bar given together with a `LifetimeFit` (which carries its
  own), a cavity lifetime that is not shorter than the reference
  lifetime, a `budget` that is not an `EmissionBudget`, a `kappa_hz`
  that is not positive and finite, or a cooperativity whose error bar
  is more than a quarter of its value (first-order error bars are then
  not reliable).
- in `CavityInterface` (since 0.9.0): `include_d_line` that is not
  True or False, or True without `delta_partner_hz` or with
  `beta_form="transition"`;
- in `c_line` (since 0.9.0): a field that does not split the qubit
  doublet or the lower excited doublet, or a C line with no strength
  into one of the excited states;
- in `four_level_counts` and `fidelity_four_level` (since 0.9.0): an
  input that is not a `CLine`, `gamma`, `tau` or `s` not positive and
  finite, `eta` outside [0, 1], a background, extra width or spectral
  diffusion that is negative or not finite, a laser detuning that is
  not finite, `f0` outside (0, 1], a `threshold` that is not a whole
  number of at least 1, count distributions that could need more than
  2^16 = 65536 counts, distributions that do not sum to 1 within 1e-8
  (round-off out of control), or a spectral-diffusion average that has
  not converged on 1025 points;
- in `field_from_axis` (since 0.9.0): a negative or non-finite field
  size, or a non-finite angle;
- in `fit_readout_histograms` (since 0.10.0): a preparation error that
  is not a number in [0, 0.5), a varied one that starts at 0 or runs to
  0 during the fit (the histograms show no failed preparations), and a
  varied `prep_error_dark` without a dark histogram;
- in `purcell_from_lifetimes` (since 0.10.0): `include_d_line` that is
  not True or False, or True without `budget`, `kappa_hz` or
  `delta_partner_hz`, or with a `delta_partner_hz` that is not positive
  and finite;
- in `poisson_pmf` and `geometric_pmf` (since 0.10.0): a `kmax` that
  is not a whole number of at least 0, and in `design_fields` an
  `n_pick` that is not a whole number;
- in `fidelity`, `optimal_window`, `required_window` and
  `required_efficiency` (since 0.11.0): `repeated_flips` that is not
  True or False, a `t1_s` that is not a positive, finite time, a
  `t1_s` without `repeated_flips=True`, and, with `repeated_flips=True`,
  count distributions that could need more than 2^18 counts; in
  `four_level_counts` and `fidelity_four_level`, a `t1_s` that is not a
  positive, finite time;
- in `fit_lifetime_histogram` (since 0.11.0): an `irf` that is not one
  finite, non-negative number per bin with a positive sum, bins of
  unequal width together with `irf`, and counts before the response
  starts when the background is held at 0;
- in `field_on_circle` (since 0.11.0): an angle that is not finite, or
  a field size that is negative or not finite; and wherever a field is
  given (since 0.11.0): a field that is not three numbers.

## Limits

- **No photonic device design.** The cavity's Q, mode volume and
  out-coupling are inputs you simulate or measure; the companion
  study's pipeline shows how.
- **The photon budget is bad-cavity; the exact emission is not.** The
  budget of `CavityInterface` and the readout model are the two-level
  bad-cavity treatment, and `require_valid()` refuses the
  strong-coupling regime rather than describing it wrongly. Its
  thresholds are fixed factors: decay linewidth below a tenth of the
  cavity linewidth, `g` below a tenth of the cavity linewidth, and
  decay linewidth below a fifth of the qubit frequency. Since 0.12.0
  `exact_emission` (and `CavityInterface.exact()`) solves where one
  excitation goes at any coupling: the share of photons through the
  cavity, the cyclicity and the emission profile. It is a
  one-excitation model of the decay after an excitation, not of a
  driven readout: the readout functions still take a rate and an
  efficiency, and in strong coupling the exact `eta_exact` and the
  inverse mean emission time are the closest inputs, not an exact
  readout model. It assumes the flip line has the same Debye-Waller
  and branching factors as C (so `g_f = g / sqrt(lambda0)`), leaves
  out the D line and other cavity modes, and treats the emitter as a
  two-level system per channel (no saturation of the coupled
  transition, which holds for one excitation).
- **The default readout model takes two shortcuts.** Both count
  distributions are evaluated exactly within it, but once a bright
  spin has flipped to dark it produces no leak counts and cannot
  switch back on, and a dark spin's leak counts are counted for the
  whole window even after it has switched on. Since 0.11.0
  `repeated_flips=True` removes both (example 10). The difference is
  not always small: for example 3's confocal readout with
  `leak = 1e-4` the default gives 0.722 and the jump model 0.752,
  which a simulation confirms. Use `repeated_flips=True` when there is
  leak and the window holds spin flips. Without leak both give the
  same result. The jump model refuses a window whose mean count is
  near 10^4 or more (its count range, set by a Chernoff bound, stops at
  2^18), where the default model still works; with a bright cavity
  readout, give `optimal_window` a `tau_max` that keeps the counts
  below that. `fit_readout_histograms` uses the default model, which
  is the same as the jump model for its default `leak = 0`. The
  `nt_switch` argument of `fidelity` is ignored since 0.4.0.
- **Leak counts belong to the dark spin only.** In `fidelity` the
  bright spin gets the background (`noise_rate`) but no `leak`
  counts, because the leak is off-resonant scattering of the dark
  spin. `readout_counts` keeps the simpler bookkeeping of its source
  and adds the whole dark mean, leak included, to the bright mean, so
  with `leak > 0` its bright mean exceeds `fidelity`'s
  `n_bright_total` by exactly `eta leak R tau` (example 3 with
  `leak = 0.01`: 4.3176 against 4.2166). With `leak = 0` they agree.
- **The D line counts only with `include_d_line=True`.** By default
  `zeta`, `beta` and `eta` count only the coupled line, as before 0.9.0.
  In a very broad cavity the D line is enhanced too: at the revised
  study's design point (D line 0.90 THz from a 0.56 THz wide cavity,
  `F_D = 3.4`) the default leaves the decay 10.23 times faster instead
  of 10.50, and `beta` at 0.902 instead of 0.905.
- **The two-state model has no input for light the dark spin scatters
  through its own line (B2).** `leak` in `fidelity` is excitation that
  switches the dark spin on, as excitation through the spin-flipping
  line A2 does. Once the optical line is Purcell-broadened, most of the
  dark spin's light comes instead through B2, which leaves the spin
  dark. Use `fidelity_four_level` there. Do not put the B2 excitation
  into `leak`: every such excitation would then switch the spin on,
  and the fidelity comes out far too low (example 8).
- **The four-level model assumes a broad cavity.** All four C-line
  transitions get the same total decay rate `gamma`, which needs a
  cavity linewidth far above the C-line splittings (a few GHz). The
  laser couples to each line with a real, positive Rabi frequency
  scaled by its polarization-summed strength (no dipole phases or
  per-line polarization), as in the source study. Since 0.11.0 it can
  include ground-state spin relaxation (`t1_s`); it leaves out
  charge-state jumps, and it always calls the spin prepared in `|dn>`
  bright. Its cost grows with
  the counts: a window that could hold more than 65536 counts is
  refused, and a 100 ns window at the study's design point takes about
  0.1 s. Spectral diffusion multiplies the cost by the number of grid
  points it needs: about 1.5 s at 0.1 GHz and 25 s at 2 GHz FWHM for
  that window.
- **The measured cyclicity near alignment depends on alignment.** At
  the nominal angles the model gives a much lower cyclicity than the
  measured 2244; see example 1.
- **Spin coherence times.** Since 0.11.0 the spin relaxation time T1
  is an input of both readout models (`t1_s`), with equal rates in
  both directions, which needs a temperature well above `h f_q / k_B`.
  Its value is a measurement of your sample; none ships. The coherence
  time T2 is not part of any model here.
- **SiV- and GeV- ship without strain, quenching or emission budget**;
  supply or fit your own.
- **The readout calibration** (`fit_readout_histograms`) holds
  `gamma`, `s`, `tau` and `leak` fixed, and its error bars are
  large-sample error bars: they assume many shots, and the fit
  refuses a parameter whose error bar exceeds a quarter of its value.
  It describes the same two-state counting model as `fidelity`. Since
  0.10.0 it can add failed preparations, one share per histogram, each
  below 0.5 and the same for every shot of that histogram. Other
  effects outside the model (detector dead time, drifts during the
  run, a preparation error that changes from shot to shot in some
  other way) still show up only as a small `p_value`, not as a
  correction. The refusal of poorly determined values also means that
  a share only a few error bars above zero is refused about as often as
  it is fitted, so the shares that are reported lean high in that
  case.
- **The `lab` fits** use a local Levenberg-Marquardt search (a standard
  step-by-step least-squares method) from your starting set; the error
  bars assume independent Gaussian measurement errors, and the greedy
  design is a heuristic. `propagate_uncertainty` is first-order: when
  an error bar is large compared with the scale on which the predicted
  quantity curves (or reaches a boundary such as zero strain), sample
  the fit's uncertainty instead.
- **Lifetime fits** (`fit_lifetime_histogram`, since 0.8.0) fit one
  exponential decay plus a constant background. Without `irf` they do
  not model the instrument response (start the fit after it with
  `t_start`). With `irf` (since 0.11.0) the response is taken as
  constant within each bin, must share the decay's timing (an offset
  between the two is not fitted), and its own noise is not carried
  into the error bars. They assume that each bin count is Poisson (no
  pile-up: keep the detection probability per pulse small). Decay left
  over from earlier pulses does not change the plain fit's lifetime as
  long as the fitted bins lie within one pulse period (it only adds to
  `amplitude`; tested); with `irf` it should be negligible at the start
  of the histogram. The error bars are large-sample error bars. Two
  lifetimes, or a background that is not flat, show up as a small
  `p_value`.
- **`purcell_from_lifetimes`** (since 0.8.0) reads the whole
  shortening of the lifetime as Purcell enhancement on the coupled
  line, or, with `include_d_line=True` (since 0.10.0), on the coupled
  line and the D line in the ratio that the cavity's Lorentzian sets.
  It knows no other decay channel the cavity could speed up. The
  reference lifetime must be that of the same emitter with the cavity
  tuned away; anything else that changes between the two measurements
  is counted as cavity effect. The error bars of the lifetimes and of
  the cavity linewidth are taken as independent, and the propagation
  is first-order.
- **`optimal_window`** finds the highest peak it sees on an 80-point
  scan and refines it. The fidelity is the larger of smooth curves (one
  per threshold), so it can have more than one local peak; a narrow
  peak between two scan points could be missed. Its error bar from
  `propagate_uncertainty` is first-order, like every other one here.
