# What is in the package

## Cited parameter sets

No physical number is made up, and none is accepted without a source:
the `reference` field of both parameter classes (`SpinParameters`,
`EmissionBudget`) is mandatory, and the package refuses an empty or
too-short one.

- `snv_rosenthal2023()` + `snv_emission()`: the SnV- device values of
  Rosenthal et al., PRX 13, 031022 (2023) (Table I) with the
  Thiering-Gali quenching factors (Thiering & Gali, PRX 8, 021063
  (2018)), and the emission budget of arXiv:2403.13110 (lifetime
  4.5 ns, quantum efficiency 0.8) / Goerlitz et al., New J. Phys. 22,
  013048 (2020) (Debye-Waller factor 0.57) / Lee et al.,
  arXiv:2511.05740 (branching ratio 0.75, zero-phonon line 619 nm). Checked against measurement in the tests
  with no fitted numbers: the 902.98 GHz splitting, the 3.677 GHz qubit
  frequency, the cyclicity landscape (8.6 at 53 degrees, 2244 near
  alignment), and a Rabi rate on the MHz scale (tolerances in
  [How the results are checked](checks.md)).
- `siv_hepp2014()`: the unstrained SiV- splittings (50 and 260 GHz,
  zero-phonon line 737 nm) of Hepp et al., PRL 112, 036405 (2014).
  Strain and orbital quenching are sample-specific and deliberately
  not shipped (set to zero); the reference string says so.
- `gev_bhaskar2017()`: the measured GeV- splittings (152 and
  981 GHz, zero-phonon line 602 nm) of Bhaskar et al., PRL 118,
  223603 (2017), with the same deliberate omissions as SiV- (Siyushev
  et al., PRB 96, 081201(R) (2017) measured 170 GHz on a strained
  emitter): strain and quenching are your sample's numbers, and
  `vacspin.lab` exists to fit them.

For SiV- and GeV- the default orientation is the `<111>` axis of a
`(001)`-oriented sample; pass `theta_rad` and `phi_rad` to change it.
No emission budget ships for SiV- or GeV-; build an `EmissionBudget`
from your own cited numbers.

The lead-vacancy (PbV-) center is documented but not shipped, on
purpose: its ground splitting is measured (about 3900 GHz; Wang et
al., ACS Photonics 8, 2947 (2021), confirmed by Chen et al.,
arXiv:2605.27841 (2026)), but no verified measured excited-state
splitting was available, and this package does not ship half a
parameter set. For PbV-, or your own sample of any center, fill in
`SpinParameters` and `EmissionBudget` from your measurements or the
literature; the provenance travels with every prediction.

Each function's docstring (`help(vacspin.cyclicity)`, for example)
gives its inputs, units and conventions.

**Parameter sets** (`vacspin.params`)

- `SpinParameters`: spin-orbit constants `lam_g`, `lam_e`, strain
  `ups_g`, `ups_e`, orbital and spin Zeeman factors `f_g`, `f_e`,
  `delta_g`, `delta_e`, the axis angles `theta_rad`, `phi_rad`, and a
  required `reference`.
- `EmissionBudget`: lifetime `tau0_s`, quantum efficiency `eta_q`,
  zero-phonon fraction `eta_dw`, branching ratio `eta_br`, zero-phonon
  wavelength `zpl_nm`, and a required `reference`; `gamma0` and
  `radiative_fraction` are derived from them.
- `snv_rosenthal2023`, `snv_emission`, `siv_hepp2014`,
  `gev_bhaskar2017`: the cited sets above.

**Spin Hamiltonian** (`vacspin.hamiltonian`; Rosenthal et al., PRX 13,
031022 (2023), Appendix B)

- `h_manifold`: the 4 x 4 Hamiltonian of one manifold (spin-orbit +
  strain + spin and orbital Zeeman), with the field in the center's
  frame.
- `lab_to_spin`: rotates a lab-frame vector into the center's frame.
- `solve`: energies and eigenvectors of both manifolds at a
  lab-frame field; `strain_scale` multiplies the strain (a
  strain-tuning knob).
- `qubit_frequency`: the splitting of the lowest ground pair.
- `zero_field_splitting`: the closed form `sqrt(lam^2 + 4 (Ux^2 +
  Uy^2))`.
- `qubit_frequency_perpendicular`: the approximate formula
  `2 gamma B_perp ups / Delta` for a purely sideways field (Eq. B9),
  valid for small fields; use `qubit_frequency` for anything
  quantitative.
- `GAMMA_GHZ_PER_T`: the gyromagnetic ratio, 28.0 GHz/T.

**Transitions** (`vacspin.transitions`)

- `transition_strength`, `transition_table`: one or all 16
  transition strengths, and their energies.
- `cyclicity`: the cyclicity of the lowest ground state on the lower
  (`manifold="lower"`) or upper excited pair; infinite when the
  spin-flip line is exactly dark. Since 0.8.0 it refuses a field too
  weak to split the qubit pair or the excited pair (see
  [When it refuses](limits.md#when-it-refuses-and-why)).
- `rabi_rate`: the microwave Rabi rate (GHz) for a drive field;
  `full_zeeman=True` adds the orbital and anisotropy Zeeman terms to
  the drive. Since 0.8.0 it refuses a static field too weak to split
  the qubit pair.
- `field_from_axis` (new in 0.9.0): a field of given size at a given
  angle from the center's symmetry axis and azimuth around it.
- `field_on_circle`: a field of given size at an angle in one lab
  plane.

**Cavity** (`vacspin.cavity`; decay-rate budget of Lee et al.,
arXiv:2511.05740)

- `purcell_max`: the ideal Purcell factor `(3 / 4 pi^2) Q / V`.
- `lorentzian_suppression`: how much a transition detuned from the
  cavity is enhanced less: `1 / (1 + (2 Q delta / f_cav)^2)`.
- `xi_pol_overlap`: the polarisation overlap of a `<111>` dipole
  with an in-plane cavity field.
- `exact_emission(g_hz, kappa_hz, gamma_hz, lambda0=None,
  omega_q_hz=None, delta_hz=0.0, window_s=None, times_s=None)` (new in
  0.12.0, `vacspin.cqed`): where one excitation goes, at any coupling,
  from the exact one-excitation equations of the emitter, the cavity
  and the spin-flip line: `p_cavity`, `p_free`, `p_flip_cavity`,
  `p_flip_free`, `p_flip`, `cyclicity`, `mean_time_s`,
  `strong_coupling`, and within a window or at given times
  `p_cavity_window`, `p_flip_window`, `rate_cavity`.
  `CavityInterface.exact()` runs it with the interface's numbers and
  adds `eta_exact` (example 12).
- `CavityInterface`: the full budget, with `f_max`, `f_c` (Purcell factor
  of the coupled line), `f_c2` (of the detuned spin-flipping partner),
  `zeta` (lifetime shortening), `gamma_cav`, `tau_cav_s`, `beta`,
  `eta`, `lambda_cav` (cavity-boosted cyclicity), `kappa_hz`, `g_hz`,
  `cooperativity`, the `validity` checks, `require_valid()` and
  `summary()`. An optional `delta_partner_hz` adds the Purcell factor
  of a competing same-spin line and a check that the cavity is
  narrower than their spacing. With `include_d_line=True` (new in
  0.9.0) that line is the D line, and its cavity-added emission
  `eta_q eta_DW (1 - eta_BR) (F_D - 1)` (`d_term`) is added to `zeta`,
  `gamma_cav`, `beta` and `eta`, as in the source study's Eq. 1.
  `beta_form="transition"` gives the `beta`, `g` and cooperativity of
  version 0.5.0 and earlier.
- `purcell_from_lifetimes` (new in 0.8.0): the same budget measured
  instead of designed: from the lifetime with the cavity tuned away and
  the lifetime on resonance (numbers with error bars, or two
  `LifetimeFit` results) it gives the lifetime shortening `zeta`, the
  cooperativity `C = zeta - 1` and `beta = C / (1 + C)`; with an
  `EmissionBudget` also the Purcell factor `F_C = 1 + C / a` (`a` the
  radiative fraction), and with the cavity linewidth `kappa_hz` also
  the coupling rate `g_hz`. Each comes with its error bar and the full
  covariance. With `include_d_line=True` and `delta_partner_hz` (new in
  0.10.0) it is the exact inverse of `CavityInterface(...,
  include_d_line=True)`: part of the shortening is then D-line
  emission, `F_C = 1 + (zeta - 1) / (a + b L)` with
  `b = eta_q eta_DW (1 - eta_BR)` and `L` the cavity's Lorentzian at
  the D line, and it also returns `f_partner` (the D line's Purcell
  factor).

**Readout** (`vacspin.readout`; Rosenthal et al., arXiv:2403.13110,
Appendix A)

- `polarization_rate`: how fast the bright record ends through spin
  flips.
- `readout_counts`: mean bright and dark counts in a window.
- `fidelity_threshold1`: the closed-form fidelity at a threshold of
  one photon (Eq. A20).
- `fidelity`: the fidelity at the best whole-number threshold, from
  the full count distributions of both spin states: the bright one
  (spin flips end its record) plus background, and the dark one
  (background, `leak`, and the switch-on channel, evaluated exactly).
  Besides `fidelity` and `threshold` it returns `n_bright` (mean signal
  count), `n_dark` (mean background plus leak count),
  `n_bright_total` and `n_dark_total` (the means of the two full
  distributions) and `truncation_bound` (a guaranteed bound, at most
  1e-9, on the error from tracking a finite number of counts). Since
  0.8.0 it also returns `error_bright` (the chance that a bright shot
  gives fewer counts than the threshold) and `error_dark` (the chance
  that a dark shot reaches it), and `threshold=N` gives the fidelity at
  the threshold your experiment uses instead of the best one. Since
  0.11.0 `repeated_flips=True` treats the spin as a two-state jump
  process with any number of changes in the window (example 10), and
  `t1_s` adds spin relaxation to it; the distributions then come from
  the generating function of the jump process, inverted by a discrete
  Fourier transform, and the two means are exact closed forms.
- `required_efficiency`, `required_window`: the smallest efficiency
  or shortest window that reaches a target fidelity. Like
  `optimal_window`, both take `repeated_flips` and `t1_s` since
  0.11.0.
- `optimal_window` (new in 0.7.0): the window with the highest
  fidelity, when the fidelity rises and then falls again (background or
  leak). Returns the `fidelity` result at that window plus `tau`. It
  scans 80 windows from `tau_min` to `tau_max` (1 ns to 10 ms by
  default) and refines the best one; each window costs one `fidelity`
  call, so a long `tau_max` with a bright cavity readout (thousands of
  counts) takes a few seconds.
- `poisson_pmf`, `geometric_pmf`: the two limiting count
  distributions (no spin flips; flips always end the record).

**Four-level readout** (`vacspin.fourlevel`, new in 0.9.0; the
four-level model of the revised source study)

- `c_line(params, b_lab)` and `CLine`: the four C-line transitions
  (A1, B2 spin-conserving; A2, B1 spin-flipping) at a field and strain:
  `strengths` (2 x 2), `w_q_ghz`, `w_e_ghz`, `detuning_b2_ghz`,
  `lam_a`, `lam_b`, `delta_g_ghz`.
- `four_level_counts`: the exact detected-count distributions of the
  bright and the dark spin, from the four-level master equation by
  full counting statistics, with optional extra homogeneous width,
  quasi-static spectral diffusion, laser detuning and background.
- `fidelity_four_level`: the fidelity at the best (or a given)
  threshold from those distributions, with `n_bright`, `n_dark`,
  `error_bright`, `error_dark`, and the preparation factor `f0`.
- Since 0.11.0 both take `t1_s`: ground-state spin relaxation, as
  jumps between the two ground states at `1 / (2 T1)` each way that
  emit no photon.

**Remote entanglement** (`vacspin.remote`; Barrett and Kok, PRA 71,
060310(R) (2005))

- `barrett_kok_success`: success probability per attempt,
  `(1/2) eta_A eta_B`.
- `entanglement_rate`: attempt rate times that probability.

**Your own sample** (`vacspin.lab`)

- `parameter_information`: before measuring, is the plan
  identifiable, and what error bars would it give?
- `design_fields`: the most informative subset of candidate points.
- `fit_spin_parameters`: fit any of the ten spin parameters to your
  measured frequencies; returns a `SpinFit` with `params` (a ready
  `SpinParameters` whose `reference` records the fit and the base set),
  `values`, `sigma`, `cov`, `chi2`, `chi2_dof` and more. Since 0.5.0 it
  also has `p_value` (the goodness of fit) and `residuals_ghz`
  (measured minus fitted values).
- `propagate_uncertainty`: after fitting, the value and error bar
  (and covariance) of any quantity computed from the fitted
  parameters, by first-order error propagation. Since 0.7.0 it also
  takes a `ReadoutFit`; your function then receives a dict with the
  keys `eta`, `lam` and `noise_rate`, for example to get the error bar
  of the fidelity at a window you have not measured. Since 0.8.0 it
  also takes a `LifetimeFit` (keys `tau_s`, `amplitude`,
  `background_rate`).
- `save_observations_csv`, `load_observations_csv`: a plain CSV
  format for observation records (columns `kind, bx_t, by_t, bz_t,
  value_ghz` and optionally `sigma_ghz`). Since 0.5.0 the loader also
  reads files that a spreadsheet saved as "CSV UTF-8" (with a
  byte-order mark) and skips empty lines.
- `fit_readout_histograms` (new in 0.5.0): fit `eta`, `lam` and
  `noise_rate` (any subset) to your bright and dark photon-count
  histograms by maximum likelihood; returns a `ReadoutFit` with
  `values`, `sigma`, `cov`, `log_likelihood`, and a Pearson goodness
  of fit (`chi2`, `chi2_dof`, `p_value`, after pooling count bins until
  each expects at least 5 shots). Since 0.10.0 `vary` can also hold
  `prep_error_bright` and `prep_error_dark`, the shares of shots in
  which the spin started in the other state (example 9), and
  `ReadoutFit.f0` gives the matching `f0`, `1 - prep_error_bright -
  prep_error_dark`, for `fidelity`.
- `fit_lifetime_histogram` (new in 0.8.0): fit the excited-state
  lifetime to a time-resolved photon histogram (time-correlated single
  photon counting), with a constant background, by Poisson maximum
  likelihood. Returns a `LifetimeFit` with `tau_s`, `sigma_tau_s`,
  `values` (`tau_s`, `amplitude`, `background_rate`), `sigma`, `cov`
  and a Pearson goodness of fit (`chi2`, `chi2_dof`, `p_value`, after
  pooling bins until each expects at least 5 counts). `t_start` fits
  only the bins after a given delay, to leave out the excitation pulse
  and the detector's timing response; `background=False` holds the
  background at zero. Since 0.11.0 `irf=` takes the instrument
  response measured on the same (equal) bins and fits the decay
  convolved with it, so the whole histogram can be fitted (example 11).

`__version__` gives the installed version.
