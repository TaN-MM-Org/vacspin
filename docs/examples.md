# Examples

Each example below runs as written, and the output shown is what it
printed with vacspin 0.11.0. Examples 1 to 9 print the same as with
0.10.0 (examples 1 to 7 also the same as with 0.6.0 to 0.9.0, and
example 8 the same as with 0.9.0). The cavity, detector, attempt-rate and
noise values are illustrative, not a recommended design; the center's
parameters come from the cited sets described in
[Cited parameter sets](reference.md#cited-parameter-sets).

## 1. The spin model: splittings, qubit frequency, cyclicity

```python
import vacspin as vs

spin = vs.snv_rosenthal2023()          # cited SnV- parameter set
print(spin.reference)

# Zero-field splittings of the ground and excited manifolds (GHz)
print(f"ground splitting:  {vs.zero_field_splitting(spin.lam_g, spin.ups_g):.2f} GHz")
print(f"excited splitting: {vs.zero_field_splitting(spin.lam_e, spin.ups_e):.2f} GHz")

# Qubit frequency at 125 mT, 147 degrees in the lab x-z plane
b = vs.field_on_circle(147.0, 0.125)   # lab-frame field vector in tesla
print(f"qubit frequency:   {vs.qubit_frequency(spin, b):.3f} GHz")

# Cyclicity (photons per spin flip, roughly) at two field angles, 180 mT
for angle in (53.0, 147.0):
    lam = vs.cyclicity(spin, vs.field_on_circle(angle, 0.180))
    print(f"cyclicity at {angle:.0f} deg: {lam:.1f}")
```

```
Rosenthal et al., PRX 13, 031022 (2023), Table I (device values); quenching: Thiering & Gali, PRX 8, 021063 (2018)
ground splitting:  903.00 GHz
excited splitting: 2999.99 GHz
qubit frequency:   3.640 GHz
cyclicity at 53 deg: 7.9
cyclicity at 147 deg: 158.5
```

The measured values for this device are a 902.98 GHz ground splitting,
a 3.677 GHz qubit frequency at this field, and a cyclicity of 8.6 at
53 degrees. The model gets these with no fitted numbers; the tests
hold it to 0.2 %, 2 % and 10 % of them respectively. The measured
cyclicity near alignment is 2244. At the nominal 147-degree angle the
model gives only 158.5; the test suite reproduces 2244 (within 10 %)
for a field tilted 9 degrees from the symmetry axis, so the
difference is consistent with the field in the experiment being about
10 degrees off the axis rather than exactly at the nominal angle. That is why example 2 uses the measured
2244 as its input.

`transition_table(spin, b)` gives the energies and strengths of all 16
transitions, and `rabi_rate(spin, b, b_drive)` the microwave Rabi rate
in GHz. By default the drive uses the spin-Zeeman term only, as in
Rosenthal et al. (their Eq. B10 sets the orbital factor and the g-factor
anisotropy to zero). `rabi_rate(..., full_zeeman=True)` keeps both, as
the static Hamiltonian does. For the SnV- set at this field and a
0.6 mT drive, that changes the rate by -3.6 % (drive along lab x),
+4.1 % (lab y), +1.7 % (lab z) and +18.8 % (along the symmetry axis).

## 2. The cavity budget and a fast readout

```python
import vacspin as vs

spin = vs.snv_rosenthal2023()
f_q = vs.qubit_frequency(spin, vs.field_on_circle(147.0, 0.125))   # GHz

ci = vs.CavityInterface(
    q_loaded=500, v_rel=0.68,          # cavity: loaded Q, mode volume in (lam/n)^3
    eta_wg=0.9996,                     # share of cavity light leaving by the useful port
    budget=vs.snv_emission(),          # cited SnV- emission budget
    lambda0=2244.0,                    # bare cyclicity (the measured value)
    omega_q_hz=f_q * 1e9,              # qubit frequency in Hz
    xi_pol=vs.xi_pol_overlap(), xi_pos=0.5,
    t_link=0.99, eta_chip=0.8, eta_det=0.9).require_valid()

print(f"Purcell factor F_C:      {ci.f_c:.2f}")
print(f"lifetime shortened by:   {ci.zeta:.2f}x  ({ci.tau_cav_s * 1e9:.3f} ns)")
print(f"photons into the mode:   {ci.beta:.3f}")
print(f"detected per decay, eta: {ci.eta:.3f}")
print(f"cavity linewidth kappa:  {ci.kappa_hz / 1e9:.1f} GHz")
print(f"coupling rate g:         {ci.g_hz / 1e9:.2f} GHz")
print("regime checks:", ci.validity)

out = vs.fidelity(ci.eta, ci.lambda_cav, ci.gamma_cav, tau=50e-9, s=2.0)
print(f"fidelity in 50 ns: {out['fidelity']:.5f} "
      f"(threshold {out['threshold']} photon, mean bright count {out['n_bright']:.2f})")
```

```
Purcell factor F_C:      19.29
lifetime shortened by:   7.26x  (0.620 ns)
photons into the mode:   0.862
detected per decay, eta: 0.614
cavity linewidth kappa:  968.6 GHz
coupling rate g:         7.32 GHz
regime checks: {'spin_selectivity': True, 'bad_cavity': True, 'weak_coupling': True}
fidelity in 50 ns: 0.99964 (threshold 1 photon, mean bright count 16.41)
```

Only the part of the emission that the cavity adds goes into the
mode. The coupled line decays `F_C` times faster than without the
cavity; its normal emission (the "1" in `F_C`) still goes where it
went before, so `beta` uses `F_C - 1`. With no overlap
(`xi_pos=0`) `beta`, `g` and the cooperativity are exactly 0. Before
0.6.0 `beta` and `g` used `F_C`, which gave `beta = 0.342` with no
overlap and `eta = 0.648` here. The original submission of the
companion study reported that number (about 65 %);
`beta_form="transition"` gives it back. The revised study uses another
design point (`Q_L = 870`, about 32 %), which
`tests/test_revised_study.py` checks.

`xi_pol` and `xi_pos` say how well the center's dipole lines up with
the cavity field in direction and position (each from 0 to 1);
`xi_pol_overlap()` gives 2/3 for a center in a `<100>`-oriented
diamond film. `eta` multiplies every loss from the emitter to the
detector: the share of emission into the cavity mode (`beta`), the
out-coupling port, the link, the chip and the detector.

This fidelity counts only the bright spin's own statistics: `leak` and
`noise_rate` are left at zero here, so the dark state never produces a
click. The test suite runs nearly the same design point (the original
submission's: link 0.991, out-coupling `1 - 500/1.39e6`) with a computed
off-resonant leak and a 1000 counts/s background and asserts a
fidelity above 98 % at the best of four windows (10 to 50 ns).

`require_valid()` is not decoration: the Purcell formulas assume that
the cavity loses light much faster than the emitter decays (bad
cavity), that the coupling is weak, and that the cavity picks out one
spin state (spin selectivity). If any of these fails the interface
refuses and names the failed condition:

```python
import vacspin as vs

ci = vs.CavityInterface(q_loaded=2e7, v_rel=0.68, eta_wg=0.999,
                        budget=vs.snv_emission(), lambda0=2244.0,
                        omega_q_hz=3.677e9, xi_pol=vs.xi_pol_overlap(),
                        xi_pos=0.5)
print(ci.validity)
try:
    ci.require_valid()
except ValueError as err:
    print("refused:", err)
```

```
{'spin_selectivity': False, 'bad_cavity': False, 'weak_coupling': False}
refused: interface outside its regime of validity: spin_selectivity, bad_cavity, weak_coupling failed. The Purcell/rate formulas assume the bad-cavity, weak-coupling, spin-selective regime; change Q_L, V or the operating point.
```

## 3. Readout without a cavity, and the inverse questions

```python
import vacspin as vs

gamma = vs.snv_emission().gamma0       # optical decay rate, 1/s (1 / 4.5 ns)

# Slow confocal readout: eta = 0.2 %, cyclicity 2244, 50 us window,
# background 0.2 counts per window.
n_b, n_d = vs.readout_counts(0.002, 2244.0, gamma, 50e-6, s=10.0,
                             noise_rate=0.2 / 50e-6)
print(f"mean counts: bright {n_b:.2f}, dark {n_d:.2f}")
print(f"threshold-1 fidelity: {vs.fidelity_threshold1(n_b, n_d):.4f}")

# How long a window reaches 85 %?
tau = vs.required_window(0.85, eta=0.002, lam=2244.0, gamma=gamma, s=10.0,
                         noise_rate=0.2 / 50e-6, tau_max=1.0)
print(f"window for 85 %: {tau * 1e6:.1f} us")

# What detection efficiency reaches 99 % in a 10 us window?
eta = vs.required_efficiency(0.99, lam=2244.0, gamma=gamma, tau=10e-6, s=10.0)
print(f"efficiency for 99 % in 10 us: {eta:.4f}")

# A target the model cannot reach is refused, with the best value named.
try:
    vs.required_efficiency(0.999, lam=3.0, gamma=gamma, tau=1e-6)
except ValueError as err:
    print("refused:", err)

# The same readout, but the dark spin also scatters light off-resonantly
# (leak = 1 % of the resonant rate), which also switches it on.
out = vs.fidelity(0.002, 2244.0, gamma, 50e-6, s=10.0, leak=0.01,
                  noise_rate=0.2 / 50e-6)
print(f"with leak: fidelity {out['fidelity']:.3f}, mean counts "
      f"bright {out['n_bright_total']:.2f}, dark {out['n_dark_total']:.2f}")
```

```
mean counts: bright 4.22, dark 0.20
threshold-1 fidelity: 0.9020
window for 85 %: 8.8 us
efficiency for 99 % in 10 us: 0.0218
refused: target fidelity 0.999 is unreachable at this operating point: even eta = 1 gives 0.9000. Increase the cyclicity, the window, or reduce the dark counts.
with leak: fidelity 0.500, mean counts bright 4.22, dark 4.30
```

These inputs are the confocal case the test suite uses for the
measured readout of Rosenthal et al., arXiv:2403.13110, which reports
about 4 bright counts and at most 0.2 dark counts in a 50 us window at
cyclicity 2244; the test asserts a bright-minus-dark mean between 3
and 5. The efficiency 0.2 % is chosen so that this package's
mean-count formula gives those 4 counts; the paper's own fitted
efficiency is about 0.1 %, so treat 0.2 % as a matched input, not a
quoted one. `s` is the **saturation parameter** of the optical drive
(how hard it is driven); `fidelity_threshold1` is the closed form for
a threshold of one photon. `required_window` and `required_efficiency`
search the full model (`fidelity`) and refuse when no value reaches the
target. Compared with example 2, the cavity turns a window of
microseconds into one of tens of nanoseconds; the test suite checks
that the required window shrinks by more than 100 times.

In the last case the leak switches the dark spin on within about a
microsecond, so for most of the window both spin states look bright
and one measurement cannot tell them apart (fidelity 0.5). `fidelity`
evaluates this switch-on channel exactly (since 0.4.0; 0.3.1 gave 0.72
here, see [Corrections](checks.md#corrections-in-earlier-versions)).

## 4. Remote entanglement

```python
import vacspin as vs

p = vs.barrett_kok_success(0.65)            # both nodes: eta = 0.65
print(f"success per attempt: {p:.4f}")
print(f"ceiling with perfect nodes: {vs.barrett_kok_success(1.0)}")
rate = vs.entanglement_rate(1e6, 0.65)      # 1 MHz attempt rate (your number)
print(f"entangled pairs per second: {rate:.0f}")
```

```
success per attempt: 0.2113
ceiling with perfect nodes: 0.5
entangled pairs per second: 211250
```

The success probability per attempt is `(1/2) eta_A eta_B`. The factor
1/2 is a ceiling of the two-photon scheme itself, not a loss any
detector upgrade removes. The attempt rate depends on your reset and
communication times, so you supply it; the package does not guess it.

## 5. Your sample, your numbers: plan, measure, fit

Every sample is strained differently, so the numbers that describe
your center should come from your own measurements. The `lab` tools
work in the order a lab does: plan, measure, then calibrate.

```python
import dataclasses
import numpy as np
import vacspin as vs

p0 = vs.snv_rosenthal2023()                      # starting point

# Plan: 6 field points, alternating the two observable kinds
kinds = ["qubit", "orbital_g"] * 3
fields = [vs.field_on_circle(z, 0.15) for z in (20, 60, 100, 140, 160, 80)]

# 1. Before measuring: can these points pin down lam_g and ups_g,
#    and how large would the error bars be at 0.05 GHz per point?
info = vs.parameter_information(kinds, fields, p0,
                                vary=("lam_g", "ups_g"), sigmas_ghz=0.05)
print("identifiable:", info["identifiable"])
print({k: round(v, 2) for k, v in info["sigma"].items()})

# Zero-field splittings alone cannot separate the two:
zf = vs.parameter_information(["orbital_g"] * 4, np.zeros((4, 3)), p0,
                              vary=("lam_g", "ups_g"))
print("zero-field only identifiable:", zf["identifiable"])

# 2. Pick the 4 most informative of the 6 planned points
pick = vs.design_fields(kinds, fields, 4, p0, vary=("lam_g", "ups_g"))
print("chosen points:", pick["indices"])

# 3. "Measure": illustrative synthetic data from a sample whose
#    ups_g is 10 % higher than the cited value, plus 0.05 GHz noise.
truth = dataclasses.replace(p0, ups_g=1.1 * p0.ups_g)
rng = np.random.default_rng(1)
measured = [vs.qubit_frequency(truth, b) if k == "qubit"
            else vs.solve(truth, b)[0][2] - vs.solve(truth, b)[0][0]
            for k, b in zip(kinds, fields)]
measured = np.array(measured) + 0.05 * rng.standard_normal(len(kinds))

fit = vs.fit_spin_parameters(kinds, fields, measured, p0,
                             vary=("lam_g", "ups_g"), sigmas_ghz=0.05)
for name in ("lam_g", "ups_g"):
    print(f"{name}: {fit.values[name]:.2f} +/- {fit.sigma[name]:.2f} GHz "
          f"(true {getattr(truth, name):.2f})")
print(f"chi2 = {fit.chi2:.2f} for {fit.chi2_dof} degrees of freedom")
print(f"p-value {fit.p_value:.2f}; largest residual "
      f"{max(abs(fit.residuals_ghz)):.3f} GHz")
my_sample = fit.params                           # usable everywhere
print(my_sample.reference[:60] + "...")
```

```
identifiable: True
{'lam_g': 8.24, 'ups_g': 9.63}
zero-field only identifiable: False
chosen points: [1, 0, 5, 3]
lam_g: 824.35 +/- 8.88 GHz (true 830.15)
ups_g: 201.49 +/- 9.09 GHz (true 195.44)
chi2 = 3.19 for 4 degrees of freedom
p-value 0.53; largest residual 0.063 GHz
fitted by vacspin.lab.fit_spin_parameters to 6 measured poin...
```

The observable kinds are `"qubit"` (the qubit frequency), `"orbital_g"`
(the gap between the two ground pairs) and `"orbital_e"` (the same gap
in the excited manifold), all in GHz. Zero-field splittings alone can
never separate spin-orbit coupling from strain, because they depend on
both only through `sqrt(lam^2 + 4 ups^2)`; the planner says so, and
`fit_spin_parameters` and `design_fields` refuse such a design with an
explanation. The error bars come from the standard weighted
least-squares covariance. A `chi2` close to the number of degrees of
freedom (measurements minus fitted parameters) means the fit matches
the data within the stated measurement errors. `fit.p_value` (since
0.5.0) makes this a number: the probability of a `chi2` at least this
large if the model and the stated errors are right. A value below
about 0.001 means they are not: the errors are too small, or a
parameter you held fixed is wrong. `fit.residuals_ghz` lists measured
minus fitted values, point by point, so you can see which point is
off. `design_fields` adds points one at a time,
each time taking the one that most increases the determinant of the
information matrix (greedy D-optimal design); this is a good
heuristic, not a proof of the best possible subset. Observation
records can be saved and reloaded with `save_observations_csv` and
`load_observations_csv`; the round trip returns identical values.

## 6. Error bars on anything you predict from the fit

Continuing example 5 (run it first; `fit` and `truth` come from
there):

```python
# The qubit frequency at a field you did not measure, with its error bar
b_new = vs.field_on_circle(35.0, 0.30)
q = vs.propagate_uncertainty(fit, lambda p: vs.qubit_frequency(p, b_new))
print(f"qubit frequency at 300 mT, 35 deg: {q['value']:.3f} +/- {q['sigma']:.3f} GHz"
      f" (true {vs.qubit_frequency(truth, b_new):.3f})")

# Any function of the parameters works, including several outputs at once
z = vs.propagate_uncertainty(
    fit, lambda p: [vs.zero_field_splitting(p.lam_g, p.ups_g),
                    vs.cyclicity(p, b_new)])
print("ground splitting: {:.2f} +/- {:.2f} GHz".format(z["value"][0], z["sigma"][0]))
print("cyclicity:        {:.1f} +/- {:.1f}".format(z["value"][1], z["sigma"][1]))
```

```
qubit frequency at 300 mT, 35 deg: 4.126 +/- 0.141 GHz (true 4.032)
ground splitting: 917.57 +/- 0.03 GHz
cyclicity:        5.8 +/- 0.4
```

`propagate_uncertainty` takes the slopes of your function with
respect to the fitted parameters and combines them with the fit's
covariance matrix (first-order error propagation). It is exact for a
quantity that depends linearly on the fitted parameters, and a good
approximation when the error bars are small compared with how quickly
the quantity curves; the tests compare it with the spread obtained by
drawing many parameter sets from the fit's uncertainty (within 5 %).
The ground splitting is known far better than `lam_g` and `ups_g`
separately, because the fit pins down the combination
`sqrt(lam^2 + 4 ups^2)` directly; `cov` in the result carries such
correlations.

## 7. Calibrate the readout from your own count histograms

In a readout experiment you prepare the spin many times, count the
photons in each window, and histogram the counts.
`fit_readout_histograms` (new in 0.5.0) finds the detection efficiency
`eta`, the cyclicity `lam` and the background `noise_rate` that make
your histograms most probable under the same count distributions that
`fidelity` uses. It returns error bars and a goodness-of-fit test.

```python
import numpy as np
import vacspin as vs

gamma = vs.snv_emission().gamma0       # optical decay rate, 1/s
tau, s = 20e-6, 10.0                   # counting window (s), drive

# Stand-in for your data: photon counts of 5000 shots prepared bright
# and 5000 prepared dark. Here they are simulated (eta = 0.2 %,
# cyclicity 2244, background 4000 counts/s); use your own instead.
rng = np.random.default_rng(7)
r = 0.5 * gamma * s / (1 + s)                       # scattering rate
t_flip = rng.exponential((1 + 2244.0) / r, 5000)    # when the spin flips
bright = (rng.poisson(0.002 * r * np.minimum(t_flip, tau))
          + rng.poisson(4000 * tau, 5000))
dark = rng.poisson(4000 * tau, 5000)

fit = vs.fit_readout_histograms(
    np.bincount(bright), gamma, tau, s, dark_hist=np.bincount(dark),
    vary=("eta", "lam", "noise_rate"))
v, e = fit.values, fit.sigma
print(f"eta:        {100 * v['eta']:.3f} +/- {100 * e['eta']:.3f} %")
print(f"lam:        {v['lam']:.0f} +/- {e['lam']:.0f}")
print(f"noise_rate: {v['noise_rate']:.0f} +/- {e['noise_rate']:.0f} counts/s")
print(f"chi2 = {fit.chi2:.1f} for {fit.chi2_dof} degrees of freedom, "
      f"p-value {fit.p_value:.2f}")

# The fidelity these numbers predict for a 50 us window
out = vs.fidelity(v["eta"], v["lam"], gamma, 50e-6, s=s,
                  noise_rate=v["noise_rate"])
print(f"predicted fidelity at 50 us: {out['fidelity']:.3f}")
```

```
eta:        0.200 +/- 0.003 %
lam:        2272 +/- 104
noise_rate: 3988 +/- 199 counts/s
chi2 = 8.8 for 10 degrees of freedom, p-value 0.55
predicted fidelity at 50 us: 0.842
```

The fit recovers the simulated values within its error bars. Each
histogram is an array whose entry `k` is the number of shots with
exactly `k` counts; `numpy.bincount` turns per-shot counts into one.
The fit starts from the means and variances of the histograms (you
can pass your own starting values as `eta`, `lam` and `noise_rate`;
for a parameter you hold fixed, they give its value).
The optical decay rate `gamma`, the saturation parameter `s` and the
window `tau` are inputs you know, not fitted. The efficiency and the
drive enter the counts only through the detected rate `eta R` (with
`R = (gamma/2) s / (1 + s)`), so an error in `gamma` or `s` shows up
in the fitted `eta`, not in the fit quality.

What the fit can and cannot tell:

- The cyclicity shows in the counts only through spin flips during
  the window. If flips are rare (window much shorter than
  `(lam + 1) / R`), the bright counts hardly depend on `lam`. The fit
  then refuses to vary it: it says that the parameters cannot be told
  apart, or that `lam` is poorly determined (an error bar above a
  quarter of the value, where large-sample error bars are not
  reliable). Hold `lam` fixed, or use a longer window.
- The dark histogram is what pins down the background. Without it,
  the background can only be fitted from the bright histogram, which
  determines it far less well; you then have to give a starting
  `noise_rate`, or hold it fixed at a value you measured separately.
- The error bars are large-sample (Cramer-Rao) error bars. The tests
  check them against the exact answers of the Poisson and geometric
  limits and against 300 simulated experiments.
- A small `p_value` (below about 0.001) means the model does not
  describe your histograms. A common cause is imperfect spin
  preparation, which gives extra shots with background counts only.
  The test suite shows that 20 % failed preparations among 5000 shots
  give a p-value below 10^-6. Since 0.10.0 the fit can include failed
  preparations; see example 9.

## 8. Four-level readout in a broad cavity (new in 0.9.0)

In a cavity the optical line is broadened, and the dark spin is then
excited mostly through its own spin-conserving line B2, only a few
hundred megahertz to a few gigahertz from the laser. Those photons are
counted, but the spin stays dark; it switches on only through a rare
spin-flipping decay. The two-state model of examples 2 and 3 has no
input for this. `fidelity_four_level` computes the readout exactly
from the four-level master equation of the source study, with every
line taken from the spin Hamiltonian at the actual field. This example
runs the study's design point (`Q_L = 870`, `F_C = 28`, the D line
counted in the decay rate with `include_d_line=True`).

```python
import math
import vacspin as vs

spin = vs.snv_rosenthal2023()
# 111.8 mT, 9 degrees from the spin axis (the source study's operating point)
b = vs.field_from_axis(spin, 0.1118, 9.0, azimuth_deg=270.0)
line = vs.c_line(spin, b)
print(f"qubit {line.w_q_ghz:.3f} GHz, A1-B2 detuning {line.detuning_b2_ghz:.3f} GHz, "
      f"cyclicity {line.lam_a:.0f}")

ci = vs.CavityInterface(
    q_loaded=870, v_rel=vs.purcell_max(870, 1.0) / 82,   # F_max = 82, so F_C = 28
    eta_wg=0.92, budget=vs.snv_emission(), lambda0=line.lam_a,
    omega_q_hz=line.w_q_ghz * 1e9,
    xi_pol=vs.xi_pol_overlap(), xi_pos=0.5,
    t_link=0.997, eta_chip=0.5, eta_det=0.77,
    delta_partner_hz=line.delta_g_ghz * 1e9,          # the D line, one ground splitting away
    include_d_line=True).require_valid()
print(f"F_C {ci.f_c:.1f}, F_D {ci.f_partner:.2f}, decay {ci.zeta:.2f} times faster, "
      f"eta {ci.eta:.4f}")

out = vs.fidelity_four_level(line, ci.gamma_cav, ci.eta, tau=100e-9, s=1.0, f0=0.99)
print(f"four-level, 100 ns: fidelity {out['fidelity']:.4f} (threshold {out['threshold']}), "
      f"mean counts bright {out['n_bright']:.2f}, dark {out['n_dark']:.2f}")

# The two-state model cannot hold the B2 light: fed in as `leak`, every
# such excitation switches the dark spin on, and the fidelity collapses.
d = 2 * math.pi * line.detuning_b2_ghz * 1e9
leak = (1 + 1.0) / (1 + 1.0 + (2 * d / ci.gamma_cav) ** 2)
two = vs.fidelity(ci.eta, ci.lambda_cav, ci.gamma_cav, 100e-9, s=1.0, leak=leak, f0=0.99)
print(f"two-state with B2 as leak: fidelity {two['fidelity']:.4f}")
```

```
qubit 3.677 GHz, A1-B2 detuning 0.727 GHz, cyclicity 2180
F_C 28.0, F_D 3.34, decay 10.50 times faster, eta 0.3195
four-level, 100 ns: fidelity 0.9882 (threshold 8), mean counts bright 18.31, dark 2.18
two-state with B2 as leak: fidelity 0.5327
```

The four-level result is the study's 98.8 % in 100 ns. For the same
inputs it matches the study's own code to 1e-10
(`tests/test_fourlevel.py`). `c_line` gives the four C-line transitions
at a field: their strengths, the qubit frequency `w_q_ghz`, the
excited splitting `w_e_ghz` (B2 lies `w_e - w_q` above A1), the two
cyclicities `lam_a` and `lam_b`, and the ground-state splitting
`delta_g_ghz` (the C-D spacing). `field_from_axis` builds a field at a
given angle from the spin axis; azimuth 270 degrees is the study's
misalignment plane. `four_level_counts` returns the two count
distributions themselves. Extra homogeneous broadening
(`extra_width_hz`), quasi-static spectral diffusion
(`spectral_diffusion_hz`), a laser detuning and Poisson background
(`noise_rate`) are inputs. The last line shows why the two-state model
must not be fed the B2 light: as `leak`, every excitation switches the
dark spin on, and the fidelity falls to about one half.

The way back, from two measured lifetimes to the cavity, can count the
D line too (new in 0.10.0). Continuing example 8 (run it first), with
the design's own lifetime standing in for a measured one:

```python
# Continuing example 8: from the two lifetimes back to the cavity
bud = vs.snv_emission()
tau_on = ci.tau_cav_s                  # stand-in for your measured lifetime
for d in (False, True):
    m = vs.purcell_from_lifetimes(
        bud.tau0_s, tau_on, budget=bud, kappa_hz=ci.kappa_hz,
        delta_partner_hz=line.delta_g_ghz * 1e9, include_d_line=d)["values"]
    print(f"include_d_line={d}: F_C {m['f_c']:.2f}, "
          f"g {m['g_hz'] / 1e9:.2f} GHz, beta {m['beta']:.3f}")
print(f"design: F_C {ci.f_c:.2f}, g {ci.g_hz / 1e9:.2f} GHz, beta {ci.beta:.3f}")
```

```
include_d_line=False: F_C 28.78, g 6.84 GHz, beta 0.905
include_d_line=True: F_C 28.00, g 6.74 GHz, beta 0.905
design: F_C 28.00, g 6.74 GHz, beta 0.905
```

Without the D line, `purcell_from_lifetimes` reads the whole shortening
of the lifetime as faster emission on the coupled C line, so in this
broad cavity it puts the Purcell factor 3 % too high. With
`include_d_line=True` it splits the shortening between the two lines
in the ratio that the cavity's Lorentzian sets at the D line, and
returns the design exactly. The fraction of photons that go into the
cavity mode, `beta`, does not depend on how the shortening is split.

## 9. Failed spin preparations in your histograms (new in 0.10.0)

In a real experiment the spin does not always start in the state you
prepared. A shot that should be bright but started dark gives only
background counts, and a dark shot that started bright gives bright
counts. `fit_readout_histograms` can fit both shares, the preparation
errors `prep_error_bright` and `prep_error_dark`, together with the
other parameters.

```python
import numpy as np
import vacspin as vs

gamma = vs.snv_emission().gamma0       # optical decay rate, 1/s
tau, s = 20e-6, 10.0                   # counting window (s), drive

# Stand-in data as in example 7 (but eta = 0.4 %), except that 8 % of
# the shots prepared bright, and 3 % of those prepared dark, started in
# the other spin state.
rng = np.random.default_rng(7)
r = 0.5 * gamma * s / (1 + s)

def bright(n):                         # signal until the spin flips
    t_flip = rng.exponential((1 + 2244.0) / r, n)
    return (rng.poisson(0.004 * r * np.minimum(t_flip, tau))
            + rng.poisson(4000 * tau, n))

def dark(n):                           # background only
    return rng.poisson(4000 * tau, n)

kb = np.where(rng.random(5000) < 0.08, dark(5000), bright(5000))
kd = np.where(rng.random(5000) < 0.03, bright(5000), dark(5000))
hb, hd = np.bincount(kb), np.bincount(kd)

plain = vs.fit_readout_histograms(hb, gamma, tau, s, dark_hist=hd,
                                  vary=("eta", "lam", "noise_rate"))
print(f"without them: chi2 = {plain.chi2:.0f} for {plain.chi2_dof} "
      "degrees of freedom")

fit = vs.fit_readout_histograms(
    hb, gamma, tau, s, dark_hist=hd,
    vary=("eta", "lam", "noise_rate", "prep_error_bright",
          "prep_error_dark"))
v, e = fit.values, fit.sigma
print(f"eta:        {100 * v['eta']:.3f} +/- {100 * e['eta']:.3f} %")
print(f"lam:        {v['lam']:.0f} +/- {e['lam']:.0f}")
print(f"noise_rate: {v['noise_rate']:.0f} +/- {e['noise_rate']:.0f} counts/s")
for k in ("prep_error_bright", "prep_error_dark"):
    print(f"{k}: {100 * v[k]:.1f} +/- {100 * e[k]:.1f} %")
print(f"chi2 = {fit.chi2:.1f} for {fit.chi2_dof} degrees of freedom, "
      f"p-value {fit.p_value:.2f}; f0 = {fit.f0:.3f}")

# The readout alone, and what the experiment measures with these
# preparations, for a 50 us window
kw = dict(s=s, noise_rate=v["noise_rate"])
alone = vs.fidelity(v["eta"], v["lam"], gamma, 50e-6, **kw)["fidelity"]
seen = vs.fidelity(v["eta"], v["lam"], gamma, 50e-6, f0=fit.f0,
                   **kw)["fidelity"]
print(f"fidelity at 50 us: readout {alone:.3f}, measured {seen:.3f}")
```

```
without them: chi2 = 1864 for 18 degrees of freedom
eta:        0.403 +/- 0.005 %
lam:        2251 +/- 93
noise_rate: 3958 +/- 214 counts/s
prep_error_bright: 7.6 +/- 0.7 %
prep_error_dark: 2.7 +/- 0.3 %
chi2 = 22.5 for 24 degrees of freedom, p-value 0.55; f0 = 0.897
fidelity at 50 us: readout 0.906, measured 0.864
```

Without the preparation errors the model cannot describe these
histograms at all (a chi-squared of 1864 where about 18 is expected).
With them, every fitted value lies within one error bar of the
simulated one. The bright histogram is fitted with
`(1 - e_b) P_bright + e_b P_dark`, and the dark one with
`(1 - e_d) P_dark + e_d P_bright`, where `P_bright` and `P_dark` are the
count distributions that `fidelity` uses. Averaged over the two
preparations, the fidelity you measure is then
`f0 F + (1 - f0) / 2` with `f0 = 1 - e_b - e_d`, where `F` is the
fidelity of the readout alone. That is how `fidelity` applies `f0`, and
`fit.f0` gives it. Its error bar comes from `propagate_uncertainty`, as
for any other function of the fit.

Some limits of what the histograms can tell:

- Each share must lie between 0 and 0.5. A larger one would swap the
  meaning of "bright" and "dark".
- A share is measured only as well as the two count distributions
  differ. When both spin states often give zero counts, a failed
  preparation looks like an early spin flip or a missed photon. Run
  this example with example 7's efficiency of 0.2 % instead of 0.4 %
  and the 8 % share comes out 4.6 +/- 1.3 %; the fit refuses it,
  because the error bar is more than a quarter of the value.
- With no failed preparations in the data, the fitted share runs to
  zero, where large-sample error bars do not apply. The fit then
  refuses and says to hold the share at 0.
- `prep_error_dark` needs a dark histogram.

## 10. A spin that turns bright and dark more than once (new in 0.11.0)

The readout model of examples 2 and 3 takes two shortcuts: a bright
spin that has turned dark stays dark, and a dark spin turns bright at
most once and keeps giving its leak counts for the whole window.
`repeated_flips=True` drops both. The spin is then a two-state jump
process for the whole window: while bright it gives
counts at `eta R` and turns dark at `R / (Lambda + 1)`; while dark it
gives leak counts at `eta leak R` and turns bright at
`leak R Lambda / (Lambda + 1)`, as often as that happens. `t1_s` adds
spin relaxation in the ground state.

```python
import vacspin as vs

gamma = vs.snv_emission().gamma0       # optical decay rate, 1/s
kw = dict(s=10.0, noise_rate=0.2 / 50e-6)

# Example 3's confocal readout, with a small leak (1e-4)
for flips in (False, True):
    out = vs.fidelity(0.002, 2244.0, gamma, 50e-6, leak=1e-4,
                      repeated_flips=flips, **kw)
    print(f"repeated_flips={flips}: fidelity {out['fidelity']:.4f}, "
          f"mean counts bright {out['n_bright_total']:.2f}, "
          f"dark {out['n_dark_total']:.2f}")

# Spin relaxation: T1 = 1 ms and 100 us, no leak
for t1 in (1e-3, 100e-6):
    out = vs.fidelity(0.002, 2244.0, gamma, 50e-6, repeated_flips=True,
                      t1_s=t1, **kw)
    print(f"T1 = {t1 * 1e6:.0f} us: fidelity {out['fidelity']:.4f}")

# With T1 the best window moves; compare with no relaxation
best = vs.optimal_window(0.002, 2244.0, gamma, **kw)
best_t1 = vs.optimal_window(0.002, 2244.0, gamma, repeated_flips=True,
                            t1_s=100e-6, **kw)
print(f"best window: {best['tau'] * 1e6:.1f} us ({best['fidelity']:.4f}); "
      f"with T1 = 100 us: {best_t1['tau'] * 1e6:.1f} us "
      f"({best_t1['fidelity']:.4f})")
```

```
repeated_flips=False: fidelity 0.7217, mean counts bright 4.22, dark 1.33
repeated_flips=True: fidelity 0.7521, mean counts bright 4.86, dark 1.42
T1 = 1000 us: fidelity 0.8350
T1 = 100 us: fidelity 0.7884
best window: 16.8 us (0.8763); with T1 = 100 us: 14.0 us (0.8544)
```

The leak turns a dark spin bright about 10^4 times per second here, so
in a 50 us window a bright spin that has turned dark often turns bright
again. That raises its mean count from 4.22 to 4.86 and the fidelity
from 0.722 to 0.752. The test suite simulates the jump process shot by
shot (400 000 shots per spin state): the simulated fidelity lies 1.1
standard errors from 0.752 and 40 from 0.722. Without leak the two
models give the same distributions.

The T1 values are illustrative; use the one measured for your sample.
Relaxation turns the ground-state spin over at `1 / (2 T1)` in each
direction, so a dark spin can relax into the bright state during the
window, and the best window gets shorter. Equal rates in both
directions hold when the temperature is well above `h f_q / k_B`
(0.18 K for a 3.7 GHz qubit). `fidelity_four_level` takes the same
`t1_s`.

## 11. A lifetime with the detector's timing response (new in 0.11.0)

The lifetime tutorial fits only the tail of the decay, after the
excitation pulse and the detector's timing response (`t_start`). With
the response measured on the same bins,
`fit_lifetime_histogram(..., irf=...)` fits the whole histogram: the
model is the decay convolved with the response.

```python
import numpy as np
import vacspin as vs

# Stand-in data: a 0.62 ns lifetime measured with a detector whose
# timing response is a 60 ps (1 sigma) Gaussian centered at 1 ns;
# 16 ps bins over 10 ns, 8000 decays and 500 background counts.
rng = np.random.default_rng(0)
edges = np.arange(626) * 16e-12
t = rng.normal(1e-9, 60e-12, 8000) + rng.exponential(0.62e-9, 8000)
b = rng.uniform(0.0, edges[-1], 500)
counts = np.histogram(np.concatenate([t, b]), edges)[0]

# The response, measured on the same bins (here: 20000 laser photons
# scattered straight into the detector)
irf = np.histogram(rng.normal(1e-9, 60e-12, 20000), edges)[0]

fit = vs.fit_lifetime_histogram(counts, edges, irf=irf)
print(f"with the response:  {fit.tau_s * 1e9:.4f} +/- "
      f"{fit.sigma_tau_s * 1e9:.4f} ns, p = {fit.p_value:.2f}")
tail = vs.fit_lifetime_histogram(counts, edges, t_start=1.5e-9)
print(f"tail from 1.5 ns:   {tail.tau_s * 1e9:.4f} +/- "
      f"{tail.sigma_tau_s * 1e9:.4f} ns, p = {tail.p_value:.2f}")
```

```
with the response:  0.6181 +/- 0.0079 ns, p = 0.85
tail from 1.5 ns:   0.6137 +/- 0.0127 ns, p = 0.81
```

Both fits find the simulated 0.62 ns within their error bars. The
error bar of the fit with the response is about 40 % smaller, because
it also uses the counts of the rise and of the first half nanosecond
of the decay.
The response is taken as constant within each bin, and the expected
counts are then exact; for a smooth 40 ps Gaussian response in 16 ps
bins this costs 3e-5 of the lifetime (`tests/test_lifetime_irf.py`).
The response must be measured with the same timing as the decay: a
time offset between the two is not fitted, and the noise of the
measured response (here 20000 photons) is not part of the error bars.

## 12. Beyond the bad cavity: the exact emission (new in 0.12.0)

```python
import vacspin as vs

# SnV- emission budget, a 0.5 (lam/n)^3 cavity, cyclicity 2244 and a
# 3.7 GHz qubit, at higher and higher Q: the bad-cavity budget against
# the exact emission of one excitation.
budget = vs.snv_emission()
for q in (500, 2000, 20000, 100000):
    ci = vs.CavityInterface(q, 0.5, 0.9, budget, lambda0=2244,
                            omega_q_hz=3.7e9, xi_pol=2 / 3)
    ex = ci.exact()
    print(f"Q = {q:6d}: g/kappa = {ci.g_hz / ci.kappa_hz:.3f}, budget valid "
          f"{all(ci.validity.values())}; photons into the cavity "
          f"{ci.beta:.4f} (budget) {ex['p_cavity']:.4f} (exact); cyclicity "
          f"{ci.lambda_cav:.0f} (budget) {ex['cyclicity']:.0f} (exact)")
```

```
Q =    500: g/kappa = 0.012, budget valid True; photons into the cavity 0.9447 (budget) 0.9443 (exact); cyclicity 2244 (budget) 2244 (exact)
Q =   2000: g/kappa = 0.050, budget valid False; photons into the cavity 0.9857 (budget) 0.9852 (exact); cyclicity 2246 (budget) 2246 (exact)
Q =  20000: g/kappa = 0.503, budget valid False; photons into the cavity 0.9986 (budget) 0.9967 (exact); cyclicity 2453 (budget) 2245 (exact)
Q = 100000: g/kappa = 2.515, budget valid False; photons into the cavity 0.9997 (budget) 0.9919 (exact); cyclicity 7478 (budget) 1674 (exact)
```

The Purcell budget of `CavityInterface` holds when the cavity is broad
and the coupling weak, and `require_valid()` says when it does not.
`exact_emission` solves where one excitation goes at any coupling. At
Q = 500 the two agree to 4e-4. As Q grows the budget runs ahead of the
exact answer: at Q = 1e5, where g is 2.5 times the cavity linewidth and
the emitter and the cavity share their excitation back and forth, the
budget's cyclicity 7478 is more than four times the exact 1674, because
the split cavity resonance moves toward the spin-flipping line instead
of away from it. Use the exact numbers there, and keep the budget for
the regime it was derived in.

