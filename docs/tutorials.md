# Tutorials

Three scripts in the `examples/` folder of the repository (and, since
0.8.0, of the source distribution) go from data to a final result with
error bars. Each makes its own "measured" data with a fixed random
seed, so you can run it as is and then swap in your own numbers. Each
runs in about a second. The test suite runs all three and checks the
numbers below.

## The best readout window, from your count histograms

`examples/tutorial_readout_window.py` fits the detection efficiency,
cyclicity and background to 5000 bright and 5000 dark shots
(`fit_readout_histograms`). It then finds the window with the highest
fidelity (`optimal_window`, new in 0.7.0) and gives error bars on that
window and on its fidelity (`propagate_uncertainty` with the readout
fit, new in 0.7.0). It printed:

```
calibration from 5000 bright and 5000 dark shots:
  eta        = 0.1968 +/- 0.0033 %   (simulated 0.2000 %)
  lam        = 2398 +/- 112   (simulated 2244)
  noise_rate = 3752 +/- 193 counts/s   (simulated 4000)
  goodness of fit: chi2 = 8.3 for 10 degrees of freedom, p = 0.60
best window: 17.34 +/- 0.35 us (closed form for threshold 1: 17.34 us)
fidelity there: 0.8807 +/- 0.0025 (threshold 1 photon)
with the simulated values: 16.76 us, fidelity 0.8763
```

The fitted values lie within two error bars of the simulated ones, and
so do the window and the fidelity. With a threshold of one photon the
best window has a closed form, `ln(1 + a / N) / a` with
`a = R / (lam + 1) + eta R` and `N` the background rate; the search
lands on it.

## From your spin frequencies to a cavity readout

`examples/tutorial_spin_to_readout.py` fits the spin-orbit and strain
constants of a center whose strain is 10 % above the cited value, from
its qubit frequency and ground splitting at eight field angles. It then
predicts the cyclicity and qubit frequency at a readout field 9 degrees
from the center's axis, builds the Q_L = 500 cavity budget of example 2
on them, finds the best window and carries the fit's error bars through
the whole chain to the fidelity. It printed:

```
fitted ground state of this center:
  lam_g = 831.5 +/- 5.6 GHz   (simulated 830.1)
  ups_g = 194.0 +/- 6.0 GHz   (simulated 195.4)
  chi2 = 3.87 for 6 degrees of freedom, p = 0.69
at the readout field: cyclicity 1827 +/- 143, qubit frequency 5.910 +/- 0.005 GHz
cavity: F_C = 19.29, eta = 0.614, cavity-boosted cyclicity 1827
best window 24.8 ns (threshold 2 photons): fidelity 0.99075 +/- 0.00008
with the simulated center: fidelity 0.99073 at the same window
```

Here the calibration barely matters for the fidelity (an error bar of
1e-4). In the 25 ns window the bright spin emits only about 13 photons
(8 of them detected), so a cyclicity of 1800 +/- 140 hardly changes the
chance that it flips during the window. The cavity does not raise the cyclicity, because
its linewidth (about 1 THz) is much larger than the qubit frequency,
so it speeds up the spin-flipping line as much as the bright one. The
dark spin's leak is the ratio of the off-resonant to the resonant
scattering rate, from Eq. A8 of Rosenthal et al., PRX 14, 041008
(2024), at a detuning of one qubit frequency.

## From two lifetime histograms to the cavity and the readout

`examples/tutorial_lifetime_to_readout.py` (new in 0.8.0) fits the
excited-state lifetime of a center twice (`fit_lifetime_histogram`):
with the cavity tuned away and on resonance. Each histogram holds about
30000 decays and 3000 background counts in 16 ps bins. From the two
lifetimes, `purcell_from_lifetimes` gives the lifetime shortening, the
cooperativity, the share of photons into the cavity mode (`beta`), the
Purcell factor and the coupling rate, and compares them with the
Q_L = 500 design of example 2. Then it finds the best readout window,
splits the fidelity into the error of each spin state, shows what
happens at a threshold of 1 photon instead, and carries the lifetime
error bars through to the fidelity. It printed:

```
lifetime, cavity detuned:      4.5466 +/- 0.0357 ns (simulated 4.5000), p = 0.94
lifetime, cavity on resonance: 0.6107 +/- 0.0058 ns (simulated 0.6202), p = 0.41
lifetime shortened 7.44 +/- 0.09 times: cooperativity 6.44 +/- 0.09, beta 0.8657 +/- 0.0017
Purcell factor F_C = 19.84 +/- 0.27 (design 19.29), g = 7.39 +/- 0.08 GHz (design 7.32)
readout: eta = 0.6168, best window 20.9 ns, threshold 2 photons
  fidelity 0.98014 +/- 0.00027: bright error 0.00838, dark error 0.03134
  at threshold 1 instead: fidelity 0.96795, bright error 0.00158, dark error 0.06251
with the simulated lifetimes: fidelity 0.98051
```

The two lifetimes lie 1.3 and 1.6 error bars from the simulated ones.
The first is high and the second low, so their ratio moves by both:
the shortening, the cooperativity, `beta` and the Purcell factor land
about 2.1 error bars from the design (the coupling rate 0.8, as it also
carries the 2 % linewidth error). The predicted fidelity is 1.4 error
bars from the fidelity of the simulated lifetimes. The lifetimes alone
give the shortening, the cooperativity and `beta`; the Purcell factor
also needs the emission budget, and the coupling rate the cavity
linewidth. Lowering the threshold to 1 photon makes the
bright spin fail less often, but the dark spin, which scatters a little
light off-resonantly, now fails twice as often.
