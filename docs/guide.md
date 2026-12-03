# Words, units and conventions

## A short guide to the words used here

- **Ground and excited manifold**: the center has a group of four
  low-energy states (ground) and four states one optical photon higher
  (excited). In each group the four states form two pairs.
- **Kramers doublet**: one such pair. At zero magnetic field the two
  states of a pair have exactly the same energy; a field splits them.
  The lowest ground pair is the **qubit**, and its splitting is the
  **qubit frequency**.
- **Zero-field splitting**: the energy gap between the two pairs of
  a manifold at zero field. It comes from **spin-orbit coupling**
  (`lam`, a property of the atom) and **strain** (`ups`, how the
  crystal around the center is squeezed; it varies from sample to
  sample). The two combine as `sqrt(lam^2 + 4 ups^2)`.
- **Spin Hamiltonian**: the 4 x 4 matrix whose eigenvalues are the
  energies of one manifold. `vacspin` builds it from spin-orbit
  coupling, strain and the magnetic field (the Zeeman terms).
- **Symmetry axis**: each center points along one of diamond's
  `<111>` crystal directions. Its angles in your lab frame are
  `theta_rad` and `phi_rad`.
- **Transition strength**: how strongly light drives one
  ground-to-excited transition. There are 4 x 4 = 16 transitions.
- **Cyclicity** (`Lambda`): the strength of the transition that keeps
  the spin unchanged divided by the strength of the one that flips it:
  roughly, how many photons the spin emits before it flips. High
  cyclicity makes readout easy. It depends strongly on the angle
  between the field and the symmetry axis.
- **Orbital quenching**: the crystal weakens how strongly a magnetic
  field acts on the electron's orbital motion. The published reduction
  factors enter the Zeeman factors `f_g`, `f_e`, `delta_g`, `delta_e`.
- **Emission budget**: where the light from a decay goes. The
  **lifetime** is how long the excited state lasts; the **quantum
  efficiency** is the share of decays that give light at all; the
  **zero-phonon line** (ZPL) is the sharp color emitted without
  shaking the crystal, and the **Debye-Waller factor** is the share of
  the light in it; the **branching ratio** is the share of that light on
  the one transition the cavity is tuned to. Their product is the
  `radiative_fraction`.
- **Purcell factor** (`F`): how much a small optical cavity speeds up
  the emission into its mode. It grows with the cavity's **quality
  factor** `Q` (how long light stays in it) and shrinks with its
  **mode volume** `V`.
- **Cavity linewidth** (`kappa`) and **coupling rate** (`g`): `kappa`
  is how fast light leaks out of the cavity, given as a frequency width
  `f_cav / Q`; `g` is how fast the center and the cavity trade energy.
  In the **bad-cavity, weak-coupling** regime this package covers, both
  `g` and the center's own decay are much slower than `kappa`, so the
  cavity simply speeds up the emission. The **cooperativity**
  `C = 4 g^2 / (kappa gamma)` measures the same speed-up; here it equals
  the Purcell factor minus one, times the radiative fraction. The
  lifetime shortens by `1 + C`, and the share of photons that go into
  the cavity mode is `C / (1 + C)`.
- **Detection efficiency** (`eta`): the fraction of emission events
  that end as a click on the detector, after every loss on the way.
- **Single-shot readout fidelity**: the probability that one
  measurement names the spin state correctly. You count photons in a
  time **window** `tau`; the spin is called "bright" if the count
  reaches a **threshold**. 0.5 is a coin toss, 1 is perfect.
- **Dark counts / leak / switch-on**: ways the dark spin state can
  still produce clicks: detector background (`noise_rate`, which adds
  clicks to both spin states), weak off-resonant scattering (`leak`),
  and an off-resonant excitation that flips the dark spin into the
  bright state during the window (switch-on).
- **Heralded entanglement** (Barrett-Kok scheme): two nodes each
  send a photon; a joint detection announces that the two spins are
  now entangled.

## Install, units and conventions

```
pip install vacspin
```

It needs Python 3.9 or newer and NumPy 1.22 or newer, and nothing else.
For development: clone the repository and `pip install -e .[test]`,
then run `pytest`.

Units and conventions (each function's docstring states its own):

- **Energies and spin frequencies in GHz** (ordinary frequency, that is
  angular frequency divided by 2 pi): spin-orbit and strain constants,
  energies, qubit frequency, splittings, Rabi rates and fitted
  observables.
- **Magnetic fields in tesla**, as `(Bx, By, Bz)` vectors in your
  **lab frame**. The package rotates them into the center's own frame
  using `theta_rad` and `phi_rad`. `field_on_circle(angle_deg, B)`
  gives a field of size `B` at an angle in degrees in the lab x-z
  plane (or the x-y or y-z plane).
- **Cavity quantities in Hz**: `omega_q_hz` (the qubit frequency in Hz,
  despite the name not an angular frequency), `kappa_hz` (the cavity
  linewidth, `f_cav / Q_L`), `g_hz` (the coupling rate, likewise given
  as an ordinary frequency: `g / (2 pi)` in Hz).
- **Decay and count rates in 1/s**: the optical decay rate `gamma`
  (`1/lifetime`), `gamma_cav`, `noise_rate`. Times in seconds.
- **Mode volume** `v_rel` in units of `(wavelength / refractive
  index)^3`.
- The **gyromagnetic ratio** is `GAMMA_GHZ_PER_T = 28.0` GHz/T.
