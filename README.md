# vacspin

[![PyPI](https://img.shields.io/pypi/v/vacspin)](https://pypi.org/project/vacspin/) [![DOI](https://img.shields.io/badge/DOI-10.5281%2Fzenodo.22819698-blue)](https://doi.org/10.5281/zenodo.22819698) [![tests](https://github.com/TaN-MM-Org/vacspin/actions/workflows/ci.yml/badge.svg)](https://github.com/TaN-MM-Org/vacspin/actions)

`vacspin` is a Python package for working out how well a single
electron spin trapped in diamond can be read out with light and linked
to another spin. The spin sits in a **group-IV vacancy color center**:
a tin, silicon, germanium or lead atom next to a missing carbon atom
(written SnV-, SiV-, GeV-, PbV-). Such a center can store one quantum
bit and send it out as a photon, which is why it is studied as a node
of a quantum network.

Starting from the numbers that describe one center, and the cavity and
optics around it, the package answers questions such as:

- At a given magnetic field, what is the qubit frequency, and how many
  photons can the spin emit before it flips by accident?
- How much does an optical cavity speed up the emission, and what
  fraction of the photons reach the detector, also beyond the weak
  coupling where the usual Purcell formulas stop holding?
- With that detector, how reliably can one measurement tell the two
  spin states apart, and in how short a time window?
- What detection efficiency, or what window, does a target reliability
  need?
- How often would two such nodes become entangled?
- From your own measured frequencies, what are the parameters of *your*
  center, with error bars? And will a planned set of measurements be
  able to determine them at all?
- With those error bars, how uncertain is any number predicted from
  the fitted center (a qubit frequency at a new field, a cyclicity)?
- From your own single-shot photon-count histograms, what are the
  detection efficiency, cyclicity and background of your setup, with
  error bars, and does the model describe the data at all?
- Which readout window gives the highest fidelity, and how well is
  that fidelity known from your calibration?
- From two lifetime measurements, with the cavity tuned away and on
  resonance, how much does your cavity speed up the emission (the
  Purcell factor), and what are its cooperativity and coupling rate,
  with error bars? And how often does each spin
  state give the wrong answer at the threshold your counter uses?
- In a broad cavity, where the spin in its dark state can also scatter
  the readout laser, what is the readout fidelity?
- In how many of your shots did the spin start in the wrong state, and
  how much of your measured fidelity does that cost?
- What is the readout fidelity when the spin can turn bright and dark
  several times in one window, through off-resonant excitation or
  spin relaxation (T1)?
- What is the lifetime, from a histogram that still holds the
  detector's timing response?

The whole chain runs on NumPy alone. Results are checked by automated
tests against exact formulas, published measurements or a second
calculation done a different way (see
[How the results are checked](https://github.com/TaN-MM-Org/vacspin/blob/main/docs/checks.md), which
also gives each tolerance). When the physics behind a formula no longer
applies, or a question cannot be answered from the data given, the
package stops with an error that says why, rather than returning a
number that looks fine but is not.

## Install

```
pip install vacspin
```

It needs Python 3.9 or newer and NumPy 1.22 or newer, and nothing else.
For development: clone the repository and `pip install -e .[test]`,
then run `pytest`.

Units and conventions are listed in [the guide](https://github.com/TaN-MM-Org/vacspin/blob/main/docs/guide.md).

## A first look

**1. The spin model: splittings, qubit frequency, cyclicity**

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

More in [the examples](https://github.com/TaN-MM-Org/vacspin/blob/main/docs/examples.md).

## Where to read on

- [Examples](https://github.com/TaN-MM-Org/vacspin/blob/main/docs/examples.md): 11 short examples, each with the output it prints.
- [Tutorials](https://github.com/TaN-MM-Org/vacspin/blob/main/docs/tutorials.md): complete analyses, from data to a result with error bars.
- [Words, units and conventions](https://github.com/TaN-MM-Org/vacspin/blob/main/docs/guide.md): the terms used here, explained in plain words, and every unit and sign convention.
- [What is in the package](https://github.com/TaN-MM-Org/vacspin/blob/main/docs/reference.md): every function, grouped by task.
- [How the results are checked](https://github.com/TaN-MM-Org/vacspin/blob/main/docs/checks.md): what each test compares with and how closely, and the mistakes fixed in earlier versions.
- [Limits](https://github.com/TaN-MM-Org/vacspin/blob/main/docs/limits.md): when the package refuses an input and why, and what it deliberately does not do.
- [CHANGELOG](https://github.com/TaN-MM-Org/vacspin/blob/main/CHANGELOG.md): what changed in each version.

## Where it comes from

`vacspin` is the general-purpose engine distilled from the
SnV-on-TFLN (tin-vacancy center on thin-film lithium niobate) interface
study below, and generalized to any group-IV
color center and any cavity. The study's repository holds the device
design (FEM/EME/GME electromagnetic simulations) and reproduces the specific study.

> T. M. Mahim, M. M. Rahman and A. S. M. Mohsin, "Fast single-shot
> readout of tin-vacancy spins with an overcoupled diamond nanocavity
> on thin-film lithium niobate," Optics Express 34(23), 45209-45223
> (2026), https://doi.org/10.1364/OE.618386; pipeline:
> https://github.com/Tanvir-Mahmud-Mahim/snv-tfln-cavity-interface;
> data: https://doi.org/10.5281/zenodo.23507013

The revised manuscript moved the design point to an overcoupled cavity
with `Q_L = 870` (`F_C = 28`, 32 % of photons detected) and reads the
spin with a four-level model. Since 0.9.0 vacspin includes that model
(`fidelity_four_level`) and the study's D-line term
(`include_d_line`), and reproduces the study's 98.8 % in 100 ns
(`tests/test_fourlevel.py`, example 8). `tests/test_revised_study.py`
checks the spin model and the cavity budget against the printed
numbers. `tests/test_integration.py` keeps the `Q_L = 500` design
point of the original submission as a regression test of the whole
chain.

Formalism: Rosenthal et al., PRX 13, 031022 (2023) and PRX 14,
041008 (2024) (arXiv:2403.13110); decay-rate budget of the coupled
transition: Lee et al., arXiv:2511.05740; heralding: Barrett and Kok, PRA 71, 060310(R)
(2005); optimal design: F. Pukelsheim, Optimal Design of Experiments,
SIAM (2006).

## Citing, support and license

If `vacspin` helps your work, please cite it with the concept DOI
[10.5281/zenodo.22819698](https://doi.org/10.5281/zenodo.22819698),
which always resolves to the latest version; every release is
archived on Zenodo. [CITATION.cff](CITATION.cff) has the details.

Written and maintained by Tanvir Mahmud Mahim (Department of
Electrical and Electronic Engineering, BRAC University), who reviews
every change and takes the final decision on scope and releases.
Design questions are discussed in the open in issues and pull
requests, and the standing rule of
[CONTRIBUTING.md](CONTRIBUTING.md) binds the maintainer exactly as it
binds contributors: a change that touches physics arrives with a
test, and a constant arrives with its source.

Support runs through the
[issue tracker](https://github.com/TaN-MM-Org/vacspin/issues). Usage
questions are welcome alongside bug reports; a docstring that left a
unit or a sign convention unclear is treated as a documentation bug,
not user error. While the version is below 1.0 the API may still move
between minor versions; such changes are called out in the release
notes.

Licensed under Apache-2.0.
