"""vacspin: group-IV color-center spin-photon interfaces, end to end.

From the strained spin Hamiltonian of a vacancy center in diamond
(SiV-, GeV-, SnV-, PbV-), through its optical transitions and
cyclicity, the transition-resolved Purcell budget of a coupled
cavity, to exact single-shot readout statistics and remote-
entanglement rates -- with every physics claim in the test suite
pinned to a closed form, a measured anchor, or two independent code
paths.

Methodological basis: T. M. Mahim, M. M. Rahman and A. S. M. Mohsin,
"Fast single-shot readout of tin-vacancy spins with an overcoupled
diamond nanocavity on thin-film lithium niobate", Optics Express
34(23), 45209-45223 (2026), doi:10.1364/OE.618386 (data
doi:10.5281/zenodo.23507013),
and the effective-Hamiltonian and readout formalism of
Rosenthal et al., PRX 13, 031022 (2023) and PRX 14, 041008 (2024)
(arXiv:2403.13110).
"""
from .params import (EmissionBudget, SpinParameters, gev_bhaskar2017,
                     siv_hepp2014, snv_emission, snv_rosenthal2023)
from .hamiltonian import (GAMMA_GHZ_PER_T, h_manifold, lab_to_spin,
                          qubit_frequency, qubit_frequency_perpendicular,
                          solve, zero_field_splitting)
from .transitions import (cyclicity, field_from_axis, field_on_circle,
                          rabi_rate, transition_strength,
                          transition_table)
from .cavity import (CavityInterface, lorentzian_suppression,
                     purcell_from_lifetimes, purcell_max, xi_pol_overlap)
from .fourlevel import (CLine, c_line, fidelity_four_level,
                        four_level_counts)
from .readout import (fidelity, fidelity_threshold1, geometric_pmf,
                      optimal_window, poisson_pmf, polarization_rate,
                      readout_counts, required_efficiency,
                      required_window)
from .remote import barrett_kok_success, entanglement_rate
from .cqed import exact_emission
from .lab import (LifetimeFit, ReadoutFit, SpinFit, design_fields,
                  fit_lifetime_histogram, fit_readout_histograms,
                  fit_spin_parameters, load_observations_csv,
                  parameter_information, propagate_uncertainty,
                  save_observations_csv)

__version__ = "0.12.0"
__all__ = [
    "SpinParameters", "EmissionBudget", "snv_rosenthal2023",
    "snv_emission", "siv_hepp2014", "gev_bhaskar2017",
    "GAMMA_GHZ_PER_T", "h_manifold", "lab_to_spin", "solve",
    "zero_field_splitting", "qubit_frequency",
    "qubit_frequency_perpendicular",
    "transition_strength", "transition_table", "cyclicity", "rabi_rate",
    "field_on_circle", "field_from_axis",
    "purcell_max", "lorentzian_suppression", "xi_pol_overlap",
    "CavityInterface", "purcell_from_lifetimes",
    "polarization_rate", "readout_counts", "fidelity_threshold1",
    "geometric_pmf", "poisson_pmf", "fidelity", "required_efficiency",
    "required_window", "optimal_window",
    "barrett_kok_success", "entanglement_rate",
    "SpinFit", "fit_spin_parameters", "parameter_information",
    "design_fields", "propagate_uncertainty", "save_observations_csv",
    "load_observations_csv", "ReadoutFit", "fit_readout_histograms",
    "LifetimeFit", "fit_lifetime_histogram",
    "CLine", "c_line", "four_level_counts", "fidelity_four_level",
    "exact_emission",
    "__version__",
]
