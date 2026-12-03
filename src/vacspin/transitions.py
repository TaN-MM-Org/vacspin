"""Optical transitions, cyclicity and microwave control.

Dipole operators between the two manifolds in the orbital basis
(Rosenthal et al., PRX 13, 031022 (2023), Eq. B12; identity in spin):

    p_x = sigma_z (orbital),  p_y = -sigma_x (orbital),  p_z = 1.

`transition_strength` sums |<e| p_i |g>|^2 over the three components
(unpolarised detection, Eqs. B13-B14). The cyclicity Lambda is the
ratio of spin-conserving to spin-flipping strength from the lowest
ground doublet to its spin-conserving partner in the chosen excited
doublet (Eq. B15) -- the number that decides how many photons a spin
can emit before it flips, and therefore everything about readout.

Exact structure the tests lean on: for a field exactly along the
center's <111> axis the spin-flip strength vanishes and the cyclicity
diverges (spin is a good quantum number); tilting the field switches
the flip channel on. The shipped SnV- set reproduces the measured
cyclicity landscape of Rosenthal et al., arXiv:2403.13110 (2244 near
alignment at 180 mT, 8.6 at 53 deg) within the measurement scatter,
with no free parameters.
"""
from __future__ import annotations

import numpy as np

from .hamiltonian import (GAMMA_GHZ_PER_T, _field_vector, h_manifold,
                          lab_to_spin, solve)
from .params import SpinParameters

__all__ = ["transition_strength", "transition_table", "cyclicity",
           "rabi_rate", "field_on_circle", "field_from_axis"]

_I2 = np.eye(2)
_PX = np.kron(np.array([[1.0, 0.0], [0.0, -1.0]]), _I2)
_PY = np.kron(np.array([[0.0, -1.0], [-1.0, 0.0]]), _I2)
_PZ = np.kron(_I2, _I2)

# The two states of a Kramers doublet split by d, inside a manifold whose
# energies reach E_max, come out of the eigensolver with a round-off error
# of about eps E_max / d (eps = 2.2e-16). Below d = 1e-8 E_max that error
# would exceed about 2e-8, so such a doublet counts as unresolved.
_MIN_REL_SPLIT = 1e-8


def _require_split(evals, i, what, quantity):
    """Refuse when states i and i + 1 (a Kramers doublet) are not split
    by more than _MIN_REL_SPLIT of the manifold's energy scale: their
    individual eigenvectors, and anything built from them, are then set
    by round-off, not by the field (since 0.8.0)."""
    scale = float(np.max(np.abs(evals)))
    gap = float(evals[i + 1] - evals[i])
    if not gap > _MIN_REL_SPLIT * scale:
        raise ValueError(
            f"the field does not resolve the {what} doublet: it is split "
            f"by {gap:.3g} GHz, below {_MIN_REL_SPLIT:g} of the manifold's "
            f"{scale:.4g} GHz energy scale, so its two states and the "
            f"{quantity} are not defined (at zero field the {quantity} "
            "depends on the direction from which the field goes to zero). "
            "A center without strain or orbital terms also stays "
            "degenerate in a field perpendicular to its axis. Use a "
            "field that splits the doublet")


def transition_strength(ket_g, ket_e):
    """|<e|p|g>|^2 summed over the three dipole components."""
    return float(sum(abs(np.vdot(ket_e, p @ ket_g)) ** 2
                     for p in (_PX, _PY, _PZ)))


def field_from_axis(params: SpinParameters, b_mag_t: float,
                    misalign_deg: float, azimuth_deg: float = 0.0):
    """Lab-frame field of magnitude b_mag_t (tesla) at misalign_deg from
    the center's symmetry axis (new in 0.9.0).

    The direction is set in the spin frame of `lab_to_spin` (z along the
    axis at polar angle params.theta_rad, azimuth params.phi_rad; x is
    the strain axis): (sin m cos a, sin m sin a, cos m) with m =
    misalign_deg and a = azimuth_deg, then rotated to the lab frame. The
    source study's misalignment plane (towards axis x lab z) is
    azimuth_deg = 270."""
    vals = (float(b_mag_t), float(misalign_deg), float(azimuth_deg))
    if not all(np.isfinite(v) for v in vals) or vals[0] < 0.0:
        raise ValueError("b_mag_t must be finite and >= 0, and the angles "
                         "finite")
    m, a = np.deg2rad(vals[1]), np.deg2rad(vals[2])
    v_spin = np.array([np.sin(m) * np.cos(a), np.sin(m) * np.sin(a),
                       np.cos(m)])
    rot = np.vstack([lab_to_spin(e, params.theta_rad, params.phi_rad)
                     for e in np.eye(3)]).T      # lab -> spin, as a matrix
    return vals[0] * (rot.T @ v_spin)


def field_on_circle(zeta_deg, b_mag_t, plane="xz"):
    """Lab-frame field of magnitude b_mag_t swept on a great circle:
    plane='xz' gives B = |B| (cos zeta, 0, sin zeta) (the magnet sweep
    of Rosenthal et al.); 'xy' and 'yz' are the other two planes.

    Since 0.11.0 it refuses a NaN or infinite angle and a field size
    that is negative or not finite, as `field_from_axis` does (before,
    a NaN angle gave a NaN field and a negative size the field pointing
    the other way)."""
    zeta, b_mag = float(zeta_deg), float(b_mag_t)
    if not (np.isfinite(zeta) and np.isfinite(b_mag) and b_mag >= 0.0):
        raise ValueError("b_mag_t must be finite and >= 0, and zeta_deg "
                         "finite")
    z = np.deg2rad(zeta)
    c, s = np.cos(z), np.sin(z)
    if plane == "xz":
        return b_mag * np.array([c, 0.0, s])
    if plane == "xy":
        return b_mag * np.array([c, s, 0.0])
    if plane == "yz":
        return b_mag * np.array([0.0, c, s])
    raise ValueError('plane must be "xz", "xy" or "yz"')


def transition_table(params: SpinParameters, b_lab, strain_scale=1.0):
    """Energies and strengths of all 16 ground-to-excited transitions.

    Returns dict(energies_ghz (4, 4), strengths (4, 4), evals_g,
    evals_e): entry [i, j] is the |g_i> -> |e_j> transition. Energies
    are the manifold differences (add the ZPL frequency for absolute
    optical frequencies)."""
    eg, vg, ee, ve = solve(params, b_lab, strain_scale)
    energies = ee[None, :] - eg[:, None]
    strengths = np.empty((4, 4))
    for i in range(4):
        for j in range(4):
            strengths[i, j] = transition_strength(vg[:, i], ve[:, j])
    return dict(energies_ghz=energies, strengths=strengths,
                evals_g=eg, evals_e=ee)


def cyclicity(params: SpinParameters, b_lab, strain_scale: float = 1.0,
              manifold: str = "lower") -> float:
    """Cyclicity Lambda of the lowest ground doublet.

    The spin-conserving partner of |g0> is whichever state of the
    chosen excited doublet ('lower': the C/D doublet, states 0-1;
    'upper': the A/B doublet, states 2-3) has the larger dipole
    strength; Lambda is its strength from |g0> divided by its strength
    from |g1>. Diverges for a field exactly along the <111> axis
    (asserted, not stated, in the tests).

    Since 0.8.0 it refuses (ValueError) a field that does not resolve
    the qubit doublet or the chosen excited doublet (split by less than
    1e-8 of the manifold's energy scale; for the SnV- set, fields below
    a few microtesla, at most 6 uT for any direction in the lab x-z
    plane): zero field, or a field perpendicular to the axis of a center
    without strain or orbital terms. Before, it returned whatever the
    eigensolver's arbitrary choice of states gave, for example infinity
    at zero field and 1.1e34 at 1e-15 T, where the weak-field limit at
    53 degrees is 7.85."""
    eg, vg, ee, ve = solve(params, b_lab, strain_scale)
    if manifold == "lower":
        i0 = 0
    elif manifold == "upper":
        i0 = 2
    else:
        raise ValueError('manifold must be "lower" or "upper"')
    _require_split(eg, 0, "qubit (lowest ground)", "cyclicity")
    _require_split(ee, i0, f"{manifold} excited", "cyclicity")
    s0 = transition_strength(vg[:, 0], ve[:, i0])
    s1 = transition_strength(vg[:, 0], ve[:, i0 + 1])
    j = i0 if s0 >= s1 else i0 + 1
    p_conserve = transition_strength(vg[:, 0], ve[:, j])
    p_flip = transition_strength(vg[:, 1], ve[:, j])
    if p_flip == 0.0:
        return np.inf
    return p_conserve / p_flip


def rabi_rate(params: SpinParameters, b_lab, b_drive_lab,
              strain_scale: float = 1.0,
              full_zeeman: bool = False) -> float:
    """Microwave Rabi rate Omega/2pi (GHz) between the two lowest
    ground states for a drive field b_drive_lab (tesla, lab frame):
    |<g1| H_drive |g0>|.

    By default H_drive is the spin-Zeeman drive Hamiltonian of
    Rosenthal et al., PRX 13, 031022 (2023), Eqs. B10-B11. That
    equation assumes f_g = 0 and delta_g = 0 (the paper says so), so
    the drive leaves out the g-factor anisotropy (1 + 2 delta_g) and
    the orbital Zeeman term f_g that the static Hamiltonian has.

    full_zeeman=True (new in 0.6.0) uses the full ground-state Zeeman
    terms of the static Hamiltonian (`h_manifold` with the drive field)
    for the drive too. For the SnV- set this changes the rate by a few
    percent for typical drive directions, and by more for a drive
    along the symmetry axis (see example 1 in docs/examples.md). Which
    form describes your device is a modeling choice; the default keeps
    the published one.

    Since 0.7.0 a drive field with a NaN or infinite component is
    refused with a ValueError (a NaN drive returned NaN before).

    Since 0.8.0 a static field that does not resolve the qubit doublet
    (split by less than 1e-8 of the ground manifold's energy scale; for
    the SnV- set, at most 0.41 uT for fields in the lab x-z plane) is
    refused: the two qubit states, and so
    the Rabi rate, are then set by round-off (at 1e-15 T the rate came
    out 2.5 MHz, where the weak-field limit is 5.9 MHz)."""
    drive = _field_vector(b_drive_lab, "b_drive_lab (the lab-frame drive "
                          "field)")
    eg, vg, ee, ve = solve(params, b_lab, strain_scale)
    _require_split(eg, 0, "qubit (lowest ground)", "Rabi rate")
    bs = lab_to_spin(drive, params.theta_rad, params.phi_rad)
    if full_zeeman:
        h_mw = h_manifold(0.0, 0.0, 0.0, params.f_g, params.delta_g, bs)
    else:
        bx, by, bz = bs
        zee = np.array([[bz, bx - 1j * by], [bx + 1j * by, -bz]])
        h_mw = 0.5 * GAMMA_GHZ_PER_T * np.kron(_I2, zee)
    return float(abs(np.vdot(vg[:, 1], h_mw @ vg[:, 0])))
