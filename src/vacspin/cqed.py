"""Emission into the cavity at any coupling (new in 0.12.0).

`CavityInterface` uses the bad-cavity (Purcell) formulas and refuses
strong coupling. This module solves the emission of one excitation
exactly, at any coupling, so the photon budget holds where the Purcell
formulas do not, and so their error can be read off where they do.

Model (one excitation; rates in Hz as linewidths, so every rate r enters
the equations as 2 pi r). The excited emitter, amplitude a, decays into
two ground states: the spin-conserving one (the coupled C transition)
and the spin-flipping one. Each decay can emit into the cavity mode
(amplitudes c for C, f for the flip line, which are distinguishable by
their ground state) or elsewhere:

    da/dt = -(gamma/2) a - i g c - i g_f f
    dc/dt = -(kappa/2 + i delta) c - i g a
    df/dt = -(kappa/2 + i (delta + omega_q)) f - i g_f a

with gamma the decay rate without the cavity (the bulk lifetime),
split in the ratio lambda0 : 1 between the conserving and the flipping
channel, kappa the cavity linewidth, delta the cavity-emitter detuning
of C and omega_q the qubit frequency (the flip line's extra detuning).
The flip line couples with g_f = g / sqrt(lambda0): its zero-phonon
emission is lambda0 times weaker, with the same Debye-Waller and
branching factors (the assumption behind lambda0). Without lambda0 the
flip channel is left out.

The probability that the excitation leaves through each route is
kappa int |c|^2 dt (and the same for f), gamma int |a|^2 dt split
lambda0 : 1; the integrals of the outer products x x^dagger of the
amplitude vector come from one Lyapunov equation A P + P A^dagger =
-x0 x0^dagger, exactly, and those up to a window tau from
P - e^(A tau) P e^(A^dagger tau) (both computed with NumPy alone: the
Lyapunov equation through its Kronecker form, the exponential by
scaling and squaring). The three probabilities add up to 1
(a check in the tests).

Checks in the tests: at resonance and without the flip line the cavity
share is the closed form 4 g^2 kappa / ((kappa + gamma)(4 g^2 +
kappa gamma)); as g grows it tends to kappa / (kappa + gamma); in the
bad-cavity limit it is the beta = C / (1 + C) of `CavityInterface`;
the cyclicity tends to its `lambda_cav`; and the emission profile
matches a direct integration of the equations.
"""
from __future__ import annotations

import math

import numpy as np

__all__ = ["exact_emission"]


def _lyapunov(a, q):
    """P with A P + P A^dagger = Q, for a small matrix A, through the
    Kronecker form (I x A + conj(A) x I) vec(P) = vec(Q) (column-major
    vec); NumPy only."""
    n = a.shape[0]
    eye = np.eye(n)
    k = np.kron(eye, a) + np.kron(a.conj(), eye)
    vec = np.linalg.solve(k, q.reshape(-1, order="F"))
    p = vec.reshape(n, n, order="F")
    return 0.5 * (p + p.conj().T)


def _expm(a):
    """exp(A) for a small matrix by scaling and squaring with a Taylor
    series of degree 24 (the scaled norm is at most 1/2, where the
    series error is far below double precision); NumPy only."""
    norm = float(np.max(np.sum(np.abs(a), axis=1)))
    s = max(0, int(np.ceil(np.log2(norm / 0.5))) if norm > 0.5 else 0)
    b = a / (2.0 ** s)
    out = np.eye(a.shape[0], dtype=complex)
    term = np.eye(a.shape[0], dtype=complex)
    for j in range(1, 25):
        term = term @ b / j
        out = out + term
    for _ in range(s):
        out = out @ out
    return out


def _pos(name, v, allow_zero=False):
    v = float(v)
    ok = v >= 0 if allow_zero else v > 0
    if not (math.isfinite(v) and ok):
        raise ValueError(f"{name} must be finite and "
                         f"{'>= 0' if allow_zero else '> 0'}")
    return v


def exact_emission(g_hz: float, kappa_hz: float, gamma_hz: float, *,
                   lambda0: float | None = None,
                   omega_q_hz: float | None = None,
                   delta_hz: float = 0.0, window_s: float | None = None,
                   times_s=None) -> dict:
    """Where one excitation of the emitter goes, exactly (module
    docstring).

    g_hz : coupling of the C transition to the cavity (Hz), as
        `CavityInterface.g_hz`.
    kappa_hz : cavity linewidth (Hz). gamma_hz : the emitter's decay
        linewidth without the cavity (Hz; 1 / (2 pi tau_bulk)).
    lambda0, omega_q_hz : the bare cyclicity and the qubit frequency
        (Hz), for the spin-flipping channel (give both or neither).
    delta_hz : cavity-emitter detuning of C (Hz).
    window_s : also the probabilities within the first window_s seconds.
    times_s : also the emission rate into the cavity at these times.

    Returns a dict: p_cavity (C photons out of the cavity), p_flip_cavity
    and p_flip_free (the spin flipped, through the cavity or elsewhere),
    p_free (C decay elsewhere), p_flip (total), cyclicity
    (p_conserve / p_flip, inf without the flip channel), mean_time_s (the
    mean time at which the excitation leaves), strong_coupling (g above
    |kappa - gamma| / 4, where the normal modes split), and, if asked,
    p_cavity_window, p_flip_window and rate_cavity (1/s at times_s).
    """
    g = 2 * math.pi * _pos("g_hz", g_hz, allow_zero=True)
    k = 2 * math.pi * _pos("kappa_hz", kappa_hz)
    gam = 2 * math.pi * _pos("gamma_hz", gamma_hz)
    d = 2 * math.pi * float(delta_hz)
    if not math.isfinite(d):
        raise ValueError("delta_hz must be finite")
    if (lambda0 is None) != (omega_q_hz is None):
        raise ValueError("give lambda0 and omega_q_hz together, or neither")
    flip = lambda0 is not None
    if flip:
        lam = _pos("lambda0", lambda0)
        wq = 2 * math.pi * _pos("omega_q_hz", omega_q_hz)
        gf = g / math.sqrt(lam)
        a = np.array([[-gam / 2, -1j * g, -1j * gf],
                      [-1j * g, -k / 2 - 1j * d, 0.0],
                      [-1j * gf, 0.0, -k / 2 - 1j * (d + wq)]], complex)
        share = lam / (lam + 1.0)
    else:
        a = np.array([[-gam / 2, -1j * g], [-1j * g, -k / 2 - 1j * d]],
                     complex)
        share = 1.0
    n = a.shape[0]
    x0 = np.zeros((n, 1), complex)
    x0[0, 0] = 1.0
    q = -(x0 @ x0.conj().T)
    p = _lyapunov(a, q)

    def split(pm):
        pc = k * pm[1, 1].real
        pf_cav = k * pm[2, 2].real if flip else 0.0
        free = gam * pm[0, 0].real
        return pc, pf_cav, share * free, (1.0 - share) * free

    pc, pfc, pfree, pff = split(p)
    # mean exit time: int t |x|^2-weighted rates = loss-weighted first
    # moment, from A M + M A^dagger = -P (M = int t x x^dagger dt)
    m = _lyapunov(a, -p)
    mc, mfc, mfree, mff = split(m)
    out = {"p_cavity": pc, "p_free": pfree, "p_flip_cavity": pfc,
           "p_flip_free": pff, "p_flip": pfc + pff,
           "cyclicity": (pc + pfree) / (pfc + pff) if flip else math.inf,
           "mean_time_s": mc + mfc + mfree + mff,
           "strong_coupling": bool(g > abs(k - gam) / 4.0)}
    if window_s is not None:
        tau = _pos("window_s", window_s)
        e = _expm(a * tau)
        pw = p - e @ p @ e.conj().T
        wc, wfc, wfree, wff = split(pw)
        out["p_cavity_window"] = wc
        out["p_flip_window"] = wfc + wff
    if times_s is not None:
        t = np.atleast_1d(np.asarray(times_s, dtype=float))
        if not np.all(np.isfinite(t)) or np.any(t < 0):
            raise ValueError("times_s must be finite and >= 0")
        amp = np.array([(_expm(a * ti) @ x0[:, 0])[1] for ti in t])
        out["rate_cavity"] = k * np.abs(amp) ** 2
    return out
