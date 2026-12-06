"""The cavity-coupled interface: transition-resolved Purcell budget.

Everything between the spin and the detector, in the bad-cavity
(Purcell) regime. The decay-rate budget follows Lee et al.,
arXiv:2511.05740: the coupled transition C decays F_C times faster
than in bulk (their Eq. 2), with the Debye-Waller factor eta_DW and the
branching ratio eta_BR (their Eq. 3), and the polarization overlap of
the dipole with the cavity field (their Eqs. 6-10). The quantum
efficiency eta_q, the ideal Purcell factor F_max and the position
overlap are added as in the SnV-on-TFLN study of Mahim et al.
(Optics Express 34(23), 45209-45223 (2026), doi:10.1364/OE.618386;
data doi:10.5281/zenodo.23507013):

    F_max = (3 / 4 pi^2) (lam/n)^3 Q_L / V         ideal Purcell factor
    F_C   = 1 + (F_max - 1) xi_pol xi_pos          the coupled transition
    F_C2  = same, suppressed by the cavity Lorentzian at the qubit
            detuning (the spin-flipping partner)
    a     = eta_q eta_DW eta_BR                    radiative fraction of C
    C     = a (F_C - 1)                            cooperativity
    zeta  = 1 + C                                  lifetime reduction
    beta  = C / (1 + C) = a (F_C - 1) / zeta       photons into the mode
    eta   = beta eta_wg T_link eta_chip eta_det    detected per decay
    Lambda_cav = Lambda_0 zeta / zeta_flip         cavity-boosted cyclicity
    g     = (1/2) sqrt((F_C - 1) kappa gamma_rad,C)  coupling rate, so that
            F_C - 1 = 4 g^2 / (kappa gamma_rad,C) holds as an identity

F_C counts the whole emission of transition C with the cavity present.
Only the added part, (F_C - 1) times the bulk rate, goes into the
cavity mode; the bulk part still goes where it went without the
cavity. So with no overlap (xi = 0) beta, g and C are exactly 0.
Before 0.6.0 beta used F_C instead of F_C - 1 (and g likewise), which
counted the bulk emission of C as cavity photons: beta was 0.342, not
0, with no overlap, and the Q_L = 500 design point of the study's
original submission gave eta = 0.649 instead of 0.615. That form is
still available as ``beta_form="transition"``.

The revised study writes F_C = 1 + F_cav xi_pol xi_pos, with F_cav
from its mode volume and Q_L; here the same kind of formula gives
F_max and F_C = 1 + (F_max - 1) xi_pol xi_pos, so the two conventions
differ by 1 in the Purcell factor (for its F_cav = 81, F_C = 28 there
and 27.67 here). Its decay rate
(its Eq. 1) also adds the cavity-enhanced emission of the D line,
eta_q eta_DW (1 - eta_BR) (F_D - 1). By default `zeta` and `beta` here
leave that term out (`f_partner` reports F_D when `delta_partner_hz` is
given): at the revised design point (Q_L = 870, F_C = 28, F_D = 3.4)
zeta is then smaller by that term, 10.23 instead of 10.50, and so beta
is 0.902 instead of 0.905 (tests/test_revised_study.py). Since 0.9.0,
``include_d_line=True`` adds the term (tests/test_fourlevel.py).

with V in units of (lam/n)^3 and kappa = f_cav / Q_L. In the g formula
all three rates are in the same units: g_hz and kappa_hz are in Hz, and
the radiative rate gamma_rad,C (1/s) enters as the linewidth
gamma_rad,C / (2 pi) in Hz. `xi_pol_overlap`
gives the polarisation overlap sin^2(theta) (1 + sin 2 psi)/2 of a
<111> dipole with a linearly polarised cavity mode (2/3 at psi = 45 deg
for <100>-oriented diamond).

Validity is physics, not paperwork, so it is computed rather than
assumed: the `validity` dict carries the bad-cavity, weak-coupling and
spin-selectivity conditions, and `require_valid()` refuses -- with the
failing conditions named -- instead of returning numbers whose
derivation no longer applies.
"""
from __future__ import annotations

from typing import Optional

import numpy as np

from .params import EmissionBudget

__all__ = ["purcell_max", "lorentzian_suppression", "xi_pol_overlap",
           "CavityInterface", "purcell_from_lifetimes"]

# exact_emission lives in vacspin.cqed (new in 0.12.0)


def purcell_max(q_loaded, v_rel):
    """Ideal Purcell factor F = (3/4 pi^2) Q/V, V in (lam/n)^3."""
    q, v = float(q_loaded), float(v_rel)
    if not (q > 0 and v > 0 and np.isfinite(q) and np.isfinite(v)):
        raise ValueError("Q and V must be positive and finite")
    return 3.0 / (4.0 * np.pi ** 2) * q / v


def lorentzian_suppression(delta_hz, f_cav_hz, q_loaded):
    """Purcell reduction of a transition detuned by delta from the
    cavity: L = 1 / (1 + (2 Q delta / f_cav)^2). Exactly 1 on
    resonance and exactly 1/2 at delta = f_cav / (2 Q) = kappa/2."""
    if not (f_cav_hz > 0 and q_loaded > 0 and np.isfinite(f_cav_hz)
            and np.isfinite(q_loaded)):
        raise ValueError("f_cav_hz and Q must be positive and finite")
    if not np.isfinite(delta_hz):
        raise ValueError("delta_hz must be finite")
    x = 2.0 * float(q_loaded) * float(delta_hz) / float(f_cav_hz)
    return 1.0 / (1.0 + x * x)


# the angle between a <111> axis and the normal of a (001) surface,
# arccos(1/sqrt 3) = 54.7356103... degrees
_THETA_111_DEG = float(np.degrees(np.arccos(1.0 / np.sqrt(3.0))))


def xi_pol_overlap(theta_deg: float = _THETA_111_DEG,
                   psi_deg: float = 45.0) -> float:
    """Polarization overlap |mu_hat . e_cav|^2 of a <111> dipole with a
    linearly polarized in-plane cavity mode:
    sin^2(theta) (1 + sin 2 psi) / 2, equal to 2/3 at psi = 45 deg for
    theta = arccos(1/sqrt 3) (a <100>-oriented sample). Both angles
    are in degrees and must be finite (since 0.5.0 a NaN or infinite
    angle is refused instead of returning NaN).

    Since 0.10.0 the default theta is arccos(1/sqrt 3) to full
    precision, so the default overlap is 2/3 to round-off. Before, the
    default was the rounded 54.7356 degrees, which gave 0.66666650
    (2.5e-7 below 2/3)."""
    th, ps = float(theta_deg), float(psi_deg)
    if not (np.isfinite(th) and np.isfinite(ps)):
        raise ValueError("theta_deg and psi_deg must be finite angles in "
                         "degrees")
    th = np.deg2rad(th)
    ps = np.deg2rad(ps)
    return float(np.sin(th) ** 2 * (1.0 + np.sin(2.0 * ps)) / 2.0)


class CavityInterface:
    """All derived quantities of one cavity-coupled color center.

    Parameters
    ----------
    q_loaded : loaded quality factor of the cavity.
    v_rel : mode volume in units of (lam/n)^3.
    eta_wg : fraction of cavity decay leaving through the collection
        port (kappa_wg / kappa_total), in [0, 1].
    budget : `EmissionBudget` of the emitter (cited).
    lambda0 : bare (no-cavity) cyclicity of the operating point --
        compute it with `vacspin.cyclicity` from your spin parameters
        and field, or measure it.
    omega_q_hz : qubit frequency (Hz), the detuning of the
        spin-flipping partner transition.
    xi_pol, xi_pos : polarisation and position overlap of the emitter
        with the cavity field, each in [0, 1].
    t_link, eta_chip, eta_det : downstream transfer, routing and
        detector efficiencies, each in [0, 1] (defaults 1: the
        cavity-only budget).
    delta_partner_hz : optional detuning of a competing SAME-spin
        transition (e.g. the D line); when given, its Purcell factor
        F_partner and the selectivity condition kappa < delta are
        reported.
    beta_form : "purcell" (default since 0.6.0) counts only the
        cavity-added emission, (F_C - 1), as photons into the mode.
        "transition" reproduces vacspin 0.5.0 and earlier, which used
        F_C for beta, g and the cooperativity.
    include_d_line : (new in 0.9.0) when True, the partner line given
        by `delta_partner_hz` is the D line, and its cavity-added
        emission eta_q eta_DW (1 - eta_BR) (F_partner - 1) is added to
        `zeta` (and so to `gamma_cav`), to `beta` = (zeta - 1) / zeta
        and to `eta`, as in Eq. 1 of the revised source study. The same
        term is added to the spin-flip channel's zeta, so the D-line
        decay keeps the C line's spin branching and `lambda_cav` stays
        close to the bare cyclicity in a broad cavity. Needs
        `delta_partner_hz` (the C-D spacing, about the ground-state
        splitting) and the default beta_form. `g_hz` and
        `cooperativity` stay those of the coupled C transition.

    Everything is computed in __init__; `validity` holds the regime
    checks and `require_valid()` refuses when any fails.

    Since 0.7.0 the default form refuses a cavity whose ideal Purcell
    factor F_max is below 1 when the emitter overlaps the mode at all
    (Q_L / V below 4 pi^2 / 3, about 13.2, for example a large-volume
    resonator with Q_L = 1000 and V = 100): then F_C < 1, and the
    cavity-mode share a (F_C - 1) / zeta would be negative. 0.6.0
    returned a negative `beta` and `eta` and a NaN `g_hz` there.
    """

    def __init__(self, q_loaded, v_rel, eta_wg, budget: EmissionBudget,
                 lambda0, omega_q_hz, xi_pol, xi_pos=1.0,
                 t_link=1.0, eta_chip=1.0, eta_det=1.0,
                 delta_partner_hz=None, beta_form: str = "purcell",
                 include_d_line: bool = False):
        for name, v in (("eta_wg", eta_wg), ("xi_pol", xi_pol),
                        ("xi_pos", xi_pos), ("t_link", t_link),
                        ("eta_chip", eta_chip), ("eta_det", eta_det)):
            if not (0.0 <= float(v) <= 1.0):
                raise ValueError(f"{name} must be in [0, 1]")
        if lambda0 <= 0 or not np.isfinite(lambda0):
            raise ValueError("lambda0 must be a finite positive "
                             "cyclicity (compute or measure it)")
        if not (omega_q_hz > 0 and np.isfinite(omega_q_hz)):
            raise ValueError("omega_q_hz must be positive and finite")
        for name, v in (("q_loaded", q_loaded), ("v_rel", v_rel)):
            if not (float(v) > 0 and np.isfinite(float(v))):
                raise ValueError(f"{name} must be positive and finite")
        if delta_partner_hz is not None and not (
                float(delta_partner_hz) > 0
                and np.isfinite(float(delta_partner_hz))):
            raise ValueError("delta_partner_hz must be positive and "
                             "finite (the partner line's detuning "
                             "from the cavity, Hz)")
        if beta_form not in ("purcell", "transition"):
            raise ValueError('beta_form must be "purcell" (the default) '
                             'or "transition" (the form used before '
                             f'0.6.0), not {beta_form!r}')
        if not isinstance(include_d_line, bool):
            raise ValueError("include_d_line must be True or False")
        if include_d_line and delta_partner_hz is None:
            raise ValueError("include_d_line=True needs delta_partner_hz, "
                             "the detuning of the D line from the cavity "
                             "(Hz; about the ground-state splitting)")
        if include_d_line and beta_form != "purcell":
            raise ValueError('include_d_line=True works with the default '
                             'beta_form="purcell" only')
        self.beta_form = beta_form
        self.include_d_line = include_d_line
        self.q = float(q_loaded)
        self.v = float(v_rel)
        self.budget = budget
        self.f_cav_hz = 299792458.0 / (budget.zpl_nm * 1e-9)
        self.kappa_hz = self.f_cav_hz / self.q
        self.omega_q_hz = float(omega_q_hz)

        a = budget.radiative_fraction
        self.f_max = purcell_max(q_loaded, v_rel)
        self.f_c = 1.0 + (self.f_max - 1.0) * xi_pol * xi_pos
        if beta_form == "purcell" and self.f_c < 1.0 - 1e-12:
            # F_max < 1 with some overlap: the cavity-added emission
            # F_C - 1 would be negative, and with it beta, eta, g and C
            # (0.6.0 returned a negative beta and eta and a NaN g)
            raise ValueError(
                f"the ideal Purcell factor F_max = {self.f_max:.4g} "
                f"(Q_L = {self.q:.4g}, V = {self.v:.4g} (lam/n)^3) is "
                "below 1, so F_C - 1 = "
                f"{self.f_c - 1.0:.3g} < 0 and the photon share of the "
                "cavity mode would be negative. This budget needs "
                "F_max >= 1 (Q_L / V >= 4 pi^2 / 3, about 13.2); raise "
                "Q_L or lower V")
        lc2 = lorentzian_suppression(omega_q_hz, self.f_cav_hz, self.q)
        self.f_c2 = 1.0 + (self.f_max - 1.0) * xi_pol * xi_pos * lc2
        self.f_partner = None
        if delta_partner_hz is not None:
            self.f_partner = 1.0 + (self.f_max - 1.0) * xi_pol * xi_pos \
                * lorentzian_suppression(delta_partner_hz,
                                         self.f_cav_hz, self.q)
        # the D line's cavity-added emission (0 unless include_d_line)
        self.d_term = 0.0
        if include_d_line:
            self.d_term = (budget.eta_q * budget.eta_dw
                           * (1.0 - budget.eta_br)
                           * max(self.f_partner - 1.0, 0.0))
        self.zeta = 1.0 + a * (self.f_c - 1.0) + self.d_term
        zeta_flip = 1.0 + a * (self.f_c2 - 1.0) + self.d_term
        self.gamma_cav = budget.gamma0 * self.zeta        # 1/s
        self.tau_cav_s = 1.0 / self.gamma_cav
        self.lambda_cav = float(lambda0) * self.zeta / zeta_flip
        # the cavity-mode share of transition C's enhanced emission
        # (max: F_max equal to 1 up to round-off must not give a share
        # of -1e-16)
        f_mode = (max(self.f_c - 1.0, 0.0) if beta_form == "purcell"
                  else self.f_c)
        self.beta = (a * f_mode + self.d_term) / self.zeta
        self.eta_wg = float(eta_wg)
        self.downstream = (self.eta_wg * float(t_link) * float(eta_chip)
                           * float(eta_det))
        self.lambda0 = float(lambda0)
        self.eta = (self.beta * self.eta_wg * float(t_link)
                    * float(eta_chip) * float(eta_det))
        # coupling rate defined so F_C - 1 = 4 g^2 / (kappa gamma_rad,C)
        # (F_C for beta_form="transition"), every rate in Hz: the decay
        # rates (1/s) become linewidths gamma / (2 pi) in Hz, as in the
        # bad-cavity check below
        gamma_rad_c_hz = budget.gamma0 * a / (2.0 * np.pi)
        self.g_hz = 0.5 * np.sqrt(f_mode * self.kappa_hz
                                  * gamma_rad_c_hz)
        self.cooperativity = (4.0 * self.g_hz ** 2
                              / (self.kappa_hz * budget.gamma0
                                 / (2.0 * np.pi)))
        gamma_cav_hz = self.gamma_cav / (2.0 * np.pi)
        self.validity = dict(
            spin_selectivity=bool(gamma_cav_hz < omega_q_hz / 5.0),
            bad_cavity=bool(gamma_cav_hz < self.kappa_hz / 10.0),
            weak_coupling=bool(self.g_hz < self.kappa_hz / 10.0),
        )
        if delta_partner_hz is not None:
            self.validity["partner_selectivity"] = \
                bool(self.kappa_hz < float(delta_partner_hz))

    def require_valid(self):
        """Refuse -- naming the failed conditions -- unless every
        regime assumption behind the formulas above holds."""
        bad = [k for k, ok in self.validity.items() if not ok]
        if bad:
            raise ValueError(
                "interface outside its regime of validity: "
                f"{', '.join(bad)} failed. The Purcell/rate formulas "
                "assume the bad-cavity, weak-coupling, spin-selective "
                "regime; change Q_L, V or the operating point.")
        return self

    def exact(self, window_s=None, times_s=None, delta_hz=0.0):
        """The emission of this interface solved at any coupling (new in
        0.12.0; `vacspin.cqed.exact_emission` with this interface's
        g_hz, kappa_hz, bulk linewidth gamma0 / (2 pi), lambda0 and
        qubit frequency). Adds eta_exact, the detected photons per decay
        (p_cavity times eta_wg, t_link, eta_chip and eta_det), and works
        where `require_valid` refuses. In the bad-cavity limit p_cavity
        tends to `beta` and the cyclicity to `lambda_cav` (to order
        1 / lambda0); the D-line term of include_d_line is not in it."""
        from .cqed import exact_emission
        out = exact_emission(self.g_hz, self.kappa_hz,
                             self.budget.gamma0 / (2.0 * np.pi),
                             lambda0=self.lambda0,
                             omega_q_hz=self.omega_q_hz, delta_hz=delta_hz,
                             window_s=window_s, times_s=times_s)
        out["eta_exact"] = out["p_cavity"] * self.downstream
        return out

    def summary(self):
        out = dict(q_loaded=self.q, v_rel=self.v, f_max=self.f_max,
                   f_c=self.f_c, f_c2=self.f_c2, zeta=self.zeta,
                   tau_cav_ns=self.tau_cav_s * 1e9,
                   lambda_cav=self.lambda_cav, beta=self.beta,
                   eta=self.eta, g_mhz=self.g_hz / 1e6,
                   kappa_ghz=self.kappa_hz / 1e9,
                   cooperativity=self.cooperativity,
                   validity=dict(self.validity))
        if self.f_partner is not None:
            out["f_partner"] = self.f_partner
        if self.include_d_line:
            out["d_term"] = self.d_term
        return out


def _lifetime_input(value, sigma, name):
    """(value, sigma) of a lifetime given as a number or a LifetimeFit."""
    from .lab import LifetimeFit
    if isinstance(value, LifetimeFit):
        if sigma not in (None, 0, 0.0):
            raise ValueError(f"{name} is a LifetimeFit, which carries its "
                             "own error bar; leave its sigma out")
        return float(value.tau_s), float(value.sigma_tau_s)
    try:
        v = float(value)
        e = 0.0 if sigma is None else float(sigma)
    except (TypeError, ValueError):
        raise ValueError(f"{name} must be a lifetime in seconds or a "
                         "LifetimeFit") from None
    if not (np.isfinite(v) and v > 0.0):
        raise ValueError(f"{name} must be a positive, finite lifetime "
                         "in seconds")
    if not (np.isfinite(e) and e >= 0.0):
        raise ValueError(f"the error bar of {name} must be finite and "
                         ">= 0")
    return v, e


def purcell_from_lifetimes(tau_ref_s, tau_cav_s,
                           sigma_ref_s: Optional[float] = None,
                           sigma_cav_s: Optional[float] = None,
                           budget: Optional[EmissionBudget] = None,
                           kappa_hz: Optional[float] = None,
                           sigma_kappa_hz: float = 0.0,
                           delta_partner_hz: Optional[float] = None,
                           include_d_line: bool = False) -> dict:
    """The cavity budget measured from two lifetimes (new in 0.8.0).

    The inverse of `CavityInterface` for a lab that has measured the
    excited-state lifetime of one emitter twice: `tau_ref_s` with the
    cavity tuned far away (or in bulk) and `tau_cav_s` with the cavity
    on resonance with the coupled line. In the budget of
    `CavityInterface` the lifetime shortens by zeta = 1 + C, so

        zeta = tau_ref / tau_cav,     C = zeta - 1 (cooperativity),
        beta = C / (1 + C) = 1 - tau_cav / tau_ref (photons into the mode),
        F_C = 1 + C / a (Purcell factor of the coupled line; needs the
            radiative fraction a = eta_q eta_DW eta_BR of `budget`),
        g = (1/2) sqrt(C kappa / (2 pi tau_ref)) (coupling rate in Hz;
            needs the cavity linewidth `kappa_hz`, f_cav / Q_L in Hz).

    zeta, C and beta need nothing but the two lifetimes. Each lifetime
    is a number in seconds with an optional 1-sigma error bar, or a
    `LifetimeFit` from `fit_lifetime_histogram` (which carries its own).
    The error bars are independent and are carried through by
    first-order propagation J cov J^T, with the exact derivatives of the
    formulas above.

    Returns dict(values, sigma, cov, names): `values` and `sigma` map
    each name ("zeta", "cooperativity", "beta", then "f_c" with a
    budget and "g_hz" with kappa_hz) to its value and error bar, and
    `cov` is their covariance matrix in the order of `names`.

    include_d_line=True (new in 0.10.0) is the exact inverse of
    `CavityInterface(..., include_d_line=True)`: the cavity also speeds
    up the D line, `delta_partner_hz` (Hz) away, so part of the
    shortening is D-line emission. In that budget
    zeta - 1 = a (F_C - 1) + b (F_D - 1), with b = eta_q eta_DW
    (1 - eta_BR) and F_D - 1 = (F_C - 1) L, where
    L = 1 / (1 + (2 delta_partner_hz / kappa_hz)^2) is the cavity's
    Lorentzian at the D line. So

        F_C = 1 + (zeta - 1) / (a + b L),   F_D = 1 + (F_C - 1) L,
        cooperativity = a (F_C - 1) (the C line alone, as in
            CavityInterface), g from that cooperativity as above,

    while zeta and beta = (zeta - 1) / zeta keep their meaning. It needs
    `budget`, `kappa_hz` and `delta_partner_hz`, and adds "f_partner"
    (F_D) to the results. The error bar of `kappa_hz` also reaches F_C
    through L. Without it (the default) every result is as before.

    Refuses (ValueError): lifetimes that are not positive and finite,
    negative or non-finite error bars, a cavity lifetime that is not
    shorter than the reference (no Purcell enhancement to measure),
    a cooperativity whose error bar exceeds a quarter of its value
    (first-order error bars are then not reliable), and a `kappa_hz`
    that is not positive and finite; since 0.10.0 also `include_d_line`
    that is not True or False, True without `budget`, `kappa_hz` or
    `delta_partner_hz`, and a `delta_partner_hz` that is not positive
    and finite.
    """
    t_r, s_r = _lifetime_input(tau_ref_s, sigma_ref_s, "tau_ref_s")
    t_c, s_c = _lifetime_input(tau_cav_s, sigma_cav_s, "tau_cav_s")
    if budget is not None and not isinstance(budget, EmissionBudget):
        raise ValueError("budget must be an EmissionBudget")
    if not isinstance(include_d_line, bool):
        raise ValueError("include_d_line must be True or False")
    if include_d_line:
        if budget is None or kappa_hz is None or delta_partner_hz is None:
            raise ValueError("include_d_line=True needs budget, kappa_hz and "
                             "delta_partner_hz (the D line's detuning from "
                             "the cavity, Hz)")
        try:
            dlt = float(delta_partner_hz)
        except (TypeError, ValueError):
            dlt = float("nan")
        if not (np.isfinite(dlt) and dlt > 0.0):
            raise ValueError("delta_partner_hz must be positive and finite "
                             "(the D line's detuning from the cavity, Hz)")
    if not t_c < t_r:
        raise ValueError(
            f"the cavity lifetime ({t_c:.4g} s) is not shorter than the "
            f"reference lifetime ({t_r:.4g} s): no Purcell enhancement "
            "to measure")
    zeta = t_r / t_c
    c = zeta - 1.0
    # derivatives with respect to (tau_ref, tau_cav, kappa)
    names = ["zeta", "cooperativity", "beta"]
    vals = [zeta, c, c / zeta]
    rows = [[1.0 / t_c, -t_r / t_c ** 2, 0.0],
            [1.0 / t_c, -t_r / t_c ** 2, 0.0],
            [t_c / t_r ** 2, -1.0 / t_r, 0.0]]
    if budget is not None:
        a = budget.radiative_fraction
        names.append("f_c")
        vals.append(1.0 + c / a)
        rows.append([1.0 / (a * t_c), -t_r / (a * t_c ** 2), 0.0])
    s_k = 0.0
    if kappa_hz is not None:
        try:
            kap = float(kappa_hz)
            s_k = float(sigma_kappa_hz)
        except (TypeError, ValueError):
            kap = s_k = float("nan")
        if not (np.isfinite(kap) and kap > 0.0):
            raise ValueError("kappa_hz must be a positive, finite cavity "
                             "linewidth in Hz")
        if not (np.isfinite(s_k) and s_k >= 0.0):
            raise ValueError("sigma_kappa_hz must be finite and >= 0")
        if include_d_line:
            return _purcell_with_d_line(t_r, s_r, t_c, s_c, budget, kap,
                                        s_k, dlt)
        g = 0.5 * np.sqrt(c * kap / (2.0 * np.pi * t_r))
        names.append("g_hz")
        vals.append(float(g))
        # d ln g = (d ln C + d ln kappa - d ln tau_ref) / 2
        rows.append([g * (0.5 / (c * t_c) - 0.5 / t_r),
                     -g * 0.5 * t_r / (c * t_c ** 2),
                     g * 0.5 / kap])
    jac = np.array(rows)
    cov = jac @ np.diag([s_r ** 2, s_c ** 2, s_k ** 2]) @ jac.T
    sig = np.sqrt(np.maximum(np.diag(cov), 0.0))
    _require_precise_cooperativity(c, sig[1])
    return {"values": dict(zip(names, (float(v) for v in vals))),
            "sigma": dict(zip(names, (float(v) for v in sig))),
            "cov": cov, "names": tuple(names)}


def _require_precise_cooperativity(c, sigma_c):
    if sigma_c > 0.25 * c:
        raise ValueError(
            f"the cooperativity {c:.4g} +/- {sigma_c:.2g} is not determined "
            "to better than a quarter of its value, where first-order "
            "error bars are not reliable; measure the lifetimes more "
            "precisely")


def _purcell_with_d_line(t_r, s_r, t_c, s_c, budget, kap, s_k, dlt):
    """`purcell_from_lifetimes(..., include_d_line=True)` (since 0.10.0):
    the inverse of the CavityInterface budget with the D-line term, with
    exact first-order derivatives with respect to (tau_ref, tau_cav,
    kappa)."""
    a = budget.radiative_fraction
    b = budget.eta_q * budget.eta_dw * (1.0 - budget.eta_br)
    zeta = t_r / t_c
    c_tot = zeta - 1.0                          # C and D lines together
    dc = np.array([1.0 / t_c, -t_r / t_c ** 2, 0.0])
    u = (2.0 * dlt / kap) ** 2
    lor = 1.0 / (1.0 + u)                       # Lorentzian at the D line
    dlor = np.array([0.0, 0.0, 2.0 * u * lor ** 2 / kap])
    den = a + b * lor
    fm1 = c_tot / den                           # F_C - 1
    dfm1 = dc / den - c_tot * b * dlor / den ** 2
    coop = a * fm1                              # the C line alone
    g = 0.5 * np.sqrt(coop * kap / (2.0 * np.pi * t_r))
    # d ln g = (d ln coop + d ln kappa - d ln tau_ref) / 2
    dg = 0.5 * g * (dfm1 / fm1 + np.array([-1.0 / t_r, 0.0, 1.0 / kap]))
    names = ("zeta", "cooperativity", "beta", "f_c", "g_hz", "f_partner")
    vals = (zeta, coop, c_tot / zeta, 1.0 + fm1, g, 1.0 + fm1 * lor)
    jac = np.array([dc, a * dfm1,
                    [t_c / t_r ** 2, -1.0 / t_r, 0.0],
                    dfm1, dg, dfm1 * lor + fm1 * dlor])
    cov = jac @ np.diag([s_r ** 2, s_c ** 2, s_k ** 2]) @ jac.T
    sig = np.sqrt(np.maximum(np.diag(cov), 0.0))
    _require_precise_cooperativity(coop, sig[1])
    return {"values": dict(zip(names, (float(v) for v in vals))),
            "sigma": dict(zip(names, (float(v) for v in sig))),
            "cov": cov, "names": tuple(names)}
