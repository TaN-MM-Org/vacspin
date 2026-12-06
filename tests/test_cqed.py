"""Tests for vacspin.cqed (new in 0.12.0): the emission of one
excitation into a cavity at any coupling."""
import math

import numpy as np
import pytest

import vacspin as vs
from vacspin.cqed import exact_emission

CASES = [(1e9, 10e9, 0.1e9), (5e9, 10e9, 0.1e9), (3e9, 2e9, 0.5e9),
         (20e9, 1e9, 1e9)]


def test_probabilities_add_up_and_resonant_closed_form():
    for g, k, ga in CASES:
        r = exact_emission(g, k, ga)
        assert abs(r["p_cavity"] + r["p_free"] - 1) < 1e-12
        want = 4 * g * g * k / ((k + ga) * (4 * g * g + k * ga))
        assert abs(r["p_cavity"] - want) < 1e-12
        r = exact_emission(g, k, ga, lambda0=50, omega_q_hz=5e9,
                           delta_hz=0.3e9)
        tot = r["p_cavity"] + r["p_free"] + r["p_flip"]
        assert abs(tot - 1) < 1e-12
    # very strong coupling: every excitation leaves by the faster of the
    # two losses of the polariton, kappa / (kappa + gamma)
    r = exact_emission(1e13, 2e9, 0.5e9)
    assert abs(r["p_cavity"] - 2 / 2.5) < 1e-6


def test_no_coupling():
    r = exact_emission(0.0, 5e9, 0.04e9, lambda0=100, omega_q_hz=3e9)
    assert r["p_cavity"] == 0 and r["p_flip_cavity"] == 0
    assert abs(r["cyclicity"] - 100) < 1e-9
    assert abs(r["mean_time_s"] - 1 / (2 * math.pi * 0.04e9)) < 1e-18


def test_against_direct_integration():
    solve_ivp = pytest.importorskip("scipy.integrate").solve_ivp
    g, k, ga, lam, wq, dl = 2e9, 5e9, 0.3e9, 40, 3e9, 1e9
    r = exact_emission(g, k, ga, lambda0=lam, omega_q_hz=wq, delta_hz=dl,
                       window_s=0.2e-9, times_s=[0.1e-9, 0.5e-9])
    G, K, Ga, Wq, D = (2 * math.pi * v for v in (g, k, ga, wq, dl))
    gf = G / math.sqrt(lam)
    A = np.array([[-Ga / 2, -1j * G, -1j * gf],
                  [-1j * G, -K / 2 - 1j * D, 0],
                  [-1j * gf, 0, -K / 2 - 1j * (D + Wq)]])

    def f(t, y):
        dx = A @ (y[:3] + 1j * y[3:])
        return np.r_[dx.real, dx.imag]
    sol = solve_ivp(f, (0, 5e-9), [1, 0, 0, 0, 0, 0], rtol=1e-11,
                    atol=1e-14, dense_output=True)
    t = np.linspace(0, 5e-9, 200001)
    y = sol.sol(t)
    x = y[:3] + 1j * y[3:]
    trap = lambda v, tt: np.sum(0.5 * (v[1:] + v[:-1]) * np.diff(tt))  # noqa
    assert abs(K * trap(abs(x[1]) ** 2, t) - r["p_cavity"]) < 1e-8
    w = t <= 0.2e-9
    assert abs(K * trap(abs(x[1][w]) ** 2, t[w]) - r["p_cavity_window"]) \
        < 1e-8
    flip = K * trap(abs(x[2]) ** 2, t) + Ga / (lam + 1) * trap(
        abs(x[0]) ** 2, t)
    assert abs(flip - r["p_flip"]) < 1e-8
    loss = K * abs(x[1]) ** 2 + K * abs(x[2]) ** 2 + Ga * abs(x[0]) ** 2
    assert abs(trap(t * loss, t) / r["mean_time_s"] - 1) < 1e-7
    ys = sol.sol([0.1e-9, 0.5e-9])
    rate = K * np.abs(ys[1] + 1j * ys[4]) ** 2
    assert np.allclose(rate, r["rate_cavity"], rtol=1e-8)


def test_bad_cavity_limit_is_the_purcell_budget():
    b = vs.snv_emission()
    it = vs.CavityInterface(500, 1.0, 0.9, b, lambda0=2244,
                            omega_q_hz=3.7e9, xi_pol=2 / 3)
    assert all(it.validity.values())
    e = it.exact()
    assert abs(e["p_cavity"] / it.beta - 1) < 1e-3
    assert abs(e["cyclicity"] / it.lambda_cav - 1) < 1e-3
    assert abs(e["eta_exact"] - e["p_cavity"] * 0.9) < 1e-15
    assert not e["strong_coupling"]


def test_strong_coupling_where_the_budget_refuses():
    b = vs.snv_emission()
    it = vs.CavityInterface(1e5, 0.5, 0.9, b, lambda0=2244,
                            omega_q_hz=3.7e9, xi_pol=2 / 3)
    with pytest.raises(ValueError, match="regime"):
        it.require_valid()
    e = it.exact()
    assert e["strong_coupling"]
    # the bad-cavity cyclicity is several times off here
    assert it.lambda_cav / e["cyclicity"] > 3
    assert abs(e["p_cavity"] + e["p_free"] + e["p_flip"] - 1) < 1e-12


def test_refusals():
    with pytest.raises(ValueError):
        exact_emission(-1.0, 1e9, 1e8)
    with pytest.raises(ValueError):
        exact_emission(1e9, 0.0, 1e8)
    with pytest.raises(ValueError, match="together"):
        exact_emission(1e9, 1e9, 1e8, lambda0=10)
    with pytest.raises(ValueError):
        exact_emission(1e9, 1e9, 1e8, times_s=[-1.0])


def test_numpy_lyapunov_and_exponential():
    from vacspin.cqed import _expm, _lyapunov
    rng = np.random.default_rng(1)
    for _ in range(20):
        a = rng.normal(size=(3, 3)) + 1j * rng.normal(size=(3, 3)) \
            - 4 * np.eye(3)
        q = rng.normal(size=(3, 3))
        q = -(q @ q.T)
        p = _lyapunov(a, q)
        assert np.allclose(a @ p + p @ a.conj().T, q, atol=1e-10)
        # exp(A t) against its own differential equation, by halving
        e1 = _expm(a * 0.3)
        assert np.allclose(_expm(a * 0.15) @ _expm(a * 0.15), e1,
                           atol=1e-12)
    w = np.array([1.0, -2.0, 0.5])
    v = rng.normal(size=(3, 3))
    a = v @ np.diag(w) @ np.linalg.inv(v)
    assert np.allclose(_expm(a), v @ np.diag(np.exp(w)) @ np.linalg.inv(v),
                       rtol=1e-11, atol=1e-11)
    sl = pytest.importorskip("scipy.linalg")
    a = rng.normal(size=(3, 3)) + 1j * rng.normal(size=(3, 3)) - 3 * np.eye(3)
    assert np.allclose(_expm(a * 2.0), sl.expm(a * 2.0), atol=1e-12)
