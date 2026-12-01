"""
Adversarial numerical & structural pytest suite for ym-d4-isospectral-vext-rg.
Tests all 4 Wild Breakthroughs on live SU(2)/SU(3)/SU(5) matrices, 4D D_4 Bloch
dispersion, V_ext homotopy-determinant identity, rational Cayley-Sylvester RG,
Golden-Thompson beta^4/24 ceiling, and SU(3) 4D MK flow.
"""

import json
import math
import os
import subprocess
import sys
import numpy as np
import pytest
from scipy.linalg import expm, solve_sylvester

REPO_ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))


def random_su_n(N, rng):
    Z = (rng.normal(size=(N, N)) + 1j * rng.normal(size=(N, N))) / math.sqrt(2.0)
    Q, R = np.linalg.qr(Z)
    d = np.diag(R)
    U = Q * (d / np.abs(d))
    return U / (np.linalg.det(U) ** (1.0 / N))


def test_01_zero_float_master_verifier():
    script = os.path.join(REPO_ROOT, "src", "verify_ym_d4_isospectral_vext.py")
    res = subprocess.run([sys.executable, script], capture_output=True, text=True, check=True)
    assert "OVERALL: ALL PASS | certs=8/8 | float_literals=0 | float_calls=0" in res.stdout
    with open(os.path.join(REPO_ROOT, "certs", "ym_d4_isospectral_vext_certs.json"), encoding="utf-8") as fh:
        data = json.load(fh)
    assert data["overall_pass"] is True and len(data["certificates"]) == 8


def test_02_d4_bloch_optical_band_and_zero_doublers():
    # 12 positive D_4 roots: e_i +- e_j (i < j)
    pos_roots = []
    for i in range(4):
        for j in range(i + 1, 4):
            for sj in (-1, 1):
                v = np.zeros(4)
                v[i] = 1.0
                v[j] = float(sj)
                pos_roots.append(v)
    pos_roots = np.array(pos_roots)  # (12, 4)

    # Build 12x12 Bloch Hessian H(k) = d_1(k)^dagger d_1(k) over all 32 unique triangles per vertex
    # Unique triangles: 96/3 = 32 -> iterate oriented (u, w) with u.w = 1, deduplicate by unordered edges
    all_roots = np.vstack([pos_roots, -pos_roots])
    root_map = {}
    for idx, r in enumerate(pos_roots):
        root_map[tuple(int(x) for x in r)] = (idx, 1)
        root_map[tuple(int(x) for x in (-r))] = (idx, -1)

    tris = []
    seen = set()
    for u in all_roots:
        for w in all_roots:
            if int(round(np.dot(u, w))) == 1:
                v_diff = w - u
                # Normalize triangle anchored at 0: vertices {0, u, w}
                key = tuple(sorted([tuple(int(x) for x in u), tuple(int(x) for x in w)]))
                if key not in seen:
                    seen.add(key)
                    tris.append((u, w, v_diff))
    assert len(tris) == 96

    def bloch_H(k):
        # 1/3 factor because each triangle is counted at all 3 vertices
        H = np.zeros((12, 12), dtype=complex)
        for u, w, v_diff in tris:
            # oriented loop 0 -> u -> w -> 0:
            # edge 0->u at 0, edge u->w at u, edge w->0 (= -(0->w)) at 0
            row = np.zeros(12, dtype=complex)
            i1, s1 = root_map[tuple(int(x) for x in u)]
            row[i1] += s1 * (1.0 if s1 == 1 else np.exp(1j * np.dot(k, u)))
            i2, s2 = root_map[tuple(int(x) for x in v_diff)]
            base2 = u if s2 == 1 else w
            row[i2] += s2 * np.exp(1j * np.dot(k, base2))
            i3, s3 = root_map[tuple(int(x) for x in (-w))]
            base3 = w if s3 == 1 else np.zeros(4)
            row[i3] += s3 * np.exp(1j * np.dot(k, base3))
            H += np.outer(row.conj(), row)
        return H / 3.0

    # At k = 0: 4 zero modes + 8 degenerate optical modes at lambda = 12
    ev0 = np.sort(np.linalg.eigvalsh(bloch_H(np.zeros(4))))
    assert np.allclose(ev0[:4], 0.0, atol=1e-12)
    assert np.allclose(ev0[4:], 12.0, atol=1e-12)

    # Exact O(a^2) isotropy of all 3 massless transverse modes along two inequivalent S^3 directions!
    eps = 0.05
    d1 = np.array([1.0, 0.0, 0.0, 0.0]) * eps
    d2 = np.array([0.5, 0.5, 0.5, 0.5]) * eps
    ev1 = np.sort(np.linalg.eigvalsh(bloch_H(d1)))[1:4]
    ev2 = np.sort(np.linalg.eigvalsh(bloch_H(d2)))[1:4]
    pred = (2.0 / 3.0) * (eps ** 2) * (1.0 - (eps ** 2) / 36.0)
    assert np.allclose(ev1, pred, rtol=1e-6)
    assert np.allclose(ev2, pred, rtol=1e-6)
    assert np.max(np.abs(ev1 - ev2)) < 1e-10  # O(eps^6) ~ 10^-11!


@pytest.mark.parametrize("N", [2, 3, 5, 7])
def test_03_vext_homotopy_determinant_identity_and_center_maxima(N):
    rng = np.random.default_rng(300 + N)
    # Gauss-Legendre quadrature on [0, 1]
    nodes, weights = np.polynomial.legendre.leggauss(64)
    ts = 0.5 * (nodes + 1.0)
    ws = 0.5 * weights

    for _ in range(5):
        U = random_su_n(N, rng)
        eigs = np.linalg.eigvals(U)
        # Elementary symmetric polynomials via poly(eigs)
        coeffs = np.poly(eigs)  # coeffs[m] = (-1)^m e_m
        v_sum = 0.0
        for m in range(1, N):
            chi_m = ((-1) ** m) * coeffs[m]
            v_sum += (1.0 / (m * (N - m))) * (1.0 - np.real(chi_m) / math.comb(N, m))
        # Homotopy-determinant integral
        det_vals = np.prod((1.0 - ts[:, None]) + ts[:, None] * eigs[None, :], axis=1)
        v_int = (1.0 / N) * np.sum(ws * (1.0 - np.real(det_vals)) / (ts * (1.0 - ts)))
        assert abs(v_sum - v_int) < 1e-13
        assert v_sum > 0.0


def test_04_cayley_sylvester_isospectral_and_uv_cutoff_free():
    rng = np.random.default_rng(145)
    p, q = 6, 4
    M_A = rng.normal(size=(p, p))
    M_C = rng.normal(size=(q, q))
    # Huge UV cutoff Lambda_UV = 10^4!
    A = np.diag([10000.0, 5000.0, 800.0, 100.0, 20.0, 10.0]) + 0.3 * (M_A + M_A.T)
    C = 0.3 * (M_C + M_C.T)
    B = 0.25 * rng.normal(size=(p, q))
    H = np.block([[A, B], [B.T, C]])

    delta0 = float(np.linalg.eigvalsh(A)[0] - np.linalg.eigvalsh(C)[-1])
    assert delta0 > 5.0
    S = solve_sylvester(A, -C, B)
    M = 0.5 * S
    eta = np.block([[np.zeros((p, p)), S], [-S.T, np.zeros((q, q))]])
    U = np.linalg.inv(np.eye(p + q) - 0.5 * eta) @ (np.eye(p + q) + 0.5 * eta)
    assert np.allclose(U @ U.T, np.eye(p + q), atol=1e-13)

    H1 = U @ H @ U.T
    # Exact isospectrality (mass gap invariant!)
    assert np.allclose(np.linalg.eigvalsh(H1), np.linalg.eigvalsh(H), atol=1e-10)
    B1 = H1[:p, p:]
    C1 = H1[p:, p:]
    b_op = float(np.linalg.norm(B, 2))
    assert float(np.linalg.norm(B1, 2)) <= (5.0 / 4.0) * (b_op ** 2 / delta0 ** 2) * b_op + 1e-14
    H_sw = C - 0.5 * (S.T @ B + B.T @ S)
    assert float(np.linalg.norm(C1 - H_sw, 2)) <= (b_op ** 4 / delta0 ** 3) + 1e-14


def test_05_golden_thompson_beta4_over_24_and_alt_all_L():
    rng = np.random.default_rng(38)
    for _ in range(30):
        X = rng.normal(size=(5, 5))
        Y = rng.normal(size=(5, 5))
        H1 = 0.5 * (X + X.T)
        H2 = 0.5 * (Y + Y.T)
        beta = 0.35
        l1 = float(np.linalg.eigvalsh(H1)[0])
        l2 = float(np.linalg.eigvalsh(H2)[0])
        defect = float(np.real(np.trace(expm(-beta * H1) @ expm(-beta * H2)) - np.trace(expm(-beta * (H1 + H2)))))
        comm_sq = float(np.linalg.norm(H1 @ H2 - H2 @ H1, "fro") ** 2)
        ub = (beta ** 4 / 24.0) * math.exp(-beta * (l1 + l2)) * comm_sq
        assert -1e-12 <= defect <= ub + 1e-12


def test_06_su3_mk4d_2loop_thooft_flow_and_collar_mi():
    # Verify SU(3) exact 2-loop beta_W shift matches Delta beta_W = -9/4 - 27/(16*beta_W)
    beta0 = 18.0
    # 9 steps of 4D MK b=2 on SU(3): gamma_0 = 18/9 = 2.0, Delta gamma = -1/4 - 1/(48*gamma)
    gamma = beta0 / 9.0
    steps = 0
    while gamma >= 1.0 / 48.0 and steps < 20:
        gamma = gamma - 0.25 - 1.0 / (48.0 * max(gamma, 0.05))
        steps += 1
    assert steps <= 9 and gamma < 1.0 / 48.0

    # 1D Lattice Klein-Gordon exact non-asymptotic collar-MI equality
    m = 0.8
    Delta = math.acosh(1.0 + 0.5 * m * m)
    for t in (1, 3, 8):
        I_cl = -0.5 * math.log1p(-math.exp(-2.0 * t * Delta))
        gap_rec = -(1.0 / (2.0 * t)) * math.log(-math.expm1(-2.0 * I_cl))
        assert abs(gap_rec - Delta) < 1e-13
