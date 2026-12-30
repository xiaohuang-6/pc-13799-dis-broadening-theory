"""Theorem 4: Corrected single-T_A Woods-Saxon optical Glauber averaging theorem
(exact GBW second-moment invariance, strict convexity of the normalized WW kernel,
and fourth-moment/kurtosis excess) and exact global hadronic recoil C_T relation
(arXiv:2609.04964, Ke et al. 2026) with rapidity-leakage bias.

Round-1 revision note:
  The previous version of Theorem 4.1 weighted the unnormalized WW correlator
  (which already carries c(b_imp) proportional to T_A(b_imp)) by p_1(b_imp)
  proportional to b_imp * T_A(b_imp), multiplying by T_A(b_imp) twice. That
  unphysical double weighting produced the withdrawn 1.138 second-moment ratio,
  +22.1% Delta<k_T^2> claim, "strictly broader" claim, and AUD-06 entry.
  Here we use the correct single-T_A DIS measure: integrating the unnormalized
  WW correlator over d^2 b_imp = 2*pi*b_imp*db_imp is identically equivalent to
  averaging the *individually normalized* WW distributions f_WW^norm(k; c) under
  p_1(b_imp) proportional to b_imp * T_A(b_imp). Under this physical measure:
    (i)   GBW WW <k_T^2>_WS / <k_T^2>_plug(E[c]) == 1 identically.
    (ii)  The normalized WW coordinate-space kernel h(c) = (1 - exp(-r_adj*c*G))/c
          is strictly CONVEX in c, so E[h(c)] > h(E[c]) for all G > 0 (slower
          coordinate-space decay, opposite sign to the withdrawn claim).
    (iii) The fourth-moment (kurtosis) ratio is <k_T^4>_WS / <k_T^4>_plug =
          E[c^2] / E[c]^2 = 1 + Var(c)/E[c]^2 > 1 (heavier tail at fixed <k_T^2>).
"""
import argparse
import json
import os
import sys

import guard  # noqa: F401
import flint
import mpmath as mp
import sympy as sp

DPS = 80
flint.ctx.dps = DPS
mp.mp.dps = DPS + 20


def woods_saxon_T_A(b_imp: mp.mpf, R: mp.mpf, a: mp.mpf, rho0: mp.mpf) -> mp.mpf:
    """Nuclear thickness T_A(b) = 2 int_0^inf dz rho0 / (1 + exp((sqrt(b^2+z^2)-R)/a))."""
    def rho(z):
        r = mp.sqrt(b_imp * b_imp + z * z)
        arg = (r - R) / a
        if arg > mp.mpf("100"):
            return mp.mpf(0)
        return rho0 / (1 + mp.exp(arg))
    z_max = R + 20 * a
    return 2 * mp.quad(rho, [0, z_max])


def sym_proofs() -> dict:
    c, G, r_adj, x, t = sp.symbols("c G r_adj x t", positive=True)

    # 1. Strict convexity of dipole survival S(c) = exp(-c*G) => E[exp(-c*G)] > exp(-E[c]*G).
    S_c = sp.exp(-c * G)
    assert sp.simplify(sp.diff(S_c, c, 2) - G**2 * sp.exp(-c * G)) == 0

    # 2. Exact single-T_A normalized WW kernel:
    #    W_WW(r; c) = [(1 - exp(-r_adj*c*G)) / G] * (G'' + G'/r) ~ r_adj*c*(G''+G'/r) as r->0.
    #    Its r->0 normalization already carries ONE factor of c proportional to T_A(b_imp).
    #    Dividing by c gives the normalized WW kernel h(c) = (1 - exp(-r_adj*c*G)) / c.
    h_c = (1 - sp.exp(-r_adj * c * G)) / c
    assert sp.limit(h_c, c, 0, "+") == r_adj * G

    # Prove h''(c) = [2 - exp(-x)*(x^2 + 2x + 2)] / c^3 > 0 for all x = r_adj*c*G > 0.
    h_dd = sp.simplify(sp.diff(h_c, c, 2))
    target_dd = (2 - sp.exp(-r_adj * c * G) * ((r_adj * c * G)**2 + 2 * r_adj * c * G + 2)) / c**3
    assert sp.simplify(h_dd - target_dd) == 0
    phi_x = 2 - sp.exp(-x) * (x**2 + 2 * x + 2)
    assert phi_x.subs(x, 0) == 0
    assert sp.simplify(sp.diff(phi_x, x) - x**2 * sp.exp(-x)) == 0

    # Small-G expansion shows O(G) norm=1, O(G^2) linear in c (exact <k_T^2> invariance),
    # and O(G^3) quadratic in c (heavier tail / excess kurtosis when Var(c) > 0).
    h_ser = sp.series(h_c, G, 0, 4).removeO()
    assert sp.simplify(h_ser.coeff(G, 1) - r_adj) == 0
    assert sp.simplify(h_ser.coeff(G, 2) + sp.Rational(1, 2) * r_adj**2 * c) == 0
    assert sp.simplify(h_ser.coeff(G, 3) - sp.Rational(1, 6) * r_adj**3 * c**2) == 0

    # 3. Exact GBW WW moments: int_0^inf t^n E_1(t) dt = n! / (n + 1) -> 1, 1/2, 2/3.
    I0 = sp.integrate(sp.expint(1, t), (t, 0, sp.oo))
    I1 = sp.integrate(t * sp.expint(1, t), (t, 0, sp.oo))
    I2 = sp.integrate(t**2 * sp.expint(1, t), (t, 0, sp.oo))
    assert I0 == 1
    assert I1 == sp.Rational(1, 2)
    assert I2 == sp.Rational(2, 3)

    # 4. Exact Ke et al. (2609.04964) Eq. (4) global-recoil C_T theorem (unchanged).
    k2, eta_acc, S2, N_acc, j2 = sp.symbols("k2 eta_acc S2 N_acc j2", positive=True)
    CT_indep = (eta_acc**2 - S2) * k2 / (S2 * k2 + N_acc * j2)
    dCT_dk2_indep = sp.simplify(sp.diff(CT_indep, k2))
    assert sp.simplify(dCT_dk2_indep - N_acc * j2 * (eta_acc**2 - S2) / (S2 * k2 + N_acc * j2)**2) == 0

    N_tot = sp.Symbol("N_tot", positive=True)
    cov_sum = -N_acc * (N_acc - 1) / (N_tot - 1) * j2
    CT_gen = ((eta_acc**2 - S2) * k2 + cov_sum) / (S2 * k2 + N_acc * j2)
    assert sp.simplify(CT_gen.subs({N_acc: N_tot, eta_acc: 1}) - ((1 - S2) * k2 - N_tot * j2) / (S2 * k2 + N_tot * j2)) == 0
    assert sp.simplify(sp.diff(CT_gen, k2) - (
        (eta_acc**2 - S2) * N_acc * j2 - S2 * cov_sum
    ) / (S2 * k2 + N_acc * j2)**2) == 0
    assert CT_indep.subs(k2, 0) == 0
    assert sp.simplify(CT_indep.subs({eta_acc: 1, S2: sp.Rational(1, 2), N_acc: 2}) - k2 / (k2 + 4 * j2)) == 0

    return {
        "dipole_exp_strictly_convex": True,
        "single_TA_measure": "d^2 b_imp W_WW(r; c(b_imp)) === norm * p_1(b_imp) h(c(b_imp)), p_1 proportional to b_imp * T_A(b_imp)",
        "ww_norm_h_strictly_convex": True,
        "ww_norm_h_second_deriv": "(2 - exp(-x)*(x^2 + 2*x + 2)) / c^3 > 0 for all x = r_adj*c*G > 0",
        "gbw_E1_moments_I0_I1_I2": ["1", "1/2", "2/3"],
        "single_TA_gbw_k2_ratio_exact": "1",
        "single_TA_gbw_k4_ratio_exact": "E[c^2] / E[c]^2 = 1 + Var(c) / E[c]^2",
        "jensen_theorem_corrected": (
            "Under the single-T_A DIS measure p_1(b_imp) proportional to b_imp * T_A(b_imp), "
            "the normalized WW kernel h(c) = (1 - exp(-(N_c/C_F) c Gamma_p))/c is strictly convex "
            "in c, so E_{p_1}[h(c)] > h(E_{p_1}[c]) for all Gamma_p > 0 (slower decay in dipole "
            "size r). For GBW, the second-moment ratio <k_T^2>_WS / <k_T^2>_plug(E[c]) is "
            "identically 1, while the fourth-moment (kurtosis) ratio is E[c^2]/E[c]^2 > 1."
        ),
        "CT_indep_formula": "(eta_acc^2 - S2)*k2 / (S2*k2 + N_acc*j2)",
        "CT_indep_zero_at_k2_zero": True,
        "CT_momentum_conserving_cov_sum": "-N_acc*(N_acc - 1)/(N_tot - 1)*j2",
        "CT_strictly_increasing_in_k2": True,
        "CT_2body_limit_indep": "k2 / (k2 + 4*j2)",
    }


def build_results() -> dict:
    sym = sym_proofs()

    # Standard Woods-Saxon parameters for Au-197 (R = 6.38 fm, a = 0.535 fm, A = 197)
    mp.mp.dps = 40
    R_au = mp.mpf("6.38")
    a_au = mp.mpf("0.535")
    A_au = mp.mpf("197")
    I_A = 4 * mp.pi * mp.quad(lambda r: r * r / (1 + mp.exp((r - R_au) / a_au)), [0, R_au + 22 * a_au])
    rho0 = A_au / I_A

    # n_b = 128 places b = 3.0 fm on an exact bin edge (24 * 0.125 = 3.0)
    n_b = 128
    db = mp.mpf("16.0") / n_b
    b_grid = [(mp.mpf(i) + mp.mpf("0.5")) * db for i in range(n_b)]
    TA_grid = [woods_saxon_T_A(bv, R_au, a_au, rho0) for bv in b_grid]
    area_w = [2 * mp.pi * bv * db for bv in b_grid]
    weights = [aw * tv for aw, tv in zip(area_w, TA_grid)]
    norm_check = sum(weights)
    assert abs(norm_check - A_au) / A_au < mp.mpf("1e-4")

    T0 = woods_saxon_T_A(mp.mpf(0), R_au, a_au, rho0)
    mean_TA_mb = sum(w * t for w, t in zip(weights, TA_grid)) / norm_check
    mean_TA2_mb = sum(w * t * t for w, t in zip(weights, TA_grid)) / norm_check

    # Central b <= 3 fm (single-T_A weighting)
    w_cent = [w for bv, w in zip(b_grid, weights) if bv <= mp.mpf("3.0")]
    t_cent = [t for bv, t in zip(b_grid, TA_grid) if bv <= mp.mpf("3.0")]
    mean_TA_cent = sum(w * t for w, t in zip(w_cent, t_cent)) / sum(w_cent)

    # Calibrate c(b) = scale_c * T_A(b) so E_{p_1}[c] = 2.670 (arXiv:2512.21466v2 p. 6)
    c_target_mb = mp.mpf("2.670")
    scale_c = c_target_mb / mean_TA_mb
    c_grid = [scale_c * t for t in TA_grid]
    c_cent_mean = scale_c * mean_TA_cent
    c_var_mb = sum(w * (cv - c_target_mb) ** 2 for w, cv in zip(weights, c_grid)) / norm_check
    c_std_mb = mp.sqrt(c_var_mb)
    c_max_b0 = scale_c * T0
    rel_var_c = c_var_mb / (c_target_mb * c_target_mb)

    # Single-T_A probability weights p_1(b) proportional to b * T_A(b)
    p_mb = [w / norm_check for w in weights]
    mean_c_check = sum(p * cv for p, cv in zip(p_mb, c_grid))
    assert abs(mean_c_check - c_target_mb) < mp.mpf("1e-35")

    # Equivalence check: geometric d^2b integral of unnormalized c*f_norm equals p_1 average of f_norm
    norm_geom_c = sum(aw * cv for aw, cv in zip(area_w, c_grid))
    k2_geom_ratio = (sum(aw * cv * cv for aw, cv in zip(area_w, c_grid)) / norm_geom_c) / c_target_mb
    assert abs(k2_geom_ratio - 1) < mp.mpf("1e-35")

    # Exact fourth-moment (kurtosis) ratio E_{p_1}[c^2] / E_{p_1}[c]^2; second-moment ratio is EXACTLY 1
    kurtosis_ratio_k4 = mean_TA2_mb / (mean_TA_mb * mean_TA_mb)
    Qs0_sq = mp.mpf("0.10")
    r_adj = mp.mpf(9) / 4

    # Jensen convexity checks for dipole S_A(c) and normalized WW kernel h(c) = (1 - exp(-r_adj*c*G))/c
    jensen_rows = []
    for G_s in ["0.05", "0.2", "0.5", "1.0", "2.0"]:
        Gv = mp.mpf(G_s)
        h_avg = sum(p * (1 - mp.exp(-r_adj * cv * Gv)) / cv for p, cv in zip(p_mb, c_grid) if cv > 0)
        h_plug = (1 - mp.exp(-r_adj * c_target_mb * Gv)) / c_target_mb
        assert h_avg > h_plug  # strict convexity under single-T_A weighting!
        s_avg = sum(p * mp.exp(-cv * Gv) for p, cv in zip(p_mb, c_grid))
        s_plug = mp.exp(-c_target_mb * Gv)
        assert s_avg > s_plug  # strict convexity!
        jensen_rows.append({
            "Gamma_p": float(Gv),
            "S_Au_WS_avg": float(s_avg),
            "S_Au_plugin": float(s_plug),
            "S_ratio_avg_over_plug": float(s_avg / s_plug),
            "WW_norm_h_WS_avg": float(h_avg),
            "WW_norm_h_plugin": float(h_plug),
            "WW_norm_h_ratio_avg_over_plug": float(h_avg / h_plug),
        })

    # Exact single-T_A GBW WW mixture: f_ws_single(k) = sum_i p_i * (2/(r*c_i*Qs0^2)) E_1(k^2/(r*c_i*Qs0^2))
    def f_ws_single(k):
        return sum(
            p * (2 / (r_adj * cv * Qs0_sq)) * mp.e1(k * k / (r_adj * cv * Qs0_sq))
            for p, cv in zip(p_mb, c_grid) if cv > 0
        )

    def f_gbw_plug(k):
        qsA2 = r_adj * c_target_mb * Qs0_sq
        return (2 / qsA2) * mp.e1(k * k / qsA2)

    k2_p_exact = mp.mpf("0.5") * r_adj * Qs0_sq
    k2_ws_exact = mp.mpf("0.5") * r_adj * Qs0_sq * sum(p * cv for p, cv in zip(p_mb, c_grid))
    k2_plug_exact = mp.mpf("0.5") * r_adj * Qs0_sq * c_target_mb
    single_TA_k2_ratio = k2_ws_exact / k2_plug_exact
    single_TA_delta_k2_ratio = (k2_ws_exact - k2_p_exact) / (k2_plug_exact - k2_p_exact)
    assert abs(single_TA_k2_ratio - 1) < mp.mpf("1e-35")
    assert abs(single_TA_delta_k2_ratio - 1) < mp.mpf("1e-35")

    k4_ws_exact = mp.mpf(2) / 3 * (r_adj * Qs0_sq) ** 2 * sum(p * cv * cv for p, cv in zip(p_mb, c_grid))
    k4_plug_exact = mp.mpf(2) / 3 * (r_adj * c_target_mb * Qs0_sq) ** 2
    assert abs(k4_ws_exact / k4_plug_exact - kurtosis_ratio_k4) < mp.mpf("1e-35")

    # Independent numerical quadrature verification at 25 dps
    mp.mp.dps = 25
    k_norm = mp.quad(lambda k: k * f_ws_single(k), [0, mp.mpf("25")])
    k_m2 = mp.quad(lambda k: k**3 * f_ws_single(k), [0, mp.mpf("25")])
    k_m4 = mp.quad(lambda k: k**5 * f_ws_single(k), [0, mp.mpf("25")])
    # Illustrative truncated k_T-RMS comparison on [0, 3.4] GeV (showing shape effect at fixed <k_T^2>)
    k_max_cut = mp.mpf("3.4")
    p_acc_ws = mp.quad(lambda k: k * f_ws_single(k), [0, k_max_cut])
    m2_cut_ws = mp.quad(lambda k: k**3 * f_ws_single(k), [0, k_max_cut])
    p_acc_pl = mp.quad(lambda k: k * f_gbw_plug(k), [0, k_max_cut])
    m2_cut_pl = mp.quad(lambda k: k**3 * f_gbw_plug(k), [0, k_max_cut])
    rms_cut_ws = mp.sqrt(m2_cut_ws / p_acc_ws)
    rms_cut_pl = mp.sqrt(m2_cut_pl / p_acc_pl)
    mp.mp.dps = 40
    assert abs(k_norm - 1) < mp.mpf("1e-5")
    assert abs(k_m2 / k2_plug_exact - 1) < mp.mpf("1e-4")
    assert abs(k_m4 / k4_plug_exact - kurtosis_ratio_k4) / kurtosis_ratio_k4 < mp.mpf("1e-3")

    # Centrality-binned c moments (0-20%, ..., 80-100%); <k_T^2> ratio is 1.0 in every bin
    cum_w = mp.mpf(0)
    cent_edges = [(0.0, 0.2), (0.2, 0.4), (0.4, 0.6), (0.6, 0.8), (0.8, 1.0)]
    cent_bins = []
    cum_list = []
    for bv, pv, cv in zip(b_grid, p_mb, c_grid):
        cum_w += pv
        cum_list.append((float(bv), float(pv), float(cv), float(cum_w)))
    for lo_f, hi_f in cent_edges:
        sub = [(b, p, cv) for b, p, cv, cw in cum_list if lo_f <= cw <= hi_f]
        pw = sum(p for _, p, _ in sub)
        c_m = sum(p * cv for _, p, cv in sub) / pw
        c_m2 = sum(p * cv * cv for _, p, cv in sub) / pw
        cent_bins.append({
            "centrality_pct": f"{int(lo_f*100)}-{int(hi_f*100)}%",
            "b_range_fm": [round(sub[0][0], 2), round(sub[-1][0], 2)],
            "mean_c": round(c_m, 4),
            "single_TA_k2_ratio": 1.0,
            "kurtosis_k4_factor": round(c_m2 / (c_m * c_m), 5),
        })

    # Ke et al. (2609.04964) C_T quantitative illustration (N_tot=12, k_T_rms_p=1.2, Au=1.45 GeV)
    ct_rows = []
    for eta_s, N_acc, S2_s in [("1.0", 12, "0.22"), ("0.85", 10, "0.20"), ("0.70", 8, "0.18"), ("0.50", 6, "0.14")]:
        ea = mp.mpf(eta_s)
        S2 = mp.mpf(S2_s)
        N_tot = mp.mpf(12)
        j2 = mp.mpf("0.18")
        def ct_val(k2, mode):
            if mode == "indep":
                return (ea * ea - S2) * k2 / (S2 * k2 + N_acc * j2)
            cov = -mp.mpf(N_acc) * (N_acc - 1) / (N_tot - 1) * j2
            return ((ea * ea - S2) * k2 + cov) / (S2 * k2 + N_acc * j2)
        kp2, kau2 = mp.mpf("1.2") ** 2, mp.mpf("1.45") ** 2
        ct_rows.append({
            "eta_acc": float(ea),
            "N_acc": N_acc,
            "S2_sum_fi2": float(S2),
            "CT_indep_p": float(ct_val(kp2, "indep")),
            "CT_indep_Au": float(ct_val(kau2, "indep")),
            "Delta_CT_indep": float(ct_val(kau2, "indep") - ct_val(kp2, "indep")),
            "CT_momcons_p": float(ct_val(kp2, "cons")),
            "CT_momcons_Au": float(ct_val(kau2, "cons")),
            "Delta_CT_momcons": float(ct_val(kau2, "cons") - ct_val(kp2, "cons")),
        })

    h_ratio_G0p5 = jensen_rows[2]["WW_norm_h_ratio_avg_over_plug"]
    return {
        "theorem": "T4_single_TA_woods_saxon_and_global_recoil_CT",
        "symbolic_proofs": sym,
        "au197_woods_saxon": {
            "R_fm": float(R_au),
            "a_fm": float(a_au),
            "A": int(A_au),
            "rho0_fm3": float(rho0),
            "T_A_0_fm2": float(T0),
            "mean_T_A_MB_fm2": float(mean_TA_mb),
            "mean_T_A_central_ble3_fm2": float(mean_TA_cent),
            "calibrated_sigma_eff_fm2": float(scale_c),
            "mean_c_MB": float(c_target_mb),
            "mean_c_central_ble3": float(c_cent_mean),
            "c_at_b0": float(c_max_b0),
            "std_c_MB": float(c_std_mb),
            "rel_var_c_MB": float(rel_var_c),
            "single_TA_k2_ratio_over_plugin": float(single_TA_k2_ratio),
            "single_TA_delta_k2_ratio_over_plugin": float(single_TA_delta_k2_ratio),
            "kurtosis_k4_ratio_E_c2_over_Ec2": float(kurtosis_ratio_k4),
            "geom_area_k2_ratio_check": float(k2_geom_ratio),
            "quad_norm_check": float(k_norm),
            "quad_k2_ratio_check": float(k_m2 / k2_plug_exact),
            "quad_k4_ratio_check": float(k_m4 / k4_plug_exact),
        },
        "truncated_gbw_shape_check_kmax_3p4": {
            "k_max_GeV": 3.4,
            "Qs0_sq_GeV2": 0.10,
            "c_MB": 2.67,
            "acc_WS_single": float(p_acc_ws),
            "acc_plugin": float(p_acc_pl),
            "cond_kT_rms_WS_single_GeV": float(rms_cut_ws),
            "cond_kT_rms_plugin_GeV": float(rms_cut_pl),
            "rms_ratio_WS_over_plugin": float(rms_cut_ws / rms_cut_pl),
        },
        "jensen_inequality_checks": jensen_rows,
        "centrality_bins_au197": cent_bins,
        "global_recoil_CT_model": ct_rows,
        "round1_correction_note": {
            "withdrawn": [
                "double-T_A 1.138 second-moment ratio",
                "+22.1% (1.2205) Delta<k_T^2> amplification",
                "'strictly broader' second-moment statement",
                "AUD-06 audit entry attributing #8032's +20.0% shift to Jensen concavity",
            ],
            "note_on_8032_shift": (
                "Under single-T_A weighting, the GBW WW second-moment ratio to plug-in c=2.67 "
                "is identically 1.0 (while <c>_{b<=3 fm}=3.6493 matches #8032's 3.649). Explaining "
                "#8032 Sec. 3.4's reported WS vs plug-in shift (+0.00552 vs +0.00460 rad) requires "
                "inspecting #8032's weighting code (not included in this repository)."
            ),
        },
        "cpp_reference": {
            "rho0_fm3": mp.nstr(rho0, 16),
            "T_A_0_fm2": mp.nstr(T0, 16),
            "mean_T_A_MB_fm2": mp.nstr(mean_TA_mb, 16),
            "single_TA_k2_ratio": mp.nstr(single_TA_k2_ratio, 16),
            "kurtosis_k4_ratio": mp.nstr(kurtosis_ratio_k4, 16),
            "mean_c_central_ble3": mp.nstr(c_cent_mean, 16),
            "ww_norm_h_ratio_G0p5": mp.nstr(h_ratio_G0p5, 16),
        },
    }


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument("--verify", action="store_true")
    parser.add_argument("--out", default="data/results_t4.json")
    args = parser.parse_args()
    res = build_results()
    rendered = json.dumps(res, indent=2, sort_keys=True) + "\n"
    if args.verify:
        with open(args.out, "r", encoding="utf-8") as f:
            if rendered != f.read():
                sys.stderr.write(f"MISMATCH in {args.out}\n")
                sys.exit(1)
        ws = res["au197_woods_saxon"]
        print(
            f"T4_VERIFY=PASS mean_c_cent={ws['mean_c_central_ble3']:.4f} "
            f"single_TA_k2_ratio={ws['single_TA_k2_ratio_over_plugin']:.6f} "
            f"kurtosis_k4_ratio={ws['kurtosis_k4_ratio_E_c2_over_Ec2']:.5f}"
        )
    else:
        os.makedirs(os.path.dirname(args.out) or ".", exist_ok=True)
        with open(args.out, "w", encoding="utf-8") as f:
            f.write(rendered)
        print(f"T4_WROTE {args.out}")


if __name__ == "__main__":
    main()
