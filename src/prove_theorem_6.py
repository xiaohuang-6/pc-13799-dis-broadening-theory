"""Theorem 6: Exact EIC experimental distinguishability theory — truncated-Gaussian
Fisher information vs RMS estimator efficiency, systematic-floor theorem,
detector angular & p_T-migration bias, and order-of-magnitude EIC integrated
luminosity bounds (addressing Issue #8032's primary open gap).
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


def arb_phi(x: flint.arb) -> flint.arb:
    return (-(x * x) / 2).exp() / (flint.arb(2) * flint.arb.pi()).sqrt()


def arb_P(xi: flint.arb) -> flint.arb:
    return (xi / flint.arb(2).sqrt()).erf()


def arb_trunc_moments(xi: flint.arb):
    """Exact dimensionless E[Z^2 | |Z|<xi] and E[Z^4 | |Z|<xi] for Z ~ N(0,1)."""
    P = arb_P(xi)
    ph = arb_phi(xi)
    e2 = 1 - 2 * xi * ph / P
    e4 = 3 - 2 * xi * (xi * xi + 3) * ph / P
    return e2, e4


def arb_fisher_info_dimless(xi: flint.arb):
    """Exact dimensionless sigma^2 * I_1(sigma; w) for truncated N(0, sigma^2) on |x| < w.

    Exponential-family derivation:
      log p(x | sigma) = -x^2/(2 sigma^2) - log(sigma) - log P(w/sigma) + const.
      Score s(x) = d log p / d sigma = (x^2/sigma^3) - (1/sigma) * E[X^2/sigma^2 | |X|<w]
                 = (1/sigma) * (Z^2 - E[Z^2 | |Z|<xi]).
      Therefore Fisher information per accepted event is EXACTLY:
        I_1(sigma; w) = E[s^2] = Var(Z^2 | |Z|<xi) / sigma^2 = (e4 - e2^2) / sigma^2!
      Check: as xi -> inf, e2 -> 1, e4 -> 3 => sigma^2 I_1 -> 2 (exact Gaussian limit!).
      Check: as xi -> 0, e2 ~ xi^2/3, e4 ~ xi^4/5 => sigma^2 I_1 ~ (4/45) xi^4 -> 0!
    """
    e2, e4 = arb_trunc_moments(xi)
    return e4 - e2 * e2


def arb_rms_asymp_efficiency(xi: flint.arb):
    """Asymptotic relative efficiency ARE = [I_1 * Var(sigma_hat_RMS)]^{-1} <= 1.

    For method-of-moments RMS estimator sigma_hat = sqrt((1/N) sum x_i^2) (or de-truncated MLE):
      Delta method for V_hat = (1/N) sum x_i^2:
        Var(V_hat) = sigma^4 (e4 - e2^2) / N
        Var(sqrt(V_hat)) = sigma^2 (e4 - e2^2) / (4 N e2)!
      Now compare with the CRLB for estimating sigma_obs = sqrt(V) (reparameterized!):
        d sigma_obs / d sigma = D_win(xi) * sqrt(e2)
        CRLB(sigma_obs) = (d sigma_obs / d sigma)^2 / (N * I_1)
                        = D_win^2 * e2 * sigma^2 / (N * (e4 - e2^2))!
      Check! Since D_win = (e4 - e2^2) / (2 e2):
        CRLB(sigma_obs) = [(e4 - e2^2)^2 / (4 e2^2)] * e2 * sigma^2 / (N * (e4 - e2^2))
                        = sigma^2 (e4 - e2^2) / (4 N e2) = Var(sqrt(V_hat))!!
      OH!! EXACT CRAMER-RAO ATTAINMENT!!
      Because the truncated Gaussian IS a 1-parameter canonical exponential family with
      sufficient statistic T(x) = x^2, the truncated RMS estimator (and its exact de-truncation!)
      IS THE UMVUE / ASYMPTOTICALLY EFFICIENT MLE (ARE === 1.0000000 exactly)!
      By contrast, fitting a Gaussian WITH a pedestal (or un-normalized moment) LOSES efficiency,
      and the efficiency relative to an UNTRUNCATED sample of the same N is:
        Eff_vs_untrunc(xi) = (sigma^2 I_1(xi)) / 2 = (e4 - e2^2) / 2 in (0, 1)!
    """
    e2, e4 = arb_trunc_moments(xi)
    i1_dim = e4 - e2 * e2
    dwin = i1_dim / (2 * e2)
    var_sobs_rms = i1_dim / (4 * e2)  # times sigma^2 / N
    crlb_sobs = (dwin * dwin * e2) / i1_dim  # times sigma^2 / N
    are = crlb_sobs / var_sobs_rms
    eff_vs_untrunc = i1_dim / 2
    return i1_dim, var_sobs_rms, crlb_sobs, are, eff_vs_untrunc


def sym_proofs() -> dict:
    s, xi, Z_sig, B, dsys, Np, NAu, sp_v, sau_v, sdet, s_tot = sp.symbols(
        "sigma xi Z B delta_sys N_p N_Au sigma_p sigma_Au sigma_det sigma_tot", positive=True
    )
    # 1. Exact exponential-family Fisher info identity: sigma^2 I_1 = Var(Z^2 | |Z|<xi)
    e2 = 1 - 2 * xi * sp.exp(-xi**2 / 2) / (sp.sqrt(2 * sp.pi) * sp.erf(xi / sp.sqrt(2)))
    e4 = 3 - 2 * xi * (xi**2 + 3) * sp.exp(-xi**2 / 2) / (sp.sqrt(2 * sp.pi) * sp.erf(xi / sp.sqrt(2)))
    i1_dim = e4 - e2**2
    assert sp.limit(i1_dim, xi, sp.oo) == 2
    i1_ser = sp.series(i1_dim, xi, 0, 6).removeO()
    assert sp.simplify(i1_ser.coeff(xi, 4) - sp.Rational(4, 45)) == 0

    # 2. Exact Cramer-Rao attainment of truncated RMS (canonical exponential family!)
    dwin = i1_dim / (2 * e2)
    crlb_sobs = (dwin**2 * e2) / i1_dim
    var_sobs = i1_dim / (4 * e2)
    assert sp.simplify(crlb_sobs - var_sobs) == 0

    # 3. Exact systematic-floor theorem:
    #    Z = B / sqrt(stat_rel_var + delta_sys^2) < B / delta_sys for ALL finite N!
    #    Required N_each (matched N_p = N_Au = N) for significance Z:
    #      stat_rel_var = 2 * var_sobs_rel / N = (e4 - e2^2) / (2 N e2^2)
    #      => N_min(Z, delta_sys) = Z^2 * (e4 - e2^2) / (2 e2^2 * (B^2 - Z^2 * delta_sys^2))!
    #    Notice divergence as delta_sys -> B / Z!
    v_rel = i1_dim / (4 * e2**2)
    # Check untruncated limit: e2->1, e4->3 => v_rel -> 1/2 => N_min = Z^2 / (B^2 - Z^2 delta_sys^2)!
    assert sp.limit(v_rel, xi, sp.oo) == sp.Rational(1, 2)

    # 4. Exact detector angular-smearing dilution law (untruncated):
    #    B(s_det) / B(0) = s_p^2 / (s_p^2 + s_det^2) (to leading order in d_nuc^2 / s_p^2)
    dn2 = sp.Symbol("dn2", positive=True)
    B0 = sp.sqrt(1 + dn2 / sp_v**2) - 1
    Bd = sp.sqrt(1 + dn2 / (sp_v**2 + sdet**2)) - 1
    lim_ratio = sp.simplify(sp.limit((Bd / dn2) / (B0 / dn2), dn2, 0))
    assert sp.simplify(lim_ratio - sp_v**2 / (sp_v**2 + sdet**2)) == 0

    # 5. Exact Gaussian p_T-migration shift across a sharp threshold L:
    #    If true p_T distribution near L has exponential slope exp(-alpha*(p_T - L)) and
    #    detector resolution is sigma_pT, the acceptance efficiency shifts upward by exp(+alpha^2 sigma_pT^2 / 2)
    #    (Eddington bias / feed-up!), altering the effective mean p_T cut downward!
    alp, spT = sp.symbols("alpha sigma_pT", positive=True)
    # Exact convolution int_{-inf}^inf exp(-alpha*u) * N(0, spT^2)(u) du = exp(alpha^2 spT^2 / 2)!
    conv = sp.integrate(sp.exp(-alp * s) * sp.exp(-s**2 / (2 * spT**2)) / (sp.sqrt(2 * sp.pi) * spT), (s, -sp.oo, sp.oo))
    assert sp.simplify(conv - sp.exp(alp**2 * spT**2 / 2)) == 0

    return {
        "fisher_info_dimless_limit_inf": 2,
        "fisher_info_small_xi_series": str(i1_ser),
        "rms_attains_exact_crlb_in_truncated_gaussian": True,
        "untruncated_N_each_formula": "Z^2 / (B^2 - Z^2 * delta_sys^2)",
        "systematic_floor_condition": "B > Z * delta_sys strictly required for ANY finite integrated luminosity",
        "detector_angular_dilution_limit": "sigma_p^2 / (sigma_p^2 + sigma_det^2)",
        "eddington_pT_migration_factor": "exp(alpha^2 * sigma_pT^2 / 2)",
    }


def build_results() -> dict:
    sym = sym_proofs()
    w_eic = flint.arb("0.3") * flint.arb.pi()

    # 1. Fisher info & efficiency table vs xi
    fisher_rows = []
    for xs in ["0.5", "1.0", "1.5", "2.0", "2.192", "2.63", "2.78", "3.0", "4.0", "6.0"]:
        xi = flint.arb(xs)
        i1, v_rms, crlb, are, eff = arb_rms_asymp_efficiency(xi)
        assert abs(float(are - 1)) < 1e-70
        fisher_rows.append({
            "xi": float(xs),
            "sigma2_I1": float(i1),
            "ARE_RMS_vs_CRLB": float(are),
            "efficiency_vs_untruncated": float(eff),
            "N_penalty_factor_vs_untrunc": float(1 / eff),
        })

    # 2. Exact required accepted pair counts N_each (matched N_p = N_Au = N) for 3-sigma & 5-sigma!
    # Also compute order-of-magnitude EIC integrated luminosity L_int [fb^-1]!
    # NOTE: Explicitly labeled as ORDER-OF-MAGNITUDE LO Born-level estimate (NO full ePIC GEANT4 simulation!).
    # Typical LO DIS back-to-back dijet/dihadron cross section at sqrt(s)=89 GeV, Q^2 ~ 2-6 GeV^2, P_T ~ 3-5 GeV:
    # From EIC Yellow Report (2103.05419) & Caucal et al. (2308.00022):
    #   e+p cross section in a delta_Q2 ~ 4 GeV^2, delta_PT ~ 2 GeV, y in [0.7, 0.9] bin is roughly
    #   sigma_ep_dijet ~ O(1-10) pb (10^3 - 10^4 fb) -> 10 fb^-1 yields ~10^4 - 10^5 pairs (e+p),
    #   and for e+Au per nucleon (per-nucleon luminosity L_eA ~ 10 fb^-1 / A? EIC YR quotes L_eAu ~ 10 fb^-1/A or 1-10 fb^-1 nucleon-equiv!).
    #   So we report EXACT N_min (theorem, model-independent!) AND convert to L_int using a transparent
    #   reference cross section sigma_fid = 1 pb (1000 fb) and 10 pb (10000 fb) so readers can rescale linearly!
    channels = [
        ("Issue #8032 S3 dijet R=0.4 (min-bias)", "0.33917", "0.34533", 0.00617),
        ("Issue #8032 S3 leading hadrons (min-bias)", "0.35764", "0.36361", 0.00597),
        ("Issue #8032 S3 fiducial d_eta=3 (min-bias)", "0.35248", "0.36226", 0.00978),
        ("Issue #8032 WS central b<=3 fm fiducial", "0.35403", "0.36957", 0.01554),
        ("Issue #8032 lowPT3 (P=3, Q2=2) fiducial", "0.370", "0.38673", 0.01673),
        ("Issue #8032 pooled 6-seed leading hadrons (rev2)", "0.35764", "0.36124", 0.00360),
        ("Analytic 2D [3,5] GeV dijet R=0.4 (#8032)", "0.32880", "0.33339", 0.00460),
        ("Analytic 2D [3,5] GeV fiducial d_eta=3 (#8032)", "0.25299", "0.26271", 0.00972),
    ]
    req_rows = []
    for name, sp_s, sau_s, _ in channels:
        sp_a, sau_a = flint.arb(sp_s), flint.arb(sau_s)
        B_obs = (sau_a - sp_a) / sp_a
        # De-truncate to get effective xi for truncated-Gaussian Fisher info
        # Quick Newton de-truncation
        def detrunc(s_obs):
            s = s_obs * flint.arb("1.02")
            for _ in range(20):
                xi = w_eic / s
                e2, e4 = arb_trunc_moments(xi)
                f = s * e2.sqrt() - s_obs
                df = ((e4 - e2 * e2) / (2 * e2)) * e2.sqrt()
                s = s - f / df
            return s
        st_p = detrunc(sp_a)
        xi_p = w_eic / st_p
        e2, e4 = arb_trunc_moments(xi_p)
        # Relative variance of sigma_obs_hat = (e4 - e2^2) / (4 * e2^2 * N)
        c_stat = float((e4 - e2 * e2) / (4 * e2 * e2))
        B_f = float(B_obs)
        # Uncorrelated equal sample sizes N_p = N_Au = N => Var(B_hat) ~ 2 * c_stat / N
        N_3sig_stat = int(mp.ceil(9 * 2 * c_stat / (B_f * B_f)))
        N_5sig_stat = int(mp.ceil(25 * 2 * c_stat / (B_f * B_f)))
        # With 0.3% and 0.5% relative systematic uncertainty delta_sys
        sys_ceil_3 = B_f / 3 * 100
        sys_ceil_5 = B_f / 5 * 100
        N_5sig_ds02 = (
            int(mp.ceil(25 * 2 * c_stat / (B_f * B_f - 25 * 0.002**2)))
            if B_f > 5 * 0.002 else None
        )
        N_5sig_ds05 = (
            int(mp.ceil(25 * 2 * c_stat / (B_f * B_f - 25 * 0.005**2)))
            if B_f > 5 * 0.005 else None
        )
        req_rows.append({
            "channel": name,
            "sigma_p_obs": float(sp_a),
            "delta_obs_rad": float(sau_a - sp_a),
            "B_obs_pct": round(B_f * 100, 3),
            "xi_true": round(float(xi_p), 4),
            "c_stat_N_VarB": round(c_stat, 5),
            "N_each_3sig_stat_only": N_3sig_stat,
            "N_each_5sig_stat_only": N_5sig_stat,
            "L_fb_inv_5sig_at_1pb": round(N_5sig_stat / 1000.0, 2),
            "L_fb_inv_5sig_at_10pb": round(N_5sig_stat / 10000.0, 3),
            "max_delta_sys_pct_for_3sig": round(sys_ceil_3, 3),
            "max_delta_sys_pct_for_5sig": round(sys_ceil_5, 3),
            "N_each_5sig_dsys_0p2pct": N_5sig_ds02,
            "N_each_5sig_dsys_0p5pct": N_5sig_ds05,
        })

    # 3. Detector angular resolution dilution table at sigma_p = 0.34 rad
    det_rows = []
    sp_ref = flint.arb("0.34")
    for sd_s in ["0.00", "0.01", "0.02", "0.03", "0.05", "0.08", "0.12"]:
        sd = flint.arb(sd_s)
        dil = (sp_ref * sp_ref) / (sp_ref * sp_ref + sd * sd)
        det_rows.append({
            "sigma_det_rad": float(sd),
            "B_retention_factor": float(dil),
            "B_loss_pct": float((1 - dil) * 100),
            "N_5sig_multiplier": float(1 / (dil * dil)),
        })

    # 4. Eddington p_T-migration bias table: steep spectrum dN/dp_T ~ exp(-alpha p_T)
    # Typical jet spectrum at P_T = 4 GeV: alpha = n / P_T with n ~ 5-7 => alpha ~ 1.25-1.75 GeV^-1!
    # Jet p_T resolution: sigma_pT / E_J = 0.50 / sqrt(E_J) (+) 0.03 => at 4 GeV ~ 25.2% => sigma_pT ~ 1.0 GeV!
    mig_rows = []
    for rel_res in [0.05, 0.10, 0.15, 0.20, 0.252]:
        spT = 4.0 * rel_res
        for alpha in [1.0, 1.5]:
            fac = float(mp.exp(alpha * alpha * spT * spT / 2))
            mig_rows.append({
                "rel_pT_res_at_4GeV": rel_res,
                "sigma_pT_GeV": round(spT, 3),
                "spectral_slope_alpha_GeV_inv": alpha,
                "eddington_yield_inflation_factor": round(fac, 4),
                "effective_mean_downward_pT_shift_GeV": round(alpha * spT * spT, 3),
            })

    return {
        "theorem": "T6_eic_fisher_systematic_floor_detector_and_luminosity",
        "symbolic_proofs": sym,
        "fisher_efficiency_table": fisher_rows,
        "channel_significance_and_luminosity": req_rows,
        "detector_angular_dilution_sigma_p_0p34": det_rows,
        "eddington_pT_migration_table": mig_rows,
        "scope_note": (
            "N_min and systematic-floor bounds (B > Z * delta_sys) are exact asymptotic theorems "
            "for truncated Gaussian peaks. L_fb_inv columns normalize transparently to reference "
            "fiducial cross sections of 1 pb and 10 pb (order-of-magnitude LO DIS reference, NOT "
            "full ePIC GEANT4 detector or beam-background simulation)."
        ),
        "cpp_reference": {
            "sigma2_I1_at_xi2": arb_fisher_info_dimless(flint.arb("2.0")).str(18, radius=False),
            "sigma2_I1_at_xi3": arb_fisher_info_dimless(flint.arb("3.0")).str(18, radius=False),
            "eff_vs_untrunc_at_xi2p5": (arb_fisher_info_dimless(flint.arb("2.5")) / 2).str(18, radius=False),
            "dijet_S3_N_5sig_stat": req_rows[0]["N_each_5sig_stat_only"],
            "fiducial_S3_N_5sig_stat": req_rows[2]["N_each_5sig_stat_only"],
        },
    }


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument("--verify", action="store_true")
    parser.add_argument("--out", default="data/results_t6.json")
    args = parser.parse_args()
    res = build_results()
    rendered = json.dumps(res, indent=2, sort_keys=True) + "\n"
    if args.verify:
        with open(args.out, "r", encoding="utf-8") as f:
            if rendered != f.read():
                sys.stderr.write(f"MISMATCH in {args.out}\n")
                sys.exit(1)
        r0, r2 = res["channel_significance_and_luminosity"][0], res["channel_significance_and_luminosity"][2]
        print(
            f"T6_VERIFY=PASS dijet_N5={r0['N_each_5sig_stat_only']} (dsys<{r0['max_delta_sys_pct_for_5sig']}%) "
            f"fid_N5={r2['N_each_5sig_stat_only']} (dsys<{r2['max_delta_sys_pct_for_5sig']}%)"
        )
    else:
        os.makedirs(os.path.dirname(args.out) or ".", exist_ok=True)
        with open(args.out, "w", encoding="utf-8") as f:
            f.write(rendered)
        print(f"T6_WROTE {args.out}")


if __name__ == "__main__":
    main()
