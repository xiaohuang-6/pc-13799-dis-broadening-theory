"""Compare zero-dependency ISO C++17 cross-check output against Python SymPy/Arb/mpmath refs."""
import argparse
import json
import sys

import guard  # noqa: F401


def check_pair(label: str, cpp_val: float, py_val: float, tol: float) -> float:
    rel = abs(cpp_val - py_val) / max(1.0, abs(py_val))
    if rel > tol:
        sys.stderr.write(f"CPP_MISMATCH {label}: cpp={cpp_val} py={py_val} rel={rel:.3e} > tol={tol:.3e}\n")
        sys.exit(1)
    return rel


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument("--verify", action="store_true")
    parser.add_argument("--cpp-json", default="data/cpp_cross_check.json")
    args = parser.parse_args()
    assert args.verify

    cpp = json.load(open(args.cpp_json, "r", encoding="utf-8"))
    t1 = json.load(open("data/results_t1.json", "r", encoding="utf-8"))["cpp_reference_point"]
    t2 = json.load(open("data/results_t2.json", "r", encoding="utf-8"))["cpp_reference"]
    t3 = json.load(open("data/results_t3.json", "r", encoding="utf-8"))["cpp_reference"]
    t4 = json.load(open("data/results_t4.json", "r", encoding="utf-8"))["cpp_reference"]
    t5 = json.load(open("data/results_t5.json", "r", encoding="utf-8"))["cpp_reference"]
    t6 = json.load(open("data/results_t6.json", "r", encoding="utf-8"))["cpp_reference"]

    max_err = {}
    max_err["T1"] = max(
        check_pair("T1.sigma0", cpp["T1"]["sigma0"], float(t1["sigma0"]), 1e-13),
        check_pair("T1.sigma1", cpp["T1"]["sigma1"], float(t1["sigma1"]), 1e-13),
        check_pair("T1.m2_0", cpp["T1"]["m2_0"], float(t1["m2_0"]), 1e-13),
        check_pair("T1.m2_1", cpp["T1"]["m2_1"], float(t1["m2_1"]), 1e-13),
        check_pair("T1.unnorm_ratio", cpp["T1"]["unnorm_ratio"], float(t1["unnorm_ratio"]), 1e-13),
        check_pair("T1.V_0", cpp["T1"]["V_0"], float(t1["V_0"]), 1e-13),
        check_pair("T1.V_1", cpp["T1"]["V_1"], float(t1["V_1"]), 1e-13),
        check_pair("T1.cond_rms_ratio", cpp["T1"]["cond_rms_ratio"], float(t1["cond_rms_ratio"]), 1e-13),
        check_pair("T1.xi_star", cpp["T1"]["xi_star"], float(t1["xi_star"]), 1e-13),
        check_pair("T1.D_win_at_s0", cpp["T1"]["D_win_at_s0"], float(t1["D_win_at_s0"]), 1e-13),
    )
    # Also assert MC sign-reversal & CRLB checks on the 200k paired MC!
    assert cpp["T1"]["mc_200k_unnorm_ratio"] < 1.0
    assert cpp["T1"]["mc_200k_cond_rms_ratio"] > 1.0
    check_pair("T1.mc_200k_m2_0", cpp["T1"]["mc_200k_m2_0"], float(t1["m2_0"]), 5e-3)
    check_pair("T1.mc_200k_m2_1", cpp["T1"]["mc_200k_m2_1"], float(t1["m2_1"]), 5e-3)
    check_pair("T1.mc_200k_crlb", cpp["T1"]["mc_200k_rms_rel_se"], cpp["T1"]["mc_200k_theory_crlb_rel_se"], 2e-2)

    max_err["T2"] = max(
        check_pair("T2.gbw_f_p_1GeV", cpp["T2"]["gbw_f_p_1GeV"], float(t2["gbw_f_p_1GeV"]), 1e-13),
        check_pair("T2.gbw_f_Au_1GeV", cpp["T2"]["gbw_f_Au_1GeV"], float(t2["gbw_f_Au_1GeV"]), 1e-13),
        check_pair("T2.mv_wp_b1", cpp["T2"]["mv_wp_b1"], float(t2["mv_wp_b1"]), 1e-13),
        check_pair("T2.mv_wm_b1", cpp["T2"]["mv_wm_b1"], float(t2["mv_wm_b1"]), 1e-13),
        check_pair("T2.sig_frag_had_P4_rad", cpp["T2"]["sig_frag_had_P4_rad"], float(t2["sig_frag_had_P4_rad"]), 1e-13),
        check_pair("T2.d_nuc2_S0", cpp["T2"]["d_nuc2_S0"], float(t2["d_nuc2_S0"]), 1e-13),
    )
    max_err["T3"] = max(
        check_pair("T3.c_fid_1", cpp["T3"]["c_fid_1"], float(t3["c_fid_1"]), 1e-13),
        check_pair("T3.c_fid_2", cpp["T3"]["c_fid_2"], float(t3["c_fid_2"]), 1e-13),
        check_pair("T3.c_fid_3", cpp["T3"]["c_fid_3"], float(t3["c_fid_3"]), 1e-13),
        check_pair("T3.c_fid_deta3_z030", cpp["T3"]["c_fid_deta3_z030"], float(t3["c_fid_deta3_z030"]), 1e-13),
        check_pair("T3.deta_zero", cpp["T3"]["deta_zero"], float(t3["deta_zero"]), 1e-13),
    )
    max_err["T4"] = max(
        check_pair("T4.rho0_fm3", cpp["T4"]["rho0_fm3"], float(t4["rho0_fm3"]), 1e-12),
        check_pair("T4.T_A_0_fm2", cpp["T4"]["T_A_0_fm2"], float(t4["T_A_0_fm2"]), 1e-12),
        check_pair("T4.mean_T_A_MB_fm2", cpp["T4"]["mean_T_A_MB_fm2"], float(t4["mean_T_A_MB_fm2"]), 1e-12),
        check_pair("T4.single_TA_k2_ratio", cpp["T4"]["single_TA_k2_ratio"], float(t4["single_TA_k2_ratio"]), 1e-12),
        check_pair("T4.kurtosis_k4_ratio", cpp["T4"]["kurtosis_k4_ratio"], float(t4["kurtosis_k4_ratio"]), 1e-12),
        check_pair("T4.mean_c_central_ble3", cpp["T4"]["mean_c_central_ble3"], float(t4["mean_c_central_ble3"]), 1e-12),
        check_pair("T4.ww_norm_h_ratio_G0p5", cpp["T4"]["ww_norm_h_ratio_G0p5"], float(t4["ww_norm_h_ratio_G0p5"]), 1e-12),
    )
    max_err["T5"] = max(
        check_pair("T5.iso_gauss_sigma_p_2d", cpp["T5"]["iso_gauss_sigma_p_2d"], float(t5["iso_gauss_sigma_p_2d"]), 1e-5),
        check_pair("T5.iso_gauss_delta_2d", cpp["T5"]["iso_gauss_delta_2d"], float(t5["iso_gauss_delta_2d"]), 1e-6),
    )
    max_err["T6"] = max(
        check_pair("T6.sigma2_I1_at_xi2", cpp["T6"]["sigma2_I1_at_xi2"], float(t6["sigma2_I1_at_xi2"]), 1e-13),
        check_pair("T6.sigma2_I1_at_xi3", cpp["T6"]["sigma2_I1_at_xi3"], float(t6["sigma2_I1_at_xi3"]), 1e-13),
        check_pair("T6.eff_vs_untrunc_at_xi2p5", cpp["T6"]["eff_vs_untrunc_at_xi2p5"], float(t6["eff_vs_untrunc_at_xi2p5"]), 1e-13),
    )
    msg = " ".join(f"{k}={v:.2e}" for k, v in max_err.items())
    print(f"CPP17_CROSS_CHECK=PASS {msg}")


if __name__ == "__main__":
    main()
