"""34 adversarial physics, math, code, and SHA-256 manifest tamper tests.

Every single mutation is executed in an isolated temporary copy of the repo
and MUST be rejected (nonzero exit code) by the real verifier scripts.
"""
import argparse
import json
import os
import shutil
import subprocess
import sys
import tempfile

import guard  # noqa: F401


def mutate_json(path: str, fn) -> None:
    d = json.load(open(path, "r", encoding="utf-8"))
    fn(d)
    open(path, "w", encoding="utf-8").write(json.dumps(d, indent=2, sort_keys=True) + "\n")


def run_check(cmd: list, cwd: str) -> bool:
    """Return True if the verifier properly REJECTED the tamper (rc != 0)."""
    env = os.environ.copy()
    env["PYTHONDONTWRITEBYTECODE"] = "1"
    env["PYTHONHASHSEED"] = "0"
    p = subprocess.run(cmd, cwd=cwd, env=env, stdout=subprocess.DEVNULL, stderr=subprocess.DEVNULL)
    return p.returncode != 0


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument("--verify", action="store_true")
    args = parser.parse_args()
    assert args.verify

    root = os.getcwd()
    tests = [
        # T1 mutations (6)
        ("T1_01_xi_star_shift", "data/results_t1.json", lambda d: d.__setitem__("xi_star", d["xi_star"] + 1e-4), ["python3", "-B", "src/prove_theorem_1.py", "--verify"]),
        ("T1_02_xi_star_80dps_flip", "data/results_t1.json", lambda d: d.__setitem__("xi_star_80dps", d["xi_star_80dps"][:-2] + "99"), ["python3", "-B", "src/prove_theorem_1.py", "--verify"]),
        ("T1_03_unnorm_sign_flip", "data/results_t1.json", lambda d: d["dilution_table"][0].__setitem__("unnorm_sign", "positive"), ["python3", "-B", "src/prove_theorem_1.py", "--verify"]),
        ("T1_04_detrunc_shift", "data/results_t1.json", lambda d: d["eic_published_benchmarks"][0].__setitem__("sigma_detruncated_rad", 0.500), ["python3", "-B", "src/prove_theorem_1.py", "--verify"]),
        ("T1_05_pedestal_bias_shift", "data/results_t1.json", lambda d: d["pedestal_bias_w_0p3pi_sig_0p35"][2].__setitem__("apparent_B_pct", 1.23), ["python3", "-B", "src/prove_theorem_1.py", "--verify"]),
        ("T1_06_pivot_frac_corrupt", "data/results_t1.json", lambda d: d["pivot_analytic_reversal_fractions"][0].__setitem__("exact_box_fraction_unnorm_lt_1", 0.50), ["python3", "-B", "src/prove_theorem_1.py", "--verify"]),
        # T2 mutations (5)
        ("T2_01_gbw_m2_err", "data/results_t2.json", lambda d: d["gbw_exact_e1_checks"][0].__setitem__("QsA_sq_GeV2", 0.999), ["python3", "-B", "src/prove_theorem_2.py", "--verify"]),
        ("T2_02_mv_MR_bound_flip", "data/results_t2.json", lambda d: d["mv_ww_tmd_and_bound"][1].__setitem__("mulders_rodrigues_satisfied", False), ["python3", "-B", "src/prove_theorem_2.py", "--verify"]),
        ("T2_03_zheng_share_corrupt", "data/results_t2.json", lambda d: d["zheng_1403_2413_table_II_decomposition"][1].__setitem__("marginal_variance_fraction", 0.25), ["python3", "-B", "src/prove_theorem_2.py", "--verify"]),
        ("T2_04_budget_B_shift", "data/results_t2.json", lambda d: d["additive_variance_dilution_budget_90GeV_P4"][2].__setitem__("B_pct", 9.99), ["python3", "-B", "src/prove_theorem_2.py", "--verify"]),
        ("T2_05_pt_scan_monotone", "data/results_t2.json", lambda d: d["eic_89GeV_Q2_2_pt_sweet_spot_scan"][0].__setitem__("B_analytic_dihadron_pct", 1.0), ["python3", "-B", "src/prove_theorem_2.py", "--verify"]),
        # T3 mutations (5)
        ("T3_01_cfid_3_corrupt", "data/results_t3.json", lambda d: d["c_fid_symmetric_table"][2].__setitem__("c_fid_exact", -1.50), ["python3", "-B", "src/prove_theorem_3.py", "--verify"]),
        ("T3_02_deta_zero_shift", "data/results_t3.json", lambda d: d.__setitem__("delta_eta_where_cfid_zero", 2.0), ["python3", "-B", "src/prove_theorem_3.py", "--verify"]),
        ("T3_03_gen_z_corrupt", "data/results_t3.json", lambda d: d["c_fid_arbitrary_z_at_deta3"][2].__setitem__("c_fid_at_deta3", -1.7254), ["python3", "-B", "src/prove_theorem_3.py", "--verify"]),
        ("T3_04_sud_clamp_corrupt", "data/results_t3.json", lambda d: d["clamped_vs_unclamped_sudakov"]["EIC_P4_Q2_4_fid3_clamped"]["exp_neg_S_pert"].__setitem__("b_5.0", 0.5), ["python3", "-B", "src/prove_theorem_3.py", "--verify"]),
        ("T3_05_beta0_shift", "data/results_t3.json", lambda d: d["beta0_nf3_vs_nf5"].__setitem__("beta0_nf5", 0.75), ["python3", "-B", "src/prove_theorem_3.py", "--verify"]),
        # T4 mutations (5)
        ("T4_01_single_TA_k2_corrupt", "data/results_t4.json", lambda d: d["au197_woods_saxon"].__setitem__("single_TA_k2_ratio_over_plugin", 1.138), ["python3", "-B", "src/prove_theorem_4.py", "--verify"]),
        ("T4_02_c_central_corrupt", "data/results_t4.json", lambda d: d["au197_woods_saxon"].__setitem__("mean_c_central_ble3", 2.67), ["python3", "-B", "src/prove_theorem_4.py", "--verify"]),
        ("T4_03_ww_norm_h_convex_flip", "data/results_t4.json", lambda d: d["jensen_inequality_checks"][1].__setitem__("WW_norm_h_ratio_avg_over_plug", 0.95), ["python3", "-B", "src/prove_theorem_4.py", "--verify"]),
        ("T4_04_CT_delta_corrupt", "data/results_t4.json", lambda d: d["global_recoil_CT_model"][0].__setitem__("Delta_CT_indep", -0.01), ["python3", "-B", "src/prove_theorem_4.py", "--verify"]),
        ("T4_05_kurtosis_k4_corrupt", "data/results_t4.json", lambda d: d["au197_woods_saxon"].__setitem__("kurtosis_k4_ratio_E_c2_over_Ec2", 1.0), ["python3", "-B", "src/prove_theorem_4.py", "--verify"]),
        # T5 mutations (3)
        ("T5_01_detJ_corrupt", "data/results_t5.json", lambda d: d["symbolic_proofs"].__setitem__("jacobian_det_abs", 2), ["python3", "-B", "src/prove_theorem_5.py", "--verify"]),
        ("T5_02_slice_ratio_corrupt", "data/results_t5.json", lambda d: d["polar_vs_slice_study"][4].__setitem__("slice_over_2d_delta_ratio", 1.0), ["python3", "-B", "src/prove_theorem_5.py", "--verify"]),
        ("T5_03_positivity_flip", "data/results_t5.json", lambda d: d["positivity_examples"][2].__setitem__("positive_everywhere", True), ["python3", "-B", "src/prove_theorem_5.py", "--verify"]),
        # T6 mutations (4)
        ("T6_01_ARE_corrupt", "data/results_t6.json", lambda d: d["fisher_efficiency_table"][3].__setitem__("ARE_RMS_vs_CRLB", 0.90), ["python3", "-B", "src/prove_theorem_6.py", "--verify"]),
        ("T6_02_N5sig_corrupt", "data/results_t6.json", lambda d: d["channel_significance_and_luminosity"][0].__setitem__("N_each_5sig_stat_only", 1000), ["python3", "-B", "src/prove_theorem_6.py", "--verify"]),
        ("T6_03_det_dilution_corrupt", "data/results_t6.json", lambda d: d["detector_angular_dilution_sigma_p_0p34"][3].__setitem__("B_retention_factor", 0.50), ["python3", "-B", "src/prove_theorem_6.py", "--verify"]),
        ("T6_04_eddington_corrupt", "data/results_t6.json", lambda d: d["eddington_pT_migration_table"][0].__setitem__("eddington_yield_inflation_factor", 1.0), ["python3", "-B", "src/prove_theorem_6.py", "--verify"]),
        # Legacy pivot & audit mutations (3)
        ("PIV_01_cond_count_drop", "data/legacy_pivot_summary.json", lambda d: d["tasks"][0].__setitem__("conditional_var_gt_1_count", 8000), ["python3", "-B", "src/audit_legacy_pivot.py", "--verify"]),
        ("PIV_02_pull_rms_bad", "data/legacy_pivot_summary.json", lambda d: d["tasks"][1].__setitem__("paired_pull_rms_z", 1.50), ["python3", "-B", "src/audit_legacy_pivot.py", "--verify"]),
        ("AUD_01_flag_silenced", "data/audit_report.json", lambda d: d["checked_by_calculation"][3].__setitem__("flagged", False), ["python3", "-B", "src/audit_primary_sources.py", "--verify"]),
        # Manifest SHA-256 tamper tests (3)
        ("MAN_01_readme_byte_flip", "README.md", None, ["python3", "-B", "src/build_manifest.py", "--verify"]),
        ("MAN_02_extra_forbidden_pyc", "src/evil.pyc", None, ["python3", "-B", "src/build_manifest.py", "--verify"]),
        ("MAN_03_legacy_gen_byte_flip", "src/legacy_pivot_gen.cpp", None, ["python3", "-B", "src/build_manifest.py", "--verify"]),
    ]

    from concurrent.futures import ThreadPoolExecutor

    def _run_one(item):
        name, target_rel, mut_fn, cmd = item
        with tempfile.TemporaryDirectory() as tmp:
            work = os.path.join(tmp, name)
            shutil.copytree(root, work, ignore=shutil.ignore_patterns(".git", "__pycache__", "cross_check"))
            target = os.path.join(work, target_rel)
            if name in ("MAN_01_readme_byte_flip", "MAN_03_legacy_gen_byte_flip"):
                with open(target, "a", encoding="utf-8") as f:
                    f.write(" ")
            elif name == "MAN_02_extra_forbidden_pyc":
                with open(target, "wb") as f:
                    f.write(b"\x00\x00\x00\x00")
            else:
                mutate_json(target, mut_fn)
            return name, run_check(cmd, work)

    passed = 0
    failed = []
    with ThreadPoolExecutor(max_workers=4) as ex:
        for name, ok in ex.map(_run_one, tests):
            if ok:
                passed += 1
            else:
                failed.append(name)

    if failed:
        sys.stderr.write(f"TAMPER_SUITE_FAIL {passed}/{len(tests)} missed={failed}\n")
        sys.exit(1)
    print(f"TAMPER_SUITE=PASS {passed}/{len(tests)} rejected")


if __name__ == "__main__":
    main()
