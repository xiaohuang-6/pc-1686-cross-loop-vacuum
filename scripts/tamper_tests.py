#!/usr/bin/env python3
"""Adversarial tamper suite (39 tests) for PC-1686.
Each test copies/mutates a single mathematical, numerical, scope, audit, or manifest invariant
in a temporary directory and verifies that the corresponding checker rejects it.
"""
import copy
import json
import os
import shutil
import subprocess
import sys
import tempfile
from fractions import Fraction
import sympy as sp
from flint import arb, ctx

if not __debug__ or sys.flags.optimize:
    sys.stderr.write("ERROR: Optimized mode (-O / PYTHONOPTIMIZE) is forbidden.\n")
    raise SystemExit(2)

ctx.dps = 80
ROOT = os.path.abspath(os.path.join(os.path.dirname(__file__), ".."))


def run_py(script, env_extra=None, py_flags=None):
    env = os.environ.copy()
    if env_extra:
        env.update(env_extra)
    cmd = [sys.executable, "-B"] + (py_flags or []) + [script]
    return subprocess.run(cmd, cwd=ROOT, env=env, capture_output=True, text=True)


def run_expect_fail(name, fn):
    try:
        fn()
    except Exception:
        return (name, True, "rejected")
    return (name, False, "SURVIVED!")


def verify_t1(d):
    assert d["symbolic_proof"]["lambda_values_L4_to_L10"]["6"] == 42
    assert d["symbolic_proof"]["lambda_values_L4_to_L10"]["5"] == 18
    assert d["automorphism_orders"]["Q3"] == 48
    assert d["automorphism_orders"]["M8"] == 16
    assert d["automorphism_orders"]["V4a"] == 4
    assert d["automorphism_orders"]["V4b"] == 2
    assert d["automorphism_orders"]["V4c"] == 4
    assert d["automorphism_orders"]["V3a"] == 6
    assert d["automorphism_orders"]["V3b"] == 2
    assert d["proportionality_lambda"]["SUGRA_5_to_4"] == "1"
    assert d["proportionality_lambda"]["both_4_to_3"] == "3"
    assert d["proportionality_lambda"]["both_3_to_2"] == "4"
    assert d["L2_D7_exact_poles"]["ratio_V322_over_V331"] == "2/3"
    assert d["L2_D7_exact_poles"]["sYM_sub_over_lead_L2_times_Nc2"] == "20"
    assert d["N_add_L4_to_L5_SUGRA"]["V4a"]["Q3"] == 1
    assert d["N_add_L4_to_L5_SUGRA"]["V4b"]["M8"] == 1
    assert d["N_add_L4_to_L5_SUGRA"]["V4c"]["M8"] == 1
    # Verify exact Orbit-Stabilizer relation for Q3 -> V4a (single orbit)
    assert Fraction(d["transition_matrices"]["SUGRA_5_to_4"]["Q3"]["V4a"], d["automorphism_orders"]["Q3"]) == Fraction(d["N_add_L4_to_L5_SUGRA"]["V4a"]["Q3"], d["automorphism_orders"]["V4a"])
    # Verify exact multi-orbit Orbit-Stabilizer sum rule for C10_2 -> M8 (3 edge orbits!)
    od = d["orbit_decomposition_Prop1a"]["C10_2_to_M8"]
    assert len(od["edge_orbits_G"]) == 3
    assert len(od["pair_orbits_H"]) == 3
    assert od["single_term_equality_holds"] is False
    sum_inv = sum(Fraction(1, o["stab_G_e"]) for o in od["edge_orbits_G"])
    assert sum_inv == Fraction(od["sum_1_over_stab"]) == Fraction(od["m_G_H"], od["aut_G"]) == Fraction(od["N_add_H_to_G"], od["aut_H"]) == Fraction(5, 4)
    assert d["symbolic_proof"]["proposition_1b_scope"] == "pure_graph_counting_statement_only"
    # Verify exact L=2 D=7 ratio against 80-dps Arb
    p331 = (arb(1)/2).gamma()**2 * (arb(5)/2).gamma() / (arb(3).gamma()**2 * arb(1).gamma() * (arb(7)/2).gamma())
    p322 = (arb(1)/2).gamma() * (arb(3)/2).gamma()**2 / (arb(3).gamma() * arb(2).gamma()**2 * (arb(7)/2).gamma())
    assert abs(p322 / p331 - arb(str(Fraction(d["L2_D7_exact_poles"]["ratio_V322_over_V331"])))) < arb("1e-70")


def verify_t2(d):
    assert d["scalar_P13_Dc_13_3"]["census_scope"] == "complete_bridgeless_wg_ge_4_delta_ge_3"
    assert d["scalar_P13_Dc_13_3"]["total_bridgeless_wg4"] == 7
    assert d["scalar_P13_Dc_13_3"]["total_exact_Q3_hits"] == 1
    assert d["scalar_P13_Dc_13_3"]["total_exact_M8_hits"] == 0
    assert d["dnum1_V9_E14_Dc_13_3"]["census_scope"] == "undotted_simple_graphs_only"
    assert d["dnum1_V9_E14_Dc_13_3"]["total_graphs"] == 3
    assert d["dnum2_V10_E15_cubic_Dc_13_3"]["census_scope"] == "undotted_simple_graphs_only"
    assert d["dnum2_V10_E15_cubic_Dc_13_3"]["total_graphs"] == 6
    assert d["dnum2_V10_E15_cubic_Dc_13_3"]["sum_Nadd_Q3"] == 42
    assert d["dnum2_V10_E15_cubic_Dc_13_3"]["sum_Nadd_M8"] == 42
    assert sum(r["Nadd_Q3"] for r in d["dnum2_V10_E15_cubic_Dc_13_3"]["records"]) == 42
    assert sum(r["Nadd_M8"] for r in d["dnum2_V10_E15_cubic_Dc_13_3"]["records"]) == 42
    assert d["dnum2_V10_E15_cubic_Dc_13_3"]["subclass_sums"]["bipartite"] == [0, 4]
    assert d["dnum2_V10_E15_cubic_Dc_13_3"]["subclass_sums"]["girth_ge_5_Petersen"] == [0, 2]
    assert d["dnum2_V10_E15_cubic_Dc_13_3"]["all_three_edge_connected"] is True


def verify_t3(d):
    y1, y2, y3, D = sp.symbols("y1 y2 y3 D")
    b_m8 = sp.sympify(d["baikov_maximal_cuts"]["M8"]["B0_str"])
    assert sp.expand(b_m8 - (-2 * y1 * y2 * y3 * (y1 - y2) * (y2 - y3))) == 0
    b_q3 = sp.sympify(d["baikov_maximal_cuts"]["Q3"]["B0_str"])
    assert sp.expand(b_q3 - (-2 * y2 * y3 * (y1 - y2) * (y1 * y2 - y1 * y3 - y2 ** 2))) == 0
    assert d["baikov_maximal_cuts"]["M8"]["nonzero_dB_dz_count"] == 12
    assert d["baikov_maximal_cuts"]["Q3"]["nonzero_dB_dz_count"] == 12
    assert d["baikov_maximal_cuts"]["M8"]["factorization_theorem"]["single_dot_res_e8_N_y3_at_24_5"] == "-1/10"
    assert d["baikov_maximal_cuts"]["M8"]["factorization_theorem"]["single_dot_res_e8_N_y1_at_24_5"] == "-1/10"
    assert d["baikov_maximal_cuts"]["M8"]["factorization_theorem"]["single_dot_res_e0_N_y3_at_24_5"] == "1/20"
    assert d["baikov_maximal_cuts"]["M8"]["factorization_theorem"]["general_D_reduction_claimed"] is False
    assert d["baikov_maximal_cuts"]["M8"]["factorization_theorem"]["projective_weight_at_24_5"] == "0"
    assert d["baikov_maximal_cuts"]["M8"]["factorization_theorem"]["gauge_invariance_verified_slices"] == ["y3=1", "y1=1", "y2=1"]
    assert d["SL5_D_independence"]["Dc6_checks"]["W13_Dc"] == "13/3"
    assert d["SL5_D_independence"]["O_ii_minus_O_jj_D_coeff"] == "0"
    assert d["arb_80dps_uv_values"]["sYM_6loop_1210_sum"] == 48
    assert d["arb_80dps_uv_values"]["sYM_6loop_1804_sum"] == "-84"


def verify_t4(d):
    assert d["ladder_DT_leading_sequence_L1_to_L3"] == [2, 6, 14]
    assert d["matrix_cross_check_max_err"]["SU2"] < 1e-11
    assert d["matrix_cross_check_max_err"]["SU3"] < 1e-11
    assert d["exact_color_factors"]["box_L1"]["(1, 2, 3, 4)"] == {"1": 1}
    assert d["exact_color_factors"]["P2_L2"]["((1, 2), (3, 4))"] == {"1": 6}


def verify_t5(d):
    assert d["scope"]["strata"] == "undotted_simple_graphs_only"
    assert d["scope"]["projection"] == "pure_graph_counting_only"
    assert d["scope"]["physical_necessity_claimed"] is False
    assert d["pure_C10_Farkas_certificate"]["pr_minus_3k3"] == [0, 50, 7, 10, 0, 15]
    assert d["pure_C10_Farkas_certificate"]["joint_pm10_sign_vectors_out_of_729"] == 0
    assert d["pure_V9_Farkas_certificate"]["pr_minus_3k3"] == [-4, -1, -2]
    assert d["mixed_C10_V9_pm1_any_sign_count"] == 0
    assert d["two_block_positive_restoration"]["C10_2_3"]["alpha"] == "3"
    assert d["two_block_positive_restoration"]["C10_1_4_5"]["alpha"] == "7/2"
    assert d["two_block_positive_restoration"]["C10_1_to_5"]["alpha"] == "13/2"
    assert len(d["Q3_M8_2dot_orbit_bijection"]) == 9


def verify_audit(d):
    assert d["n_checked_by_calculation"] == len(d["checked_by_calculation"])
    assert d["n_flagged"] == sum(1 for c in d["checked_by_calculation"] if c["flagged"])
    for c in d["checked_by_calculation"]:
        tol = arb(c["tolerance_rel"])
        if c["relative_diff"].startswith("[+/-"):
            expected_flag = False
        else:
            err = arb(c["relative_diff"].split()[0].lstrip("[")) if c["relative_diff"].startswith("[") else arb(c["relative_diff"])
            expected_flag = bool(err > tol)
        assert c["flagged"] == expected_flag, f"Flag mismatch in {c['id']}"


def main():
    t1 = json.load(open(os.path.join(ROOT, "data/results_t1.json")))
    t2 = json.load(open(os.path.join(ROOT, "data/results_t2.json")))
    t3 = json.load(open(os.path.join(ROOT, "data/results_t3.json")))
    t4 = json.load(open(os.path.join(ROOT, "data/results_t4.json")))
    t5 = json.load(open(os.path.join(ROOT, "data/results_t5.json")))
    aud = json.load(open(os.path.join(ROOT, "data/audit_report.json")))

    # Baseline must pass
    verify_t1(t1); verify_t2(t2); verify_t3(t3); verify_t4(t4); verify_t5(t5); verify_audit(aud)

    results = []

    def mut(obj, path, val):
        c = copy.deepcopy(obj)
        cur = c
        for k in path[:-1]:
            cur = cur[k]
        cur[path[-1]] = val
        return c

    # T1 tampers (8)
    results.append(run_expect_fail("T1_lambda_L6", lambda: verify_t1(mut(t1, ["symbolic_proof", "lambda_values_L4_to_L10", "6"], 40))))
    results.append(run_expect_fail("T1_aut_Q3", lambda: verify_t1(mut(t1, ["automorphism_orders", "Q3"], 24))))
    results.append(run_expect_fail("T1_aut_M8", lambda: verify_t1(mut(t1, ["automorphism_orders", "M8"], 8))))
    results.append(run_expect_fail("T1_OS_ratio", lambda: verify_t1(mut(t1, ["N_add_L4_to_L5_SUGRA", "V4a", "Q3"], 2))))
    results.append(run_expect_fail("T1_L2_ratio", lambda: verify_t1(mut(t1, ["L2_D7_exact_poles", "ratio_V322_over_V331"], "1/2"))))
    results.append(run_expect_fail("T1_L4to3_lam", lambda: verify_t1(mut(t1, ["proportionality_lambda", "both_4_to_3"], "4"))))
    results.append(run_expect_fail("T1_Prop1a_multi_orbit_single_term", lambda: verify_t1(mut(t1, ["orbit_decomposition_Prop1a", "C10_2_to_M8", "sum_1_over_stab"], "1/4"))))
    results.append(run_expect_fail("T1_Prop1a_orbit_count", lambda: verify_t1(mut(t1, ["orbit_decomposition_Prop1a", "C10_2_to_M8", "edge_orbits_G"], [{"size": 5, "stab_G_e": 4, "ratio": "5/4"}]))))

    # T2 tampers (7)
    results.append(run_expect_fail("T2_scalar_count", lambda: verify_t2(mut(t2, ["scalar_P13_Dc_13_3", "total_bridgeless_wg4"], 6))))
    results.append(run_expect_fail("T2_scalar_Q3_hit", lambda: verify_t2(mut(t2, ["scalar_P13_Dc_13_3", "total_exact_Q3_hits"], 0))))
    results.append(run_expect_fail("T2_scalar_M8_hit", lambda: verify_t2(mut(t2, ["scalar_P13_Dc_13_3", "total_exact_M8_hits"], 1))))
    results.append(run_expect_fail("T2_V9_count", lambda: verify_t2(mut(t2, ["dnum1_V9_E14_Dc_13_3", "total_graphs"], 2))))
    results.append(run_expect_fail("T2_C10_sum_Q3", lambda: verify_t2(mut(t2, ["dnum2_V10_E15_cubic_Dc_13_3", "sum_Nadd_Q3"], 40))))
    results.append(run_expect_fail("T2_C10_bipartite", lambda: verify_t2(mut(t2, ["dnum2_V10_E15_cubic_Dc_13_3", "subclass_sums", "bipartite"], [4, 4]))))
    results.append(run_expect_fail("T2_undotted_scope", lambda: verify_t2(mut(t2, ["dnum1_V9_E14_Dc_13_3", "census_scope"], "complete_including_dotted"))))

    # T3 tampers (7)
    results.append(run_expect_fail("T3_BM8_poly", lambda: verify_t3(mut(t3, ["baikov_maximal_cuts", "M8", "B0_str"], "-2*y1**2*y2**2*y3"))))
    results.append(run_expect_fail("T3_BQ3_poly", lambda: verify_t3(mut(t3, ["baikov_maximal_cuts", "Q3", "B0_str"], "-2*y1*y2*y3"))))
    results.append(run_expect_fail("T3_M8_dB_count", lambda: verify_t3(mut(t3, ["baikov_maximal_cuts", "M8", "nonzero_dB_dz_count"], 11))))
    results.append(run_expect_fail("T3_M8_e8_res", lambda: verify_t3(mut(t3, ["baikov_maximal_cuts", "M8", "factorization_theorem", "single_dot_res_e8_N_y3_at_24_5"], "1/10"))))
    results.append(run_expect_fail("T3_M8_e0_res", lambda: verify_t3(mut(t3, ["baikov_maximal_cuts", "M8", "factorization_theorem", "single_dot_res_e0_N_y3_at_24_5"], "-1/20"))))
    results.append(run_expect_fail("T3_SL5_D_indep", lambda: verify_t3(mut(t3, ["SL5_D_independence", "O_ii_minus_O_jj_D_coeff"], "1"))))
    results.append(run_expect_fail("T3_general_D_scope", lambda: verify_t3(mut(t3, ["baikov_maximal_cuts", "M8", "factorization_theorem", "general_D_reduction_claimed"], True))))

    # T4 tampers (4)
    results.append(run_expect_fail("T4_DT_seq", lambda: verify_t4(mut(t4, ["ladder_DT_leading_sequence_L1_to_L3"], [2, 4, 14]))))
    results.append(run_expect_fail("T4_SU2_err", lambda: verify_t4(mut(t4, ["matrix_cross_check_max_err", "SU2"], 1e-6))))
    results.append(run_expect_fail("T4_box_ST", lambda: verify_t4(mut(t4, ["exact_color_factors", "box_L1", "(1, 2, 3, 4)"], {"1": 2}))))
    results.append(run_expect_fail("T4_P2_DT", lambda: verify_t4(mut(t4, ["exact_color_factors", "P2_L2", "((1, 2), (3, 4))"], {"1": 4}))))

    # T5 tampers (6)
    results.append(run_expect_fail("T5_C10_Farkas", lambda: verify_t5(mut(t5, ["pure_C10_Farkas_certificate", "pr_minus_3k3"], [0, 50, -1, 10, 0, 15]))))
    results.append(run_expect_fail("T5_V9_Farkas", lambda: verify_t5(mut(t5, ["pure_V9_Farkas_certificate", "pr_minus_3k3"], [-4, 1, -2]))))
    results.append(run_expect_fail("T5_mixed_zero", lambda: verify_t5(mut(t5, ["mixed_C10_V9_pm1_any_sign_count"], 1))))
    results.append(run_expect_fail("T5_alpha_23", lambda: verify_t5(mut(t5, ["two_block_positive_restoration", "C10_2_3", "alpha"], "2"))))
    results.append(run_expect_fail("T5_orbit_bijection", lambda: verify_t5(mut(t5, ["Q3_M8_2dot_orbit_bijection"], {"only_one": "C10_5"}))))
    results.append(run_expect_fail("T5_graph_counting_scope", lambda: verify_t5(mut(t5, ["scope", "physical_necessity_claimed"], True))))

    # Audit tampers (2)
    results.append(run_expect_fail("AUD_flag_flip", lambda: verify_audit(mut(aud, ["checked_by_calculation", 4, "flagged"], False))))
    results.append(run_expect_fail("AUD_count_mismatch", lambda: verify_audit(mut(aud, ["n_flagged"], 99))))

    # Optimized-mode refusal tampers (4): -O and PYTHONOPTIMIZE=1 must exit literal 2
    for tag, sc in [("T1", "scripts/prove_theorem_1.py"), ("T2", "scripts/prove_theorem_2.py")]:
        p_o = run_py(sc, py_flags=["-O"])
        results.append((f"OPT_REFUSE_dashO_{tag}", p_o.returncode == 2, f"rc={p_o.returncode}"))
        p_e = run_py(sc, env_extra={"PYTHONOPTIMIZE": "1"})
        results.append((f"OPT_REFUSE_env1_{tag}", p_e.returncode == 2, f"rc={p_e.returncode}"))

    # Manifest SHA-256 tamper test (1)
    with tempfile.TemporaryDirectory() as td:
        for fn in ["manifest.json", "README.md", "scripts/manifest_tool.py"]:
            src = os.path.join(ROOT, fn)
            if os.path.exists(src):
                dst = os.path.join(td, fn)
                os.makedirs(os.path.dirname(dst), exist_ok=True)
                shutil.copy2(src, dst)
        if os.path.exists(os.path.join(td, "manifest.json")) and os.path.exists(os.path.join(td, "README.md")):
            with open(os.path.join(td, "README.md"), "a") as fh:
                fh.write("\nTAMPER\n")
            p_m = subprocess.run([sys.executable, "-B", "scripts/manifest_tool.py", "verify"], cwd=td, capture_output=True, text=True)
            results.append(("MANIFEST_SHA256_TAMPER", p_m.returncode != 0, f"rc={p_m.returncode}"))
        else:
            results.append(("MANIFEST_SHA256_TAMPER", False, "manifest or README missing"))

    passed = sum(1 for _, ok, _ in results if ok)
    total = len(results)
    for name, ok, info in results:
        print(f"  [{'PASS' if ok else 'FAIL'}] {name}: {info}")
    print(f"TAMPER SUITE: {passed}/{total} rejected")
    if passed != total:
        raise SystemExit(1)


if __name__ == "__main__":
    main()
