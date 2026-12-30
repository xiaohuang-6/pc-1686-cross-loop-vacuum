#!/usr/bin/env python3
"""Theorem 5: Pure Graph-Counting Joint S_{6->5}^{cubic} and S_{6->4}^{cubic} Farkas
No-Go Statements on the UNDOTTED SIMPLE-GRAPH strata C10 (V=10, E=15, 0 dots, d_num=2),
V9 (V=9, E=14, 0 dots, d_num=1), and V8 (V=8, E=13, 0 dots, d_num=0), exact 2-dot orbit
bijection on Q3 and M8, and two-block positive restoration.

Explicit scope:
1. Covers ONLY the undotted simple-graph strata (dotted d_num=1,2 sectors at V<=8, V<=9
   are NOT included).
2. Pure graph-counting statements ONLY: dots created by deletion are ignored, ALL C(E,2)
   two-edge deletions are included in S_{6->4}^{cubic}, and NO IBP reduction is performed.
   Contrast with Bern et al. (2018) Sec. VII, which keeps only deletions of the most-dotted
   propagators and states that consistency holds after IBP reduction. We do NOT claim these
   projections are necessary conditions for patterns (i)/(ii) of the physical amplitude.
"""
import itertools
import json
import sys
from collections import Counter
from fractions import Fraction
import networkx as nx
from networkx.algorithms import isomorphism

if not __debug__ or sys.flags.optimize:
    sys.stderr.write("ERROR: Optimized mode (-O / PYTHONOPTIMIZE) is forbidden.\n")
    raise SystemExit(2)


def require(cond, msg):
    if not cond:
        raise AssertionError(msg)


def to_bip(MH):
    B = nx.Graph()
    for u in MH.nodes():
        B.add_node(("v", u), color=0)
    for idx, (u, v, d) in enumerate(MH.edges(data=True)):
        B.add_node(("e", idx), color=d["w"])
        B.add_edge(("v", u), ("e", idx))
        B.add_edge(("v", v), ("e", idx))
    return B


def aut_w(B):
    nm = lambda a, b: a["color"] == b["color"]
    return sum(1 for _ in isomorphism.GraphMatcher(B, B, node_match=nm).isomorphisms_iter())


def smooth_del_set(G_edges, drop_idxs):
    T = nx.MultiGraph()
    for k, (u, v) in enumerate(G_edges):
        T.add_node(u); T.add_node(v)
        if k in drop_idxs:
            continue
        T.add_edge(u, v, w=1)
    while True:
        hit = next((x for x in T.nodes() if T.degree(x) == 2), None)
        if hit is None:
            break
        inc = list(T.edges(hit, keys=True, data=True))
        if len(inc) != 2:
            break
        (a1, b1, k1, d1), (a2, b2, k2, d2) = inc
        v1 = b1 if a1 == hit else a1
        v2 = b2 if a2 == hit else a2
        T.remove_node(hit)
        T.add_edge(v1, v2, w=d1["w"] + d2["w"])
    return T


def main():
    with open("data/results_t2.json") as f:
        t2 = json.load(f)

    Q3 = nx.cubical_graph()
    M8 = nx.Graph()
    M8.add_edges_from([(i, (i + 1) % 8) for i in range(8)] + [(i, i + 4) for i in range(4)])
    prism = nx.Graph([(0, 1), (1, 2), (2, 0), (3, 4), (4, 5), (5, 3), (0, 3), (1, 4), (2, 5)])
    K33 = nx.complete_bipartite_graph(3, 3)

    # 1. Exact S_{6->4}^{cubic} counts for C10[0..5] and V9[0..2]
    def get_s64(records):
        rows = []
        for r in records:
            es = r["edges"]
            pr = k3 = oth = 0
            for i in range(len(es)):
                for j in range(i + 1, len(es)):
                    T = smooth_del_set(es, (i, j))
                    if T.number_of_nodes() == 6 and T.number_of_edges() == 9:
                        S = nx.Graph(T)
                        if S.number_of_edges() == 9:
                            if nx.is_isomorphic(S, prism):
                                pr += 1
                            elif nx.is_isomorphic(S, K33):
                                k3 += 1
                            else:
                                oth += 1
            require(oth == 0, f"Unexpected 4-loop cubic graph in {r['id']}")
            rows.append({
                "id": r["id"],
                "aut": r["aut"],
                "Nadd_Q3": r["Nadd_Q3"],
                "Nadd_M8": r["Nadd_M8"],
                "m_prism": pr,
                "m_K33": k3,
                "pr_minus_3k3": pr - 3 * k3,
                "delta_64_scaled": Fraction(pr - 3 * k3, r["aut"]),
                "delta_65_scaled": Fraction(r["Nadd_Q3"] - r["Nadd_M8"], 48),
            })
        return rows

    c10_rows = get_s64(t2["dnum2_V10_E15_cubic_Dc_13_3"]["records"])
    v9_rows = get_s64(t2["dnum1_V9_E14_Dc_13_3"]["records"])

    # Verify Farkas certificate for pure C10:
    # pr - 3*k3 >= 0 for ALL 6 C10 graphs, zero only on {C10_0, C10_4};
    # on {C10_0, C10_4}, Nadd_Q3 - Nadd_M8 = (0, -10) -> forces c4 = 0, leaving only C10_0 with Nadd=(0,0)!
    require(all(r["pr_minus_3k3"] >= 0 for r in c10_rows), "C10 Farkas positivity violated")
    zero_c10 = [r["id"] for r in c10_rows if r["pr_minus_3k3"] == 0]
    require(zero_c10 == ["C10_0", "C10_4"], f"Unexpected C10 zero set: {zero_c10}")
    c10_c4 = next(r for r in c10_rows if r["id"] == "C10_4")
    require(c10_c4["Nadd_Q3"] - c10_c4["Nadd_M8"] == -10, "Unexpected C10_4 Nadd diff")

    # Exhaustive check of ALL 729 sign vectors sigma in {-1, 0, +1}^6 on C10:
    c10_joint_pm = []
    for s in itertools.product([-1, 0, 1], repeat=6):
        sq = sum(si * r["Nadd_Q3"] for si, r in zip(s, c10_rows))
        sm = sum(si * r["Nadd_M8"] for si, r in zip(s, c10_rows))
        spr = sum(Fraction(si * r["m_prism"], r["aut"]) for si, r in zip(s, c10_rows))
        sk3 = sum(Fraction(si * r["m_K33"], r["aut"]) for si, r in zip(s, c10_rows))
        if sq == sm and sq != 0 and spr == 3 * sk3 and sk3 != 0:
            c10_joint_pm.append(list(s))
    require(len(c10_joint_pm) == 0, f"Unexpected C10 joint sign vector: {c10_joint_pm}")

    # Verify Farkas certificate for pure V9:
    # pr - 3*k3 < 0 STRICTLY for ALL 3 V9 graphs!
    require(all(r["pr_minus_3k3"] < 0 for r in v9_rows), "V9 strict negative certificate violated")

    # Check mixed C10 + V9 with unit-magnitude {0, +1} coefficients (sigma_i / |Aut|)!
    combined = c10_rows + v9_rows
    mixed_01_sols = []
    for s in itertools.product([0, 1], repeat=len(combined)):
        sq = sum(si * r["Nadd_Q3"] for si, r in zip(s, combined))
        sm = sum(si * r["Nadd_M8"] for si, r in zip(s, combined))
        spr = sum(Fraction(si * r["m_prism"], r["aut"]) for si, r in zip(s, combined))
        sk3 = sum(Fraction(si * r["m_K33"], r["aut"]) for si, r in zip(s, combined))
        if sq == sm and sq != 0 and spr == 3 * sk3 and sk3 != 0:
            mixed_01_sols.append({
                "selected": [combined[i]["id"] for i in range(len(combined)) if s[i] == 1],
                "lambda_65": sq,
                "K33_coeff": str(sk3),
            })

    # Check ALL 3^9 = 19,683 sign vectors {-1, 0, +1}^9 (ANY nonzero sk3 sign!):
    mixed_pm1_count = 0
    mixed_pm1_samples = []
    for s in itertools.product([-1, 0, 1], repeat=len(combined)):
        sq = sum(si * r["Nadd_Q3"] for si, r in zip(s, combined))
        sm = sum(si * r["Nadd_M8"] for si, r in zip(s, combined))
        spr = sum(Fraction(si * r["m_prism"], r["aut"]) for si, r in zip(s, combined))
        sk3 = sum(Fraction(si * r["m_K33"], r["aut"]) for si, r in zip(s, combined))
        if sq == sm and sq != 0 and spr == 3 * sk3 and sk3 != 0:
            mixed_pm1_count += 1
            if len(mixed_pm1_samples) < 10:
                mixed_pm1_samples.append({
                    "sigma": list(s),
                    "lambda_65": sq,
                    "K33_coeff": str(sk3),
                })
    require(mixed_pm1_count == 0, f"Unexpected mixed C10+V9 solution: {mixed_pm1_samples}")

    # Also compute V8_0, V8_1 S_{6->4}^{cubic} and verify pr - 3*k3 < 0 for BOTH!
    v8_records = [r for r in t2["scalar_P13_Dc_13_3"]["records"] if r["V"] == 8]
    v8_s64 = []
    for r in v8_records:
        es = r["edges"]
        pr = k3 = oth = 0
        for i in range(len(es)):
            for j in range(i + 1, len(es)):
                T = smooth_del_set([(e[0], e[1]) for e in es], (i, j))
                if T.number_of_nodes() == 6 and T.number_of_edges() == 9:
                    S = nx.Graph(T)
                    if S.number_of_edges() == 9:
                        if nx.is_isomorphic(S, prism): pr += 1
                        elif nx.is_isomorphic(S, K33): k3 += 1
                        else: oth += 1
        require(pr - 3 * k3 < 0, f"Expected negative V8 pr-3k3, got {pr-3*k3}")
        v8_s64.append({"id": r["id"], "aut": r["aut"], "m_prism": pr, "m_K33": k3, "other6": oth, "pr_minus_3k3": pr - 3 * k3})

    # Exact 2-block positive restoration: C10_subset + alpha * (V9_1/2 + V9_2/8)!
    dv9 = sum(Fraction(r["pr_minus_3k3"], r["aut"]) for r in v9_rows if r["id"] in ("V9_1", "V9_2"))
    require(dv9 == Fraction(-3, 4), f"Bad dv9: {dv9}")
    two_block = {}
    for nm, idxs in [("C10_2_3", [2, 3]), ("C10_1_4_5", [1, 4, 5]), ("C10_1_to_5", [1, 2, 3, 4, 5])]:
        dc = sum(Fraction(c10_rows[i]["pr_minus_3k3"], c10_rows[i]["aut"]) for i in idxs)
        alpha = -dc / dv9
        require(alpha > 0, "Expected positive alpha")
        lam65 = sum(c10_rows[i]["Nadd_Q3"] for i in idxs) + alpha * 24
        two_block[nm] = {"delta_C10": str(dc), "delta_V9": str(dv9), "alpha": str(alpha), "lambda_65": str(lam65)}
    require(two_block["C10_2_3"]["alpha"] == "3", "Bad alpha for C10_2_3")
    require(two_block["C10_1_4_5"]["alpha"] == "7/2", "Bad alpha for C10_1_4_5")
    require(two_block["C10_1_to_5"]["alpha"] == "13/2", "Bad alpha for C10_1_to_5")

    # 2. Exact bijection between C10[1..5] edge deletions and the 3 + 6 = 9 non-adjacent 2-dot orbits on Q3 and M8!
    def build_2dot_orbits(G):
        cats = []
        es = list(G.edges())
        for i in range(len(es)):
            for j in range(i + 1, len(es)):
                if set(es[i]) & set(es[j]):
                    continue
                MH = nx.MultiGraph()
                for u, v in es:
                    w = 2 if ((u, v) == es[i] or (u, v) == es[j]) else 1
                    MH.add_edge(u, v, w=w)
                B = to_bip(MH)
                nm = lambda a, b: a["color"] == b["color"]
                if not any(nx.is_isomorphic(B, Br, node_match=nm) for Br, _, _ in cats):
                    dmin = min(nx.shortest_path_length(G, a, b) for a in es[i] for b in es[j])
                    cats.append((B, dmin, aut_w(B)))
        return cats

    q3_orbs = build_2dot_orbits(Q3)
    m8_orbs = build_2dot_orbits(M8)
    require(len(q3_orbs) == 3 and len(m8_orbs) == 6, f"Bad 2-dot orbit counts: {len(q3_orbs)}, {len(m8_orbs)}")
    orbit_owners = {}
    for r in t2["dnum2_V10_E15_cubic_Dc_13_3"]["records"]:
        es = r["edges"]
        for i in range(len(es)):
            T = smooth_del_set(es, (i,))
            if T.number_of_nodes() == 8 and T.number_of_edges() == 12:
                S = nx.Graph(T)
                if S.number_of_edges() == 12 and nx.girth(S) >= 4:
                    B = to_bip(T)
                    nm = lambda a, b: a["color"] == b["color"]
                    if nx.is_isomorphic(S, Q3):
                        oi = next(k for k, (Br, _, _) in enumerate(q3_orbs) if nx.is_isomorphic(B, Br, node_match=nm))
                        key = f"Q3_orb{oi}_d{q3_orbs[oi][1]}_aut{q3_orbs[oi][2]}"
                    else:
                        oi = next(k for k, (Br, _, _) in enumerate(m8_orbs) if nx.is_isomorphic(B, Br, node_match=nm))
                        key = f"M8_orb{oi}_d{m8_orbs[oi][1]}_aut{m8_orbs[oi][2]}"
                    prev = orbit_owners.get(key)
                    require(prev is None or prev == r["id"], f"Orbit {key} owned by both {prev} and {r['id']}")
                    orbit_owners[key] = r["id"]
    require(len(orbit_owners) == 9, f"Expected all 9 orbits covered, got {len(orbit_owners)}")

    out = {
        "theorem": "T5_joint_6to5_6to4_Farkas_nogo_and_2dot_bijection",
        "scope": {
            "strata": "undotted_simple_graphs_only",
            "omitted_sectors": "dotted d_num=1 sectors (V<=8) and dotted d_num=2 sectors (V<=9)",
            "projection": "pure_graph_counting_only",
            "physical_necessity_claimed": False,
            "note": "Dots ignored, all C(E,2) two-edge deletions included, no IBP reduction. Bern et al. (2018) Sec. VII keeps only deletions of the most-dotted propagators and evaluates consistency after IBP reduction.",
        },
        "C10_table": [{k: (str(v) if isinstance(v, Fraction) else v) for k, v in r.items()} for r in c10_rows],
        "V9_table": [{k: (str(v) if isinstance(v, Fraction) else v) for k, v in r.items()} for r in v9_rows],
        "pure_C10_Farkas_certificate": {
            "pr_minus_3k3": [r["pr_minus_3k3"] for r in c10_rows],
            "all_nonnegative": True,
            "zero_subset": zero_c10,
            "C10_4_Nadd_diff": -10,
            "joint_pm10_sign_vectors_out_of_729": len(c10_joint_pm),
        },
        "pure_V9_Farkas_certificate": {
            "pr_minus_3k3": [r["pr_minus_3k3"] for r in v9_rows],
            "all_strictly_negative": True,
        },
        "pure_V8_S64_check": v8_s64,
        "two_block_positive_restoration": two_block,
        "mixed_C10_V9_01_solutions": mixed_01_sols,
        "mixed_C10_V9_pm1_any_sign_count": mixed_pm1_count,
        "mixed_C10_V9_pm1_samples": mixed_pm1_samples,
        "Q3_M8_2dot_orbit_bijection": dict(sorted(orbit_owners.items())),
        "checks_passed": True,
    }
    with open("data/results_t5.json", "w") as f:
        json.dump(out, f, indent=2)
    print("T5 PASS:")
    print("  pure C10 joint {-1,0,+1}^6 sols:", len(c10_joint_pm))
    print("  pure V9 pr-3*k3:", [r["pr_minus_3k3"] for r in v9_rows])
    print("  mixed C10+V9 {0,1} sols:", len(mixed_01_sols), mixed_01_sols)
    print("  mixed C10+V9 {-1,0,+1} positive sols:", mixed_pm1_count)
    print("  2-dot orbits bijectively mapped:", len(orbit_owners), "/ 9")


if __name__ == "__main__":
    main()
