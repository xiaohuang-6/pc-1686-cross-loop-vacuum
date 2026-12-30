#!/usr/bin/env python3
"""Theorem 2: L=6 weighted-girth>=4 vacuum census at D_c=13/3 (W=13):
- Complete scalar sector (d_num=0, P=13): all 7 connected bridgeless wg>=4 multigraphs (delta>=3).
- Undotted simple-graph strata ONLY for d_num=1 (V=9, E=14, 0 dots: 3 graphs) and
  d_num=2 (V=10, E=15, 0 dots, cubic: 6 graphs). Dotted sectors at V<=8 (d_num=1,
  e.g. Q3 + main diagonal with 1 dot) and V<=9 (d_num=2) are NOT enumerated here.
- Exact S_{6->5}^{cubic} underlying-cubic graph-counting matrices and sign vectors
  (pure graph-counting statements only; dots ignored, no IBP reduction).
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


def aut_w(MH):
    B = to_bip(MH)
    nm = lambda a, b: a["color"] == b["color"]
    return sum(1 for _ in isomorphism.GraphMatcher(B, B, node_match=nm).isomorphisms_iter())


def weighted_girth(MH):
    edge_ws = {}
    wg = 999
    for u, v, d in MH.edges(data=True):
        if u == v:
            wg = min(wg, d["w"])
            continue
        k = (min(u, v), max(u, v))
        edge_ws.setdefault(k, []).append(d["w"])
    for k, ws in edge_ws.items():
        if len(ws) >= 2:
            ws_s = sorted(ws)
            wg = min(wg, ws_s[0] + ws_s[1])
    S = nx.Graph()
    S.add_nodes_from(MH.nodes())
    for (u, v), ws in edge_ws.items():
        S.add_edge(u, v, w=min(ws))
    for u, v, d in list(S.edges(data=True)):
        wuv = d["w"]
        S.remove_edge(u, v)
        if nx.has_path(S, u, v):
            wg = min(wg, wuv + nx.shortest_path_length(S, u, v, weight="w"))
        S.add_edge(u, v, w=wuv)
    return wg


def is_bridgeless(MH):
    if not nx.is_connected(MH):
        return False
    S = nx.Graph(MH)
    for u, v in nx.bridges(S):
        if MH.number_of_edges(u, v) == 1:
            return False
    return True


def is_three_edge_connected(G):
    if not nx.is_connected(G):
        return False
    es = list(G.edges())
    for u, v in es:
        H = G.copy(); H.remove_edge(u, v)
        if not nx.is_connected(H):
            return False
    for i in range(len(es)):
        for j in range(i + 1, len(es)):
            H = G.copy()
            H.remove_edge(*es[i]); H.remove_edge(*es[j])
            if not nx.is_connected(H):
                return False
    return True


def dedup_add(catalog, MH):
    B = to_bip(MH)
    nm = lambda a, b: a["color"] == b["color"]
    for _, Bref in catalog:
        if nx.is_isomorphic(B, Bref, node_match=nm):
            return False
    catalog.append((MH, B))
    return True


def enum_simple_girth4(n, deg_seq):
    """Exact symmetry-broken backtracker for simple connected bridgeless girth>=4 graphs."""
    rem = list(deg_seq)
    adj = [0] * n
    edges = []
    buckets = {}
    out = []

    def bt(u, start_v, need):
        if u == n:
            G = nx.Graph()
            G.add_nodes_from(range(n))
            G.add_edges_from(edges)
            if not nx.is_connected(G):
                return
            if any(True for _ in nx.bridges(G)):
                return
            h = nx.weisfeiler_lehman_graph_hash(G)
            b = buckets.setdefault(h, [])
            for H in b:
                if nx.is_isomorphic(G, H):
                    return
            b.append(G)
            out.append(G)
            return
        if need == 0:
            if rem[u] != 0:
                return
            bt(u + 1, u + 2, rem[u + 1] if u + 1 < n else 0)
            return
        cands = [v for v in range(start_v, n) if rem[v] > 0 and ((adj[u] >> v) & 1) == 0 and (adj[u] & adj[v]) == 0]
        if len(cands) < need:
            return
        skipped = []
        for idx, v in enumerate(cands):
            if len(cands) - idx < need:
                break
            vkey = (rem[v], adj[v])
            if vkey in skipped:
                continue
            rem[u] -= 1; rem[v] -= 1
            adj[u] |= (1 << v); adj[v] |= (1 << u)
            edges.append((u, v))
            bt(u, v + 1, need - 1)
            edges.pop()
            adj[u] ^= (1 << v); adj[v] ^= (1 << u)
            rem[u] += 1; rem[v] += 1
            skipped.append(vkey)

    bt(0, 1, rem[0])
    return out


def smooth_after_del(MH, edge_key):
    T = nx.MultiGraph()
    T.add_nodes_from(MH.nodes())
    rm = False
    for u, v, k, d in MH.edges(keys=True, data=True):
        if not rm and (u, v, k) == edge_key:
            rm = True
            continue
        T.add_edge(u, v, w=d["w"])
    require(rm, "Edge not removed")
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


def classify_smooth_5loop(T, Q3, M8):
    if T.number_of_nodes() == 8 and T.number_of_edges() == 12:
        # Check underlying simple graph (ignoring edge weights for cubic topology, and also exact unweighted)
        S = nx.Graph(T)
        if S.number_of_edges() == 12 and nx.girth(S) >= 4:
            if nx.is_isomorphic(S, Q3):
                return "Q3", sorted(d["w"] for _, _, d in T.edges(data=True))
            if nx.is_isomorphic(S, M8):
                return "M8", sorted(d["w"] for _, _, d in T.edges(data=True))
        return "TRI_OR_BUB_8", sorted(d["w"] for _, _, d in T.edges(data=True))
    return f"V{T.number_of_nodes()}_E{T.number_of_edges()}", sorted(d["w"] for _, _, d in T.edges(data=True))


def analyze_sign_vectors(records, aut_q=48, aut_m=16):
    k = len(records)
    full_pm1 = []
    nonneg_01 = []
    all_nz = 0
    for s in itertools.product([-1, 0, 1], repeat=k):
        sq = sum(si * r["Nadd_Q3"] for si, r in zip(s, records))
        sm = sum(si * r["Nadd_M8"] for si, r in zip(s, records))
        if sq == sm and sq != 0:
            all_nz += 1
            if all(si != 0 for si in s):
                full_pm1.append({"sigma": list(s), "lambda": sq})
            if all(si >= 0 for si in s):
                nonneg_01.append({"sigma": list(s), "lambda": sq, "support": sum(s)})
    return {
        "total_vectors": 3 ** k,
        "nonzero_solutions": all_nz,
        "full_pm1_solutions": full_pm1,
        "nonnegative_01_solutions": nonneg_01,
    }


def main():
    Q3 = nx.cubical_graph()
    M8 = nx.Graph()
    M8.add_edges_from([(i, (i + 1) % 8) for i in range(8)] + [(i, i + 4) for i in range(4)])

    # 1. Exact Turan/Mantel complete scalar census: L=6, P=13, d_num=0, bridgeless, wg>=4, delta>=3
    K33 = nx.complete_bipartite_graph(3, 3)
    cat_v6 = []
    for e1, e2 in itertools.combinations_with_replacement(itertools.combinations(range(6), 2), 2):
        if K33.has_edge(*e1) or K33.has_edge(*e2):
            continue
        MH = nx.MultiGraph()
        MH.add_nodes_from(range(6))
        for u, v in K33.edges():
            MH.add_edge(u, v, w=1)
        MH.add_edge(*e1, w=2)
        MH.add_edge(*e2, w=2)
        if weighted_girth(MH) >= 4 and is_bridgeless(MH) and min(dict(MH.degree()).values()) >= 3:
            dedup_add(cat_v6, MH)
    require(len(cat_v6) == 3, f"Expected 3 V=6 scalar graphs, got {len(cat_v6)}")

    atlas7_11 = [G for G in nx.graph_atlas_g() if G.number_of_nodes() == 7 and G.number_of_edges() == 11 and nx.girth(G) >= 4]
    require(len(atlas7_11) == 1, f"Expected 1 triangle-free (7,11) base, got {len(atlas7_11)}")
    cat_v7 = []
    for base in atlas7_11:
        for u, v in itertools.combinations(range(7), 2):
            if base.has_edge(u, v):
                continue
            MH = nx.MultiGraph()
            MH.add_nodes_from(range(7))
            for a, b in base.edges():
                MH.add_edge(a, b, w=1)
            MH.add_edge(u, v, w=2)
            if weighted_girth(MH) >= 4 and is_bridgeless(MH) and min(dict(MH.degree()).values()) >= 3:
                dedup_add(cat_v7, MH)
    require(len(cat_v7) == 2, f"Expected 2 V=7 scalar graphs, got {len(cat_v7)}")

    # V=8, E=13 simple girth>=4 (deg seqs [4,4,3^6] and [5,3^7])
    g_v8_a = enum_simple_girth4(8, [4, 4, 3, 3, 3, 3, 3, 3])
    g_v8_b = enum_simple_girth4(8, [5, 3, 3, 3, 3, 3, 3, 3])
    require(len(g_v8_b) == 0, "Unexpected [5,3^7] girth>=4 graph")
    require(len(g_v8_a) == 2, f"Expected 2 V=8 E=13 graphs, got {len(g_v8_a)}")

    # Verify scalar P=13 total = 3 + 2 + 2 = 7 and check BOTH Q3 and M8 containment!
    scalar_records = []
    for grp, lst in [("V6_E11_2dot", [m for m, _ in cat_v6]), ("V7_E12_1dot", [m for m, _ in cat_v7])]:
        for idx, MH in enumerate(lst):
            q_hit = m_hit = 0
            for u, v, k, d in MH.edges(keys=True, data=True):
                if d["w"] != 1:
                    continue
                T = smooth_after_del(MH, (u, v, k))
                cls, ws = classify_smooth_5loop(T, Q3, M8)
                if cls == "Q3" and ws == [1] * 12:
                    q_hit += 1
                elif cls == "M8" and ws == [1] * 12:
                    m_hit += 1
            scalar_records.append({
                "id": f"{grp}_{idx}",
                "V": MH.number_of_nodes(),
                "E": MH.number_of_edges(),
                "P": sum(d["w"] for _, _, d in MH.edges(data=True)),
                "aut": aut_w(MH),
                "parallel": MH.number_of_edges() != nx.Graph(MH).number_of_edges(),
                "wg": weighted_girth(MH),
                "deg_seq": sorted((d for _, d in MH.degree()), reverse=True),
                "contains_exact_Q3": q_hit,
                "contains_exact_M8": m_hit,
                "edges": sorted((min(u, v), max(u, v), d["w"]) for u, v, d in MH.edges(data=True)),
            })
    for idx, G in enumerate(g_v8_a):
        MH = nx.MultiGraph()
        MH.add_nodes_from(G.nodes())
        for u, v in G.edges():
            MH.add_edge(u, v, w=1)
        q_hit = m_hit = 0
        for u, v, k, d in MH.edges(keys=True, data=True):
            T = smooth_after_del(MH, (u, v, k))
            cls, ws = classify_smooth_5loop(T, Q3, M8)
            if cls == "Q3" and ws == [1] * 12:
                q_hit += 1
            elif cls == "M8" and ws == [1] * 12:
                m_hit += 1
        scalar_records.append({
            "id": f"V8_E13_0dot_{idx}",
            "V": 8, "E": 13, "P": 13,
            "aut": aut_w(MH),
            "parallel": False,
            "wg": nx.girth(G),
            "deg_seq": sorted((d for _, d in G.degree()), reverse=True),
            "bipartite": nx.is_bipartite(G),
            "planar": nx.check_planarity(G)[0],
            "contains_exact_Q3": q_hit,
            "contains_exact_M8": m_hit,
            "edges": sorted((min(u, v), max(u, v), 1) for u, v in G.edges()),
        })
    require(len(scalar_records) == 7, "Total scalar P=13 count != 7")
    require(sum(r["contains_exact_M8"] for r in scalar_records) == 0, "Unexpected M8 in scalar")
    require(sum(r["contains_exact_Q3"] for r in scalar_records) == 1, "Expected exactly 1 Q3 hit in scalar")

    # 2. V=9, E=14 simple girth>=4 (d_num=1, W=13, NO dots; also scalar P=14 at D_c=14/3!)
    g_v9 = enum_simple_girth4(9, [4, 3, 3, 3, 3, 3, 3, 3, 3])
    require(len(g_v9) == 3, f"Expected 3 V=9 E=14 graphs, got {len(g_v9)}")
    v9_records = []
    for idx, G in enumerate(g_v9):
        MH = nx.MultiGraph()
        MH.add_nodes_from(G.nodes())
        for u, v in G.edges():
            MH.add_edge(u, v, w=1)
        deg4_v = [v for v, d in G.degree() if d == 4]
        require(len(deg4_v) == 1, "Expected unique deg-4 vertex")
        v4 = deg4_v[0]
        aut = aut_w(MH)
        mq = mm = other = 0
        # Also track edges INCIDENT to v4 (deleting these leaves ONLY 1 dot -> 1-dot-kill hits exact Q3/M8!)
        v4_q = v4_m = v4_other = 0
        for u, v, k, d in MH.edges(keys=True, data=True):
            T = smooth_after_del(MH, (u, v, k))
            cls, ws = classify_smooth_5loop(T, Q3, M8)
            if cls == "Q3":
                mq += 1
                if v4 in (u, v): v4_q += 1
            elif cls == "M8":
                mm += 1
                if v4 in (u, v): v4_m += 1
            else:
                other += 1
                if v4 in (u, v): v4_other += 1
        require((mq * 48) % aut == 0 and (mm * 16) % aut == 0, "OS integrality failed on V9")
        v9_records.append({
            "id": f"V9_{idx}",
            "V": 9, "E": 14, "aut": aut,
            "girth": nx.girth(G),
            "bipartite": nx.is_bipartite(G),
            "planar": nx.check_planarity(G)[0],
            "three_edge_conn": is_three_edge_connected(G),
            "mQ3": mq, "mM8": mm, "other": other,
            "v4_edge_del": {"Q3": v4_q, "M8": v4_m, "other": v4_other},
            "Nadd_Q3": (mq * 48) // aut,
            "Nadd_M8": (mm * 16) // aut,
            "edges": sorted((min(u, v), max(u, v)) for u, v in G.edges()),
        })
    v9_signs = analyze_sign_vectors(v9_records)

    # 3. V=10, E=15 simple cubic girth>=4 (d_num=2, W=13, NO dots; also D_c=5 scalar P=15!)
    g_v10 = enum_simple_girth4(10, [3] * 10)
    require(len(g_v10) == 6, f"Expected 6 cubic V=10 girth>=4 graphs, got {len(g_v10)}")
    c10_records = []
    for idx, G in enumerate(g_v10):
        MH = nx.MultiGraph()
        MH.add_nodes_from(G.nodes())
        for u, v in G.edges():
            MH.add_edge(u, v, w=1)
        aut = aut_w(MH)
        mq = mm = other = 0
        del_dot_orbits = Counter()
        for u, v, k, d in MH.edges(keys=True, data=True):
            T = smooth_after_del(MH, (u, v, k))
            cls, ws = classify_smooth_5loop(T, Q3, M8)
            if cls == "Q3":
                mq += 1
                # distance between the two dotted edges in Q3!
                dots = [(a, b) for a, b, dd in T.edges(data=True) if dd["w"] == 2]
                require(len(dots) == 2, "Expected 2 dots on Q3")
                common = bool(set(dots[0]) & set(dots[1]))
                del_dot_orbits[f"Q3_adj{int(common)}"] += 1
            elif cls == "M8":
                mm += 1
                dots = [(a, b) for a, b, dd in T.edges(data=True) if dd["w"] == 2]
                require(len(dots) == 2, "Expected 2 dots on M8")
                common = bool(set(dots[0]) & set(dots[1]))
                del_dot_orbits[f"M8_adj{int(common)}"] += 1
            else:
                other += 1
        require((mq * 48) % aut == 0 and (mm * 16) % aut == 0, "OS integrality failed on C10")
        c10_records.append({
            "id": f"C10_{idx}",
            "V": 10, "E": 15, "aut": aut,
            "girth": nx.girth(G),
            "bipartite": nx.is_bipartite(G),
            "planar": nx.check_planarity(G)[0],
            "three_edge_conn": is_three_edge_connected(G),
            "mQ3": mq, "mM8": mm, "other": other,
            "dot_patterns": dict(sorted(del_dot_orbits.items())),
            "Nadd_Q3": (mq * 48) // aut,
            "Nadd_M8": (mm * 16) // aut,
            "edges": sorted((min(u, v), max(u, v)) for u, v in G.edges()),
        })
    require(sum(r["Nadd_Q3"] for r in c10_records) == 42, "Sum Nadd_Q3 != 42")
    require(sum(r["Nadd_M8"] for r in c10_records) == 42, "Sum Nadd_M8 != 42")
    c10_signs = analyze_sign_vectors(c10_records)

    # 4. Also enumerate V=7, E=12 (K3,4) — already 1 graph! And check bipartite / planar / girth-5 obstructions!
    g_v7 = enum_simple_girth4(7, [4, 4, 4, 3, 3, 3, 3])
    require(len(g_v7) == 1 and aut_w(nx.MultiGraph((u, v, {"w": 1}) for u, v in g_v7[0].edges())) == 144, "K3,4 check failed")

    # Verify exact subclass obstructions in C10:
    bipartite_nadd = (sum(r["Nadd_Q3"] for r in c10_records if r["bipartite"]),
                      sum(r["Nadd_M8"] for r in c10_records if r["bipartite"]))
    nonbip_nadd = (sum(r["Nadd_Q3"] for r in c10_records if not r["bipartite"]),
                   sum(r["Nadd_M8"] for r in c10_records if not r["bipartite"]))
    planar_nadd = (sum(r["Nadd_Q3"] for r in c10_records if r["planar"]),
                   sum(r["Nadd_M8"] for r in c10_records if r["planar"]))
    girth5_nadd = (sum(r["Nadd_Q3"] for r in c10_records if r["girth"] >= 5),
                   sum(r["Nadd_M8"] for r in c10_records if r["girth"] >= 5))

    # 5. Also verify V=9 exact v4-incident-edge 1-dot-kill numerator projection!
    # For N_1(G) = sum_{e incident to v4} p_e^2 (or sum of adjacent-to-e pairs around v4):
    # Note: deleting e=(v4, u) leaves 1 dotted edge (a,b) formed by merging the other 2 edges incident to u;
    # wait: for N_1(G) = sum_{u in N(v4)} sum_{a in N(u)\{v4}} p_{ua}^2 (1-dot-kill around v4!):
    # When edge e=(v4, u) is deleted, BOTH other edges incident to u merge into the single dotted edge,
    # contributing 2 copies of (G \ e) with the dot KILLED -> exact dotless Q3 or M8 on the maximal cut!
    # What about edges NOT incident to v4? Deleting them leaves 2 dots (none killed by p_{ua}^2? Wait:
    # if u is an endpoint of e', one of p_{ua}^2 kills 1 of the 2 dots, leaving a 1-dot V=8 graph with 1 degree-4 vertex? NO, V=8 with 1 deg-4? No, V=9 \ e' smooths to V=7 with deg-4 and 2 dots -> lower topology, zero maximal cut on Q3/M8!).
    # Verify explicitly: for V9[1] and V9[2], v4-incident edges give (Q3, M8) = ?
    v9_v4_check = {r["id"]: r["v4_edge_del"] for r in v9_records}

    # Verify the explicit dotted d_num=1 counterexample (V=8, E=13, 1 dot, W=13, wg=4):
    # Q3 plus a main diagonal (distance-3 pair in Q3) with one dotted edge (w=2).
    diag_u, diag_v = next((u, v) for u, v in itertools.combinations(Q3.nodes(), 2) if nx.shortest_path_length(Q3, u, v) == 3)
    Q3_diag_1dot = nx.MultiGraph()
    Q3_diag_1dot.add_nodes_from(Q3.nodes())
    for u, v in Q3.edges():
        Q3_diag_1dot.add_edge(u, v, w=1)
    Q3_diag_1dot.add_edge(diag_u, diag_v, w=2)
    require(Q3_diag_1dot.number_of_nodes() == 8 and Q3_diag_1dot.number_of_edges() == 13, "Bad Q3+diag")
    require(sum(d["w"] for _, _, d in Q3_diag_1dot.edges(data=True)) - 1 == 13, "Q3+diag 1-dot W != 13")
    require(weighted_girth(Q3_diag_1dot) >= 4 and is_bridgeless(Q3_diag_1dot) and min(dict(Q3_diag_1dot.degree()).values()) >= 3, "Q3+diag failed admissibility")
    # Also verify its underlying simple graph matches V8_E13_0dot_0
    require(nx.is_isomorphic(nx.Graph(Q3_diag_1dot), g_v8_a[0]), "Q3+diag simple graph != V8_E13_0dot_0")

    # Verify V<=5 and V>=9 exclusion for scalar d_num=0, P=13, wg>=4, delta>=3:
    # For V<=5, E=V+5, excess P-E=8-V; simple triangle-free max is floor(V^2/4).
    # Each extra parallel edge above floor(V^2/4) creates a 2-cycle requiring w1+w2>=4 (excess >=2 per parallel edge).
    for v_ex in range(1, 6):
        e_ex = v_ex + 5
        excess_avail = 13 - e_ex
        min_par = max(0, e_ex - (v_ex * v_ex) // 4)
        require(min_par * 2 > excess_avail, f"V={v_ex} not excluded by Mantel excess bound")
    require(9 + 5 > 13, "V>=9 has E>=14 > P=13")

    out = {
        "theorem": "T2_L6_SUGRA_census_and_cross_loop_obstructions",
        "scalar_P13_Dc_13_3": {
            "census_scope": "complete_bridgeless_wg_ge_4_delta_ge_3",
            "total_bridgeless_wg4": len(scalar_records),
            "counts_by_V": {"V6": 3, "V7": 2, "V8": 2},
            "total_exact_Q3_hits": sum(r["contains_exact_Q3"] for r in scalar_records),
            "total_exact_M8_hits": sum(r["contains_exact_M8"] for r in scalar_records),
            "records": scalar_records,
        },
        "dnum1_V9_E14_Dc_13_3": {
            "census_scope": "undotted_simple_graphs_only",
            "omitted_dotted_sectors_note": "Excludes dotted d_num=1 sectors with V<=8 (e.g. V=8,E=13 with 1 dot; V=7,E=12 with 2 dots; V=6,E=11 with 3 dots).",
            "omitted_dotted_example": {
                "graph": "Q3 plus main diagonal with 1 dot (w=2) on the diagonal",
                "V": 8, "E": 13, "P": 14, "d_num": 1, "W": 13,
                "wg": weighted_girth(Q3_diag_1dot),
                "bridgeless": is_bridgeless(Q3_diag_1dot),
                "min_deg": min(dict(Q3_diag_1dot.degree()).values()),
                "underlying_simple_matches": "V8_E13_0dot_0",
            },
            "S65_projection_scope": "pure_graph_counting_on_underlying_cubic_topology_only",
            "total_graphs": len(v9_records),
            "records": v9_records,
            "v4_edge_del_summary": v9_v4_check,
            "sign_vectors": v9_signs,
        },
        "dnum2_V10_E15_cubic_Dc_13_3": {
            "census_scope": "undotted_simple_graphs_only",
            "omitted_dotted_sectors_note": "Excludes dotted d_num=2 sectors with V<=9 (e.g. V=9,E=14 with 1 dot; V=8,E=13 with 2 dots; etc.).",
            "S65_projection_scope": "pure_graph_counting_on_underlying_cubic_topology_only",
            "total_graphs": len(c10_records),
            "all_three_edge_connected": all(r["three_edge_conn"] for r in c10_records),
            "sum_Nadd_Q3": 42,
            "sum_Nadd_M8": 42,
            "subclass_sums": {
                "bipartite": list(bipartite_nadd),
                "non_bipartite": list(nonbip_nadd),
                "planar": list(planar_nadd),
                "girth_ge_5_Petersen": list(girth5_nadd),
            },
            "records": c10_records,
            "sign_vectors": c10_signs,
        },
        "checks_passed": True,
    }
    with open("data/results_t2.json", "w") as f:
        json.dump(out, f, indent=2)
    print("T2 PASS:")
    print("  scalar P=13:", len(scalar_records), "Q3 hits:", out["scalar_P13_Dc_13_3"]["total_exact_Q3_hits"], "M8 hits:", out["scalar_P13_Dc_13_3"]["total_exact_M8_hits"])
    print("  V9 (d_num=1):", [(r["id"], r["aut"], r["mQ3"], r["mM8"], r["v4_edge_del"], r["Nadd_Q3"], r["Nadd_M8"]) for r in v9_records])
    print("  C10 (d_num=2):", [(r["id"], r["aut"], r["girth"], r["bipartite"], r["planar"], r["mQ3"], r["mM8"], r["other"], r["Nadd_Q3"], r["Nadd_M8"], r["dot_patterns"]) for r in c10_records])
    print("  C10 subclass sums:", out["dnum2_V10_E15_cubic_Dc_13_3"]["subclass_sums"])
    print("  C10 nonneg {0,1} sols:", c10_signs["nonnegative_01_solutions"])


if __name__ == "__main__":
    main()
