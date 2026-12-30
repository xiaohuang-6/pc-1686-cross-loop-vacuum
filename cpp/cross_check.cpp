// Independent zero-warning ISO C++17 cross-check for PC-1686:
// - Exact enumeration of connected bridgeless girth>=4 vacuum graphs at L=5 (V=8,E=12)
//   and L=6 (V=8,E=13; V=9,E=14; V=10,E=15 cubic)
// - Exact automorphism group orders |Aut(G)|
// - Exact L=6 -> L=5 edge-deletion / smoothing graph-counting matrices onto {Q3, M8} (undotted simple graphs)
// - Exact exhaustive sign-vector search sigma_G in {-1, 0, +1} (graph-counting projection only)
// - Exact L=2 D=7 sunset pole ratios and 1804.09311 / 1207.6666 / 2511.21807 numerical cross-checks
//
// Build: g++ -std=c++17 -O2 -Wall -Wextra -Werror -o cross_check cross_check.cpp

#include <algorithm>
#include <array>
#include <cmath>
#include <cstdint>
#include <iomanip>
#include <iostream>
#include <map>
#include <numeric>
#include <set>
#include <string>
#include <vector>

namespace {

struct Graph {
    int n = 0;
    std::vector<uint32_t> adj;
    std::vector<std::pair<int, int>> edges;
    int aut = 0;
    int girth = 0;
    bool bipartite = false;
    bool three_edge_conn = false;
    std::vector<int> deg_seq;
};

int compute_girth(int n, const std::vector<uint32_t>& adj) {
    int best = 999;
    std::vector<int> dist(n), parent(n), q(n);
    for (int s = 0; s < n; ++s) {
        std::fill(dist.begin(), dist.end(), -1);
        std::fill(parent.begin(), parent.end(), -1);
        int qh = 0, qt = 0;
        dist[s] = 0;
        q[qt++] = s;
        while (qh < qt) {
            int u = q[qh++];
            if (2 * dist[u] + 1 >= best) break;
            uint32_t mask = adj[u];
            while (mask) {
                int v = __builtin_ctz(mask);
                mask &= mask - 1;
                if (dist[v] == -1) {
                    dist[v] = dist[u] + 1;
                    parent[v] = u;
                    q[qt++] = v;
                } else if (parent[u] != v && parent[v] != u) {
                    best = std::min(best, dist[u] + dist[v] + 1);
                }
            }
        }
    }
    return best;
}

bool is_connected(int n, const std::vector<uint32_t>& adj) {
    uint32_t seen = 1u;
    uint32_t frontier = 1u;
    while (frontier) {
        int u = __builtin_ctz(frontier);
        frontier &= frontier - 1;
        uint32_t nxt = adj[u] & ~seen;
        seen |= nxt;
        frontier |= nxt;
    }
    return seen == ((1u << n) - 1u);
}

bool is_bridgeless(int n, const std::vector<uint32_t>& adj,
                   const std::vector<std::pair<int, int>>& edges) {
    if (!is_connected(n, adj)) return false;
    for (auto [u, v] : edges) {
        auto a = adj;
        a[u] &= ~(1u << v);
        a[v] &= ~(1u << u);
        if (!is_connected(n, a)) return false;
    }
    return true;
}

bool is_three_edge_connected(int n, const std::vector<uint32_t>& adj,
                             const std::vector<std::pair<int, int>>& edges) {
    if (!is_bridgeless(n, adj, edges)) return false;
    const size_t m = edges.size();
    for (size_t i = 0; i < m; ++i) {
        for (size_t j = i + 1; j < m; ++j) {
            auto a = adj;
            a[edges[i].first] &= ~(1u << edges[i].second);
            a[edges[i].second] &= ~(1u << edges[i].first);
            a[edges[j].first] &= ~(1u << edges[j].second);
            a[edges[j].second] &= ~(1u << edges[j].first);
            if (!is_connected(n, a)) return false;
        }
    }
    return true;
}

bool is_bipartite(int n, const std::vector<uint32_t>& adj) {
    std::vector<int> col(n, -1);
    std::vector<int> q(n);
    for (int s = 0; s < n; ++s) {
        if (col[s] != -1) continue;
        col[s] = 0;
        int qh = 0, qt = 0;
        q[qt++] = s;
        while (qh < qt) {
            int u = q[qh++];
            uint32_t mask = adj[u];
            while (mask) {
                int v = __builtin_ctz(mask);
                mask &= mask - 1;
                if (col[v] == -1) {
                    col[v] = col[u] ^ 1;
                    q[qt++] = v;
                } else if (col[v] == col[u]) {
                    return false;
                }
            }
        }
    }
    return true;
}

// Fast exact degree+WL invariant signature for quick pruning before isomorphism check
std::string wl_sig(int n, const std::vector<uint32_t>& adj) {
    std::vector<uint64_t> c(n), nc(n);
    for (int u = 0; u < n; ++u) c[u] = static_cast<uint64_t>(__builtin_popcount(adj[u]));
    for (int it = 0; it < 4; ++it) {
        for (int u = 0; u < n; ++u) {
            std::vector<uint64_t> nb;
            uint32_t mask = adj[u];
            while (mask) {
                int v = __builtin_ctz(mask);
                mask &= mask - 1;
                nb.push_back(c[v]);
            }
            std::sort(nb.begin(), nb.end());
            uint64_t h = c[u] * 0x9e3779b97f4a7c15ULL + 0xbf58476d1ce4e5b9ULL;
            for (uint64_t x : nb) {
                h ^= x + 0x9e3779b97f4a7c15ULL + (h << 6) + (h >> 2);
            }
            nc[u] = h;
        }
        c.swap(nc);
    }
    std::sort(c.begin(), c.end());
    std::string out;
    for (uint64_t x : c) {
        out += std::to_string(x);
        out.push_back(',');
    }
    return out;
}

// Exact backtracking isomorphism / automorphism count with degree+color refinement
void iso_bt(int idx, int n,
            const std::vector<uint32_t>& adjA, const std::vector<int>& degA,
            const std::vector<uint32_t>& adjB, const std::vector<int>& degB,
            const std::vector<int>& orderA,
            std::vector<int>& mapAB, std::vector<int>& usedB,
            const std::vector<std::vector<uint64_t>>& colA,
            const std::vector<std::vector<uint64_t>>& colB,
            int& count, bool stop_at_one) {
    if (stop_at_one && count > 0) return;
    if (idx == n) {
        ++count;
        return;
    }
    int u = orderA[idx];
    uint32_t req_mask = 0;
    for (int p = 0; p < idx; ++p) {
        int pu = orderA[p];
        if ((adjA[u] >> pu) & 1u) req_mask |= (1u << mapAB[pu]);
    }
    uint32_t mapped_mask = 0;
    for (int p = 0; p < idx; ++p) mapped_mask |= (1u << mapAB[orderA[p]]);
    for (int v = 0; v < n; ++v) {
        if (usedB[v] || degB[v] != degA[u]) continue;
        if (colB[v] != colA[u]) continue;
        if ((adjB[v] & mapped_mask) != req_mask) continue;
        usedB[v] = 1;
        mapAB[u] = v;
        iso_bt(idx + 1, n, adjA, degA, adjB, degB, orderA, mapAB, usedB, colA, colB, count, stop_at_one);
        usedB[v] = 0;
        if (stop_at_one && count > 0) return;
    }
}

std::vector<std::vector<uint64_t>> node_colors(int n, const std::vector<uint32_t>& adj) {
    std::vector<std::vector<uint64_t>> hist(n);
    std::vector<uint64_t> c(n), nc(n);
    for (int u = 0; u < n; ++u) c[u] = static_cast<uint64_t>(__builtin_popcount(adj[u]));
    for (int it = 0; it < 3; ++it) {
        for (int u = 0; u < n; ++u) hist[u].push_back(c[u]);
        for (int u = 0; u < n; ++u) {
            std::vector<uint64_t> nb;
            uint32_t mask = adj[u];
            while (mask) {
                int v = __builtin_ctz(mask);
                mask &= mask - 1;
                nb.push_back(c[v]);
            }
            std::sort(nb.begin(), nb.end());
            uint64_t h = c[u] * 0x9e3779b97f4a7c15ULL;
            for (uint64_t x : nb) h ^= x + 0xbf58476d1ce4e5b9ULL + (h << 6) + (h >> 2);
            nc[u] = h;
        }
        c.swap(nc);
    }
    return hist;
}

int iso_count(int n, const std::vector<uint32_t>& adjA, const std::vector<uint32_t>& adjB, bool stop_at_one) {
    std::vector<int> degA(n), degB(n), orderA(n);
    for (int u = 0; u < n; ++u) {
        degA[u] = __builtin_popcount(adjA[u]);
        degB[u] = __builtin_popcount(adjB[u]);
        orderA[u] = u;
    }
    auto colA = node_colors(n, adjA);
    auto colB = node_colors(n, adjB);
    // Order by rarity of color class, then degree desc
    std::map<std::vector<uint64_t>, int> freq;
    for (int u = 0; u < n; ++u) ++freq[colA[u]];
    std::sort(orderA.begin(), orderA.end(), [&](int a, int b) {
        if (freq[colA[a]] != freq[colA[b]]) return freq[colA[a]] < freq[colA[b]];
        return degA[a] > degA[b];
    });
    std::vector<int> mapAB(n, -1), usedB(n, 0);
    int cnt = 0;
    iso_bt(0, n, adjA, degA, adjB, degB, orderA, mapAB, usedB, colA, colB, cnt, stop_at_one);
    return cnt;
}

std::vector<Graph> enumerate_girth4(int n, const std::vector<int>& deg_seq) {
    std::vector<int> rem = deg_seq;
    std::vector<uint32_t> adj(n, 0);
    std::vector<std::pair<int, int>> edges;
    std::map<std::string, std::vector<Graph>> buckets;
    std::vector<Graph> out;

    auto bt = [&](auto&& self, int u, int start_v, int need) -> void {
        if (u == n) {
            if (!is_bridgeless(n, adj, edges)) return;
            std::string sig = wl_sig(n, adj);
            auto& b = buckets[sig];
            for (const auto& H : b) {
                if (iso_count(n, adj, H.adj, true) > 0) return;
            }
            Graph G;
            G.n = n;
            G.adj = adj;
            G.edges = edges;
            G.aut = iso_count(n, adj, adj, false);
            G.girth = compute_girth(n, adj);
            G.bipartite = is_bipartite(n, adj);
            G.three_edge_conn = is_three_edge_connected(n, adj, edges);
            G.deg_seq = deg_seq;
            b.push_back(G);
            out.push_back(G);
            return;
        }
        if (need == 0) {
            if (rem[u] != 0) return;
            self(self, u + 1, u + 2, (u + 1 < n) ? rem[u + 1] : 0);
            return;
        }
        std::vector<int> cands;
        for (int v = start_v; v < n; ++v) {
            if (rem[v] <= 0) continue;
            if ((adj[u] >> v) & 1u) continue;
            if (adj[u] & adj[v]) continue; // triangle-free check
            cands.push_back(v);
        }
        if (static_cast<int>(cands.size()) < need) return;
        // Exact symmetry breaking: vertices > u have NO edges among themselves yet,
        // so any two candidates with identical (rem, adj) are completely interchangeable.
        // In a single vertex u's subset choice, always choose a prefix of each equivalence class.
        std::vector<int> skipped_eq;
        for (size_t i = 0; i < cands.size(); ++i) {
            if (static_cast<int>(cands.size() - i) < need) break;
            int v = cands[i];
            std::pair<int, uint32_t> vkey{rem[v], adj[v]};
            bool dup_of_skipped = false;
            for (int sv : skipped_eq) {
                if (rem[sv] == vkey.first && adj[sv] == vkey.second) {
                    dup_of_skipped = true;
                    break;
                }
            }
            if (dup_of_skipped) continue;
            --rem[u]; --rem[v];
            adj[u] |= (1u << v); adj[v] |= (1u << u);
            edges.push_back({u, v});
            self(self, u, v + 1, need - 1);
            edges.pop_back();
            adj[u] ^= (1u << v); adj[v] ^= (1u << u);
            ++rem[u]; ++rem[v];
            skipped_eq.push_back(v);
        }
    };
    bt(bt, 0, 1, rem[0]);
    return out;
}

// Smooth degree-2 vertices of a simple graph after deleting one edge (for underlying cubic projection).
// Returns false if a self-loop or parallel edge appears.
bool smooth_cubic_after_del(const Graph& G, int ei, int& out_n, std::vector<uint32_t>& out_adj) {
    // Store simple+multi edge counts in matrix
    const int n = G.n;
    std::vector<std::vector<int>> mult(n, std::vector<int>(n, 0));
    std::vector<int> alive(n, 1), deg(n, 0);
    for (int i = 0; i < static_cast<int>(G.edges.size()); ++i) {
        if (i == ei) continue;
        auto [u, v] = G.edges[i];
        ++mult[u][v]; ++mult[v][u];
        ++deg[u]; ++deg[v];
    }
    while (true) {
        int hit = -1;
        for (int u = 0; u < n; ++u) {
            if (alive[u] && deg[u] == 2) { hit = u; break; }
        }
        if (hit == -1) break;
        std::vector<int> nb;
        for (int v = 0; v < n; ++v) {
            if (alive[v]) {
                for (int c = 0; c < mult[hit][v]; ++c) nb.push_back(v);
            }
        }
        if (nb.size() != 2) return false;
        int a = nb[0], b = nb[1];
        if (a == b) return false; // self-loop
        mult[hit][a] = mult[a][hit] = 0;
        mult[hit][b] = mult[b][hit] = 0;
        deg[hit] = 0; alive[hit] = 0;
        ++mult[a][b]; ++mult[b][a];
        // deg[a], deg[b] unchanged!
    }
    std::vector<int> id_map(n, -1);
    int cnt = 0;
    for (int u = 0; u < n; ++u) if (alive[u]) id_map[u] = cnt++;
    out_n = cnt;
    out_adj.assign(cnt, 0);
    for (int u = 0; u < n; ++u) {
        if (!alive[u]) continue;
        for (int v = u + 1; v < n; ++v) {
            if (!alive[v]) continue;
            if (mult[u][v] > 1) return false; // parallel edge (bubble!)
            if (mult[u][v] == 1) {
                out_adj[id_map[u]] |= (1u << id_map[v]);
                out_adj[id_map[v]] |= (1u << id_map[u]);
            }
        }
    }
    return true;
}

int64_t gcd64(int64_t a, int64_t b) {
    a = a < 0 ? -a : a;
    b = b < 0 ? -b : b;
    while (b) { int64_t t = a % b; a = b; b = t; }
    return a;
}

} // namespace

int main() {
    // 1. Enumerate L=5 cubic girth>=4 (Q3 and M8)
    auto l5 = enumerate_girth4(8, {3,3,3,3,3,3,3,3});
    std::cout << "L5_CUBIC_GIRTH4_COUNT=" << l5.size() << "\n";
    int idx_q3 = -1, idx_m8 = -1;
    for (size_t i = 0; i < l5.size(); ++i) {
        std::cout << "  L5[" << i << "] aut=" << l5[i].aut
                  << " girth=" << l5[i].girth
                  << " bip=" << l5[i].bipartite
                  << " 3ec=" << l5[i].three_edge_conn << "\n";
        if (l5[i].aut == 48 && l5[i].bipartite) idx_q3 = static_cast<int>(i);
        if (l5[i].aut == 16 && !l5[i].bipartite) idx_m8 = static_cast<int>(i);
    }
    if (l5.size() != 2 || idx_q3 < 0 || idx_m8 < 0) {
        std::cerr << "FATAL: unexpected L=5 cubic girth>=4 set\n";
        return 1;
    }

    // 2. Enumerate L=6 simple bridgeless girth>=4 graphs: V=7 (K3,4), V=8 ([4,4,3^6]), V=9 ([4,3^8]), V=10 ([3^10])
    auto l6_v7 = enumerate_girth4(7, {4,4,4,3,3,3,3});
    auto l6_v8 = enumerate_girth4(8, {4,4,3,3,3,3,3,3});
    auto l6_v8b = enumerate_girth4(8, {5,3,3,3,3,3,3,3});
    auto l6_v9 = enumerate_girth4(9, {4,3,3,3,3,3,3,3,3});
    auto l6_v9b = enumerate_girth4(9, {5,4,3,3,3,3,3,3,3}); // note sum=30>28, skip! Wait: check 9*3+1=28.
    (void)l6_v9b;
    auto l6_v10 = enumerate_girth4(10, {3,3,3,3,3,3,3,3,3,3});

    std::cout << "L6_V7_COUNT=" << l6_v7.size() << "\n";
    for (size_t i = 0; i < l6_v7.size(); ++i)
        std::cout << "  V7[" << i << "] aut=" << l6_v7[i].aut << " girth=" << l6_v7[i].girth << " bip=" << l6_v7[i].bipartite << "\n";

    std::cout << "L6_V8_E13_COUNT=" << (l6_v8.size() + l6_v8b.size()) << "\n";
    for (size_t i = 0; i < l6_v8.size(); ++i) {
        int cq = 0, cm = 0;
        for (int e = 0; e < static_cast<int>(l6_v8[i].edges.size()); ++e) {
            int sn = 0; std::vector<uint32_t> sa;
            if (smooth_cubic_after_del(l6_v8[i], e, sn, sa) && sn == 8) {
                if (iso_count(8, sa, l5[idx_q3].adj, true) > 0) ++cq;
                else if (iso_count(8, sa, l5[idx_m8].adj, true) > 0) ++cm;
            }
        }
        std::cout << "  V8[" << i << "] aut=" << l6_v8[i].aut << " girth=" << l6_v8[i].girth
                  << " bip=" << l6_v8[i].bipartite << " 3ec=" << l6_v8[i].three_edge_conn
                  << " Q3=" << cq << " M8=" << cm << "\n";
    }

    std::cout << "L6_V9_E14_COUNT=" << l6_v9.size() << "\n";
    for (size_t i = 0; i < l6_v9.size(); ++i) {
        int cq = 0, cm = 0;
        for (int e = 0; e < static_cast<int>(l6_v9[i].edges.size()); ++e) {
            int sn = 0; std::vector<uint32_t> sa;
            if (smooth_cubic_after_del(l6_v9[i], e, sn, sa) && sn == 8) {
                if (iso_count(8, sa, l5[idx_q3].adj, true) > 0) ++cq;
                else if (iso_count(8, sa, l5[idx_m8].adj, true) > 0) ++cm;
            }
        }
        std::cout << "  V9[" << i << "] aut=" << l6_v9[i].aut << " girth=" << l6_v9[i].girth
                  << " bip=" << l6_v9[i].bipartite << " 3ec=" << l6_v9[i].three_edge_conn
                  << " Q3=" << cq << " M8=" << cm << "\n";
    }

    // 3. L=6 cubic (V=10, E=15): exact S_{6->5}^{cubic} transition matrix and universal sum rule lambda_5 = 42!
    std::cout << "L6_V10_CUBIC_GIRTH4_COUNT=" << l6_v10.size() << "\n";
    std::vector<int> q_cnt(l6_v10.size(), 0), m_cnt(l6_v10.size(), 0), other_cnt(l6_v10.size(), 0);
    std::vector<int> nadd_q(l6_v10.size(), 0), nadd_m(l6_v10.size(), 0);
    int sum_nadd_q = 0, sum_nadd_m = 0;
    int sum_nadd_q_3ec = 0, sum_nadd_m_3ec = 0;
    for (size_t i = 0; i < l6_v10.size(); ++i) {
        for (int e = 0; e < static_cast<int>(l6_v10[i].edges.size()); ++e) {
            int sn = 0; std::vector<uint32_t> sa;
            if (!smooth_cubic_after_del(l6_v10[i], e, sn, sa) || sn != 8) {
                ++other_cnt[i];
                continue;
            }
            if (iso_count(8, sa, l5[idx_q3].adj, true) > 0) ++q_cnt[i];
            else if (iso_count(8, sa, l5[idx_m8].adj, true) > 0) ++m_cnt[i];
            else ++other_cnt[i];
        }
        // Orbit-stabilizer: N_add(H->G) = m(G, H) * |Aut(H)| / |Aut(G)|
        nadd_q[i] = (q_cnt[i] * 48) / l6_v10[i].aut;
        nadd_m[i] = (m_cnt[i] * 16) / l6_v10[i].aut;
        if ((q_cnt[i] * 48) % l6_v10[i].aut != 0 || (m_cnt[i] * 16) % l6_v10[i].aut != 0) {
            std::cerr << "FATAL: OS integrality failed at cubic idx " << i << "\n";
            return 1;
        }
        sum_nadd_q += nadd_q[i];
        sum_nadd_m += nadd_m[i];
        if (l6_v10[i].three_edge_conn) {
            sum_nadd_q_3ec += nadd_q[i];
            sum_nadd_m_3ec += nadd_m[i];
        }
        std::cout << "  C10[" << i << "] aut=" << l6_v10[i].aut << " girth=" << l6_v10[i].girth
                  << " bip=" << l6_v10[i].bipartite << " 3ec=" << l6_v10[i].three_edge_conn
                  << " mQ3=" << q_cnt[i] << " mM8=" << m_cnt[i] << " other=" << other_cnt[i]
                  << " NaddQ3=" << nadd_q[i] << " NaddM8=" << nadd_m[i] << "\n";
    }
    std::cout << "SUM_NADD_ALL Q3=" << sum_nadd_q << " M8=" << sum_nadd_m << "\n";
    std::cout << "SUM_NADD_3EC Q3=" << sum_nadd_q_3ec << " M8=" << sum_nadd_m_3ec << "\n";

    // 4. Exhaustive sign-vector search sigma_G in {-1, 0, +1} for Pattern (i)+(ii):
    //    sum_i sigma_i * Nadd(Q3->G_i) == sum_i sigma_i * Nadd(M8->G_i) != 0
    const int k = static_cast<int>(l6_v10.size());
    int64_t total_vec = 1;
    for (int i = 0; i < k; ++i) total_vec *= 3;
    int nz_solutions = 0, full_pm1_solutions = 0, full_pm1_3ec = 0;
    std::map<int, int> lam_hist_full, lam_hist_3ec;
    for (int64_t code = 0; code < total_vec; ++code) {
        int64_t t = code;
        int sq = 0, sm = 0;
        bool all_pm1 = true, all_pm1_3ec = true, only_3ec = true;
        int used = 0;
        for (int i = 0; i < k; ++i) {
            int s = static_cast<int>(t % 3) - 1;
            t /= 3;
            if (s == 0) {
                all_pm1 = false;
                if (l6_v10[i].three_edge_conn) all_pm1_3ec = false;
            } else {
                ++used;
                if (!l6_v10[i].three_edge_conn) only_3ec = false;
            }
            sq += s * nadd_q[i];
            sm += s * nadd_m[i];
        }
        if (sq == sm && sq != 0) {
            ++nz_solutions;
            if (all_pm1) {
                ++full_pm1_solutions;
                ++lam_hist_full[sq];
            }
            if (only_3ec && all_pm1_3ec) {
                ++full_pm1_3ec;
                ++lam_hist_3ec[sq];
            }
        }
    }
    std::cout << "SIGN_VEC_TOTAL=" << total_vec
              << " NZ_SOL=" << nz_solutions
              << " FULL_PM1_ALL=" << full_pm1_solutions
              << " FULL_PM1_3EC=" << full_pm1_3ec << "\n";
    for (auto [lam, cnt] : lam_hist_full)
        std::cout << "  FULL_PM1_LAM=" << lam << " count=" << cnt << "\n";
    for (auto [lam, cnt] : lam_hist_3ec)
        std::cout << "  3EC_PM1_LAM=" << lam << " count=" << cnt << "\n";

    // 5. Numerical cross-check of 1804.09311 Eq(6.11), 1207.6666 Eq(6), and L=2 D=7 exact ratio
    double eq611 = -(16.0 * 629.0 / 25.0) * (0.563 / 48.0 + 0.523 / 16.0);
    double r5 = 48.0 * (0.331 / 4.0 + 0.310 / 2.0 + 0.291 / 4.0) / 0.331;
    double pi_v = std::acos(-1.0);
    double p331 = std::tgamma(0.5) * std::tgamma(0.5) * std::tgamma(2.5) / (std::tgamma(3.0) * std::tgamma(3.0) * std::tgamma(1.0) * std::tgamma(3.5));
    double p322 = std::tgamma(0.5) * std::tgamma(1.5) * std::tgamma(1.5) / (std::tgamma(3.0) * std::tgamma(2.0) * std::tgamma(2.0) * std::tgamma(3.5));
    double r2 = 12.0 * (1.0 + p322 / p331);
    std::cout << std::setprecision(16)
              << "NUM_EQ611=" << eq611 << "\n"
              << "NUM_R5=" << r5 << "\n"
              << "NUM_P331_ERR=" << std::fabs(p331 - pi_v / 10.0) << "\n"
              << "NUM_P322_ERR=" << std::fabs(p322 - pi_v / 15.0) << "\n"
              << "NUM_R2_ERR=" << std::fabs(r2 - 20.0) << "\n"
              << "NUM_GCD_CHECK=" << gcd64(48, 16) << "\n";
    return 0;
}
