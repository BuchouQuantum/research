// Zero-dependency C++17 exact Z[sqrt(7)] verifier for Theorem 6 / Appendix G.6 (m = 2..8).
// Exhaustively enumerates all connected graph LC classes through 9 vertices
// (OEIS A001349 unlabeled connected graphs; OEIS A090899 LC classes) and verifies
// closure of polytope K across all 273,579,568 sign-included configurations
// using exact integer Walsh-Hadamard transforms and 128-bit Z[sqrt(7)] arithmetic.
//
// Build & run:
//   c++ -std=c++17 -O3 -Wall -Wextra -o /tmp/verify_distill_m8 scripts/verify_distill_m8.cpp
//   /tmp/verify_distill_m8

#include <algorithm>
#include <array>
#include <chrono>
#include <cstdint>
#include <cstdlib>
#include <iomanip>
#include <iostream>
#include <queue>
#include <string>
#include <unordered_set>
#include <vector>

namespace {

using u16 = uint16_t;
using u64 = uint64_t;
using i64 = int64_t;
using i128 = __int128_t;

struct Q {
    i64 a;
    i64 b;
    bool operator==(const Q& o) const { return a == o.a && b == o.b; }
};

inline Q qadd(Q x, Q y) { return {x.a + y.a, x.b + y.b}; }
inline Q qsub(Q x, Q y) { return {x.a - y.a, x.b - y.b}; }
inline Q qneg(Q x) { return {-x.a, -x.b}; }

inline Q qmul(Q x, Q y) {
    return {x.a * y.a + 7 * x.b * y.b, x.a * y.b + x.b * y.a};
}

// Exact sign of a + b*sqrt(7) using 128-bit squaring when signs disagree.
inline int qsign(Q x) {
    if (x.a == 0 && x.b == 0) return 0;
    if (x.a >= 0 && x.b >= 0) return 1;
    if (x.a <= 0 && x.b <= 0) return -1;
    i128 aa = static_cast<i128>(x.a) * static_cast<i128>(x.a);
    i128 bb7 = static_cast<i128>(7) * static_cast<i128>(x.b) * static_cast<i128>(x.b);
    if (x.a > 0) return (aa > bb7) ? 1 : -1;
    return (bb7 > aa) ? 1 : -1;
}

inline Q qabs(Q x) { return (qsign(x) >= 0) ? x : qneg(x); }

// Exact cross-multiplied comparison of x_num/x_den vs y_num/y_den (assuming positive denominators).
// Returns -1, 0, +1. Uses 128-bit arithmetic throughout to eliminate overflow risk.
inline int qcmp_ratio(Q xn, Q xd, Q yn, Q yd) {
    i128 lhs_a = static_cast<i128>(xn.a) * yd.a + static_cast<i128>(7) * xn.b * yd.b;
    i128 lhs_b = static_cast<i128>(xn.a) * yd.b + static_cast<i128>(xn.b) * yd.a;
    i128 rhs_a = static_cast<i128>(yn.a) * xd.a + static_cast<i128>(7) * yn.b * xd.b;
    i128 rhs_b = static_cast<i128>(yn.a) * xd.b + static_cast<i128>(yn.b) * xd.a;
    i128 da = lhs_a - rhs_a;
    i128 db = lhs_b - rhs_b;
    if (da == 0 && db == 0) return 0;
    if (da >= 0 && db >= 0) return 1;
    if (da <= 0 && db <= 0) return -1;
    // Both |da|, |db| <= 2e15, so da*da <= 4e30 < 2^102 << 2^127.
    i128 aa = da * da;
    i128 bb7 = static_cast<i128>(7) * db * db;
    if (da > 0) return (aa > bb7) ? 1 : -1;
    return (bb7 > aa) ? 1 : -1;
}

using Graph = std::array<u16, 9>;

inline u64 encode_graph(const Graph& g, const int perm[9], int n) {
    u64 key = 0;
    int bit = 0;
    for (int i = 0; i < n; ++i) {
        u16 row = g[perm[i]];
        for (int j = i + 1; j < n; ++j) {
            if ((row >> perm[j]) & 1u) {
                key |= (u64(1) << bit);
            }
            ++bit;
        }
    }
    return key;
}

// Label-independent equitable partition refinement + individualization-refinement canonicalizer.
// Guarantees canon_key(G) == canon_key(H) iff G and H are isomorphic.
struct Partition {
    int n;
    int color[9];
    int num_colors;
};

static void refine(const Graph& g, Partition& p) {
    int n = p.n;
    while (p.num_colors < n) {
        // Build label-independent signature for each vertex: (old_color, counts of neighbors per color).
        // Pack counts (each in 0..8, 4 bits) into a 64-bit integer: old_color in top bits,
        // neighbor counts for color 0..num_colors-1 in subsequent 4-bit nibbles.
        u64 sig[9];
        for (int v = 0; v < n; ++v) {
            int counts[9] = {0};
            u16 nbr = g[v];
            while (nbr) {
                int u = __builtin_ctz(nbr);
                nbr &= (nbr - 1);
                counts[p.color[u]]++;
            }
            u64 s = static_cast<u64>(p.color[v]) << 36;
            for (int c = 0; c < p.num_colors; ++c) {
                s |= static_cast<u64>(counts[c]) << (4 * (8 - c));
            }
            sig[v] = s;
        }
        u64 uniq[9];
        for (int v = 0; v < n; ++v) uniq[v] = sig[v];
        std::sort(uniq, uniq + n);
        int m = static_cast<int>(std::unique(uniq, uniq + n) - uniq);
        if (m == p.num_colors) break;
        for (int v = 0; v < n; ++v) {
            p.color[v] = static_cast<int>(std::lower_bound(uniq, uniq + m, sig[v]) - uniq);
        }
        p.num_colors = m;
    }
}

static void canon_dfs(const Graph& g, Partition p, u64& best) {
    int n = p.n;
    if (p.num_colors == n) {
        int perm[9];
        for (int v = 0; v < n; ++v) perm[p.color[v]] = v;
        u64 key = encode_graph(g, perm, n);
        if (key < best) best = key;
        return;
    }
    // Find first non-singleton color class (canonical choice).
    int cell_size[9] = {0};
    for (int v = 0; v < n; ++v) cell_size[p.color[v]]++;
    int target_c = -1;
    for (int c = 0; c < p.num_colors; ++c) {
        if (cell_size[c] > 1) {
            target_c = c;
            break;
        }
    }
    int members[9];
    int mcnt = 0;
    for (int v = 0; v < n; ++v) {
        if (p.color[v] == target_c) members[mcnt++] = v;
    }
    // Skip exact twins inside target_c: swapping twins fixes all other vertices and preserves
    // the entire ordered partition, yielding an isomorphic colored subproblem.
    bool skipped[9] = {false};
    for (int i = 0; i < mcnt; ++i) {
        if (skipped[i]) continue;
        int v = members[i];
        for (int j = i + 1; j < mcnt; ++j) {
            int u = members[j];
            u16 nv = g[v] & ~static_cast<u16>(1u << u);
            u16 nu = g[u] & ~static_cast<u16>(1u << v);
            if (nv == nu) skipped[j] = true;
        }
        Partition next = p;
        // Split target_c into {v} (color target_c) and rest (color target_c + 1), shifting >= target_c+1 up by 1.
        for (int w = 0; w < n; ++w) {
            if (next.color[w] > target_c) {
                next.color[w]++;
            } else if (next.color[w] == target_c && w != v) {
                next.color[w] = target_c + 1;
            }
        }
        next.num_colors++;
        refine(g, next);
        canon_dfs(g, next, best);
    }
}

static u64 canonical_key(const Graph& g, int n) {
    Partition p{};
    p.n = n;
    for (int v = 0; v < n; ++v) p.color[v] = 0;
    p.num_colors = 1;
    refine(g, p);
    u64 best = ~u64(0);
    canon_dfs(g, p, best);
    return best;
}

static Graph local_complement(const Graph& g, int n, int center) {
    Graph h = g;
    u16 nbr = g[center];
    for (int j = 0; j < n; ++j) {
        if ((nbr >> j) & 1u) {
            h[j] ^= static_cast<u16>(nbr ^ (1u << j));
        }
    }
    return h;
}

static bool is_connected(const Graph& g, int n) {
    u16 seen = 1u;
    for (int step = 0; step < n - 1; ++step) {
        u16 add = 0;
        for (int j = 0; j < n; ++j) {
            if ((seen >> j) & 1u) add |= g[j];
        }
        seen |= add;
    }
    return seen == static_cast<u16>((1u << n) - 1u);
}

static Graph make_wheel6() {
    Graph w{};
    for (int j = 0; j < 5; ++j) {
        int nxt = (j + 1) % 5;
        w[j] |= static_cast<u16>((1u << nxt) | (1u << 5));
        w[nxt] |= static_cast<u16>(1u << j);
        w[5] |= static_cast<u16>(1u << j);
    }
    return w;
}

struct Term {
    uint8_t bin;    // 2*label + parity(m - w) in 0..7
    uint16_t u_i;   // input u bits in 0..(2^m - 1)
    uint16_t uv_i;  // (u_i & v_i) in 0..(2^m - 1)
    int32_t val;    // signed 7^((m - w)/2)
};

inline void fwht(int32_t* a, int len) {
    for (int step = 1; step < len; step <<= 1) {
        for (int i = 0; i < len; i += (step << 1)) {
            for (int j = 0; j < step; ++j) {
                int32_t x = a[i + j];
                int32_t y = a[i + j + step];
                a[i + j] = x + y;
                a[i + j + step] = x - y;
            }
        }
    }
}

struct RowSpec {
    int m;
    size_t expected_unlabeled;  // OEIS A001349 for n = m + 1
    size_t expected_lc;         // OEIS A090899 for n = m + 1
    u64 expected_configs;       // expected_lc * (m + 1) * 4^m
    Q target_num;
    Q target_den;
    u64 expected_hits;
    u64 expected_ties;
    const char* label;
};

static std::string fmt_q(Q x) {
    return "(" + std::to_string(x.a) + "," + std::to_string(x.b) + ")";
}

}  // namespace

int main() {
    const auto t0 = std::chrono::steady_clock::now();

    static const RowSpec specs[] = {
        {2,      2,   1,        48ULL, {1, 1},   {4, 0},    24ULL,  0ULL, "(1+q)/4"},
        {3,      6,   2,       512ULL, {10, 1},  {0, 5},    64ULL,  0ULL, "(10+q)/(5q)"},
        {4,     21,   4,      5120ULL, {1, 8},   {23, 0},  160ULL,  0ULL, "(1+8q)/23"},
        {5,    112,  11,     67584ULL, {1, 0},   {1, 0},    24ULL, 24ULL, "1"},
        {6,    853,  26,    745472ULL, {1, 55},  {148, 0}, 896ULL,  0ULL, "(1+55q)/148"},
        {7,  11117, 101,  13238272ULL, {532, 1}, {0, 203},2048ULL,  0ULL, "(532+q)/(203q)"},
        {8, 261080, 440, 259522560ULL, {1, 368}, {977, 0},4608ULL,  0ULL, "(1+368q)/977"},
    };

    const u64 wheel6_key = canonical_key(make_wheel6(), 6);
    static const int32_t pow7[5] = {1, 7, 49, 343, 2401};

    // Start at n = 1 (m = 0): singleton graph.
    std::vector<Graph> reps(1, Graph{});

    u64 total_lc = 0;
    u64 total_configs = 0;
    u64 total_ties = 0;
    u64 total_violations = 0;

    std::cout << "Theorem 6 / Appendix G.6 Exhaustive Z[sqrt(7)] Verifier (m = 2..8)\n";
    std::cout << "m | Unlabeled(A001349) | LC(A090899) | Configs | Exact Max | Max Hits | Ties(=1) | Viol | Time(s)\n";
    std::cout << "--+--------------------+-------------+---------+-----------+----------+----------+------+--------\n";

    for (int m = 1; m <= 8; ++m) {
        const auto row_t0 = std::chrono::steady_clock::now();
        const int n = m + 1;
        std::unordered_set<u64> visited;
        if (m == 7) visited.reserve(25000);
        if (m == 8) visited.reserve(550000);

        std::vector<Graph> next_reps;
        const u16 max_sub = static_cast<u16>((1u << m) - 1u);

        for (const Graph& H : reps) {
            for (u16 S = 1; S <= max_sub; ++S) {
                Graph G = H;
                G[m] = S;
                for (int j = 0; j < m; ++j) {
                    if ((S >> j) & 1u) G[j] |= static_cast<u16>(1u << m);
                }
                u64 key = canonical_key(G, n);
                if (visited.find(key) != visited.end()) continue;

                next_reps.push_back(G);
                visited.insert(key);
                std::queue<Graph> q;
                q.push(G);
                while (!q.empty()) {
                    Graph cur = q.front();
                    q.pop();
                    for (int v = 0; v < n; ++v) {
                        Graph nxt = local_complement(cur, n, v);
                        u64 nk = canonical_key(nxt, n);
                        if (visited.insert(nk).second) {
                            q.push(nxt);
                        }
                    }
                }
            }
        }
        reps = std::move(next_reps);

        if (m == 1) {
            if (visited.size() != 1 || reps.size() != 1) {
                std::cerr << "FAIL at m=1: unexpected class counts\n";
                return 1;
            }
            continue;
        }

        const RowSpec& spec = specs[m - 2];
        if (visited.size() != spec.expected_unlabeled || reps.size() != spec.expected_lc) {
            std::cerr << "FAIL at m=" << m << ": unlabeled=" << visited.size()
                      << " (expected " << spec.expected_unlabeled << "), LC=" << reps.size()
                      << " (expected " << spec.expected_lc << ")\n";
            return 1;
        }

        // Verify wheel6 LC orbit membership if m == 5.
        u64 wheel_rep_key = 0;
        if (m == 5) {
            for (const Graph& G : reps) {
                // Check if wheel6_key is in G's LC orbit.
                std::unordered_set<u64> orb;
                std::queue<Graph> q;
                u64 gk = canonical_key(G, 6);
                orb.insert(gk);
                q.push(G);
                while (!q.empty()) {
                    Graph cur = q.front();
                    q.pop();
                    for (int v = 0; v < 6; ++v) {
                        Graph nxt = local_complement(cur, 6, v);
                        u64 nk = canonical_key(nxt, 6);
                        if (orb.insert(nk).second) q.push(nxt);
                    }
                }
                if (orb.count(wheel6_key)) {
                    wheel_rep_key = gk;
                    break;
                }
            }
            if (wheel_rep_key == 0) {
                std::cerr << "FAIL: 6-vertex wheel LC class not found at m=5\n";
                return 1;
            }
        }

        const int len = 1 << m;
        const int u_total = 1 << (m + 1);
        const u16 in_mask = static_cast<u16>(len - 1);

        u64 configs = 0;
        u64 hits = 0;
        u64 ties = 0;
        u64 violations = 0;
        Q best_num = {0, 0};
        Q best_den = {1, 0};

        std::vector<Term> terms(u_total);
        int32_t A[8][256];

        for (const Graph& G : reps) {
            if (!is_connected(G, n)) {
                std::cerr << "FAIL: disconnected representative at m=" << m << "\n";
                return 1;
            }
            const bool is_wheel = (m == 5 && canonical_key(G, 6) == wheel_rep_key);

            for (int out = 0; out < n; ++out) {
                int order[9];
                int idx = 0;
                for (int i = 0; i < n; ++i) {
                    if (i != out) order[idx++] = i;
                }
                order[m] = out;

                u16 rows[9] = {0};
                for (int i = 0; i < n; ++i) {
                    u16 old_row = G[order[i]];
                    u16 nr = 0;
                    for (int k = 0; k < n; ++k) {
                        if ((old_row >> order[k]) & 1u) nr |= static_cast<u16>(1u << k);
                    }
                    rows[i] = nr;
                }
                const u16 flip = rows[m];
                if (flip == 0) {
                    std::cerr << "FAIL: isolated output vertex at m=" << m << "\n";
                    return 1;
                }

                for (int u = 0; u < u_total; ++u) {
                    u16 v = 0;
                    int deg = 0;
                    for (int i = 0; i < n; ++i) {
                        int p = __builtin_popcount(static_cast<unsigned>(rows[i] & u));
                        if (p & 1) v |= static_cast<u16>(1u << i);
                        if ((u >> i) & 1) deg += p;
                    }
                    int uv_cnt = __builtin_popcount(static_cast<unsigned>(u & v));
                    if ((deg & 1) || (uv_cnt & 1)) {
                        std::cerr << "FAIL: parity invariant violated\n";
                        return 1;
                    }
                    int base_sign = (((deg + uv_cnt) >> 1) & 1) ? -1 : 1;
                    int label = ((u >> m) & 1) + 2 * ((v >> m) & 1);
                    u16 u_i = static_cast<u16>(u & in_mask);
                    u16 v_i = static_cast<u16>(v & in_mask);
                    int w = __builtin_popcount(static_cast<unsigned>(u_i | v_i));
                    int rem = m - w;
                    uint8_t bin = static_cast<uint8_t>(2 * label + (rem & 1));
                    terms[u] = {bin, u_i, static_cast<u16>(u_i & v_i), base_sign * pow7[rem >> 1]};
                }

                for (int d = 0; d < len; ++d) {
                    for (int b = 0; b < 8; ++b) {
                        std::fill(A[b], A[b] + len, 0);
                    }
                    for (int u = 0; u < u_total; ++u) {
                        const Term& t = terms[u];
                        int32_t val = __builtin_parity(static_cast<unsigned>(d & t.uv_i)) ? -t.val : t.val;
                        A[t.bin][t.u_i] += val;
                    }
                    for (int b = 0; b < 8; ++b) {
                        fwht(A[b], len);
                    }

                    for (int ell = 0; ell < len; ++ell) {
                        Q den = {A[0][ell], A[1][ell]};
                        if (qsign(den) <= 0) {
                            std::cerr << "FAIL: non-positive denominator at m=" << m << "\n";
                            return 1;
                        }
                        Q c0 = qabs({A[2][ell], A[3][ell]});
                        Q c1 = qabs({A[4][ell], A[5][ell]});
                        Q c2 = qabs({A[6][ell], A[7][ell]});

                        // Verify audited ell <-> ell^flip sign redundancy on every pair.
                        int mate = ell ^ flip;
                        if (mate < ell) {
                            Q mden = {A[0][mate], A[1][mate]};
                            Q mc0 = qabs({A[2][mate], A[3][mate]});
                            Q mc1 = qabs({A[4][mate], A[5][mate]});
                            Q mc2 = qabs({A[6][mate], A[7][mate]});
                            if (!(mden == den && mc0 == c0 && mc1 == c1 && mc2 == c2)) {
                                std::cerr << "FAIL: ell/ell^flip redundancy mismatch at m=" << m << "\n";
                                return 1;
                            }
                        }

                        Q least = c0;
                        if (qsign(qsub(c1, least)) < 0) least = c1;
                        if (qsign(qsub(c2, least)) < 0) least = c2;
                        Q total = qadd(qadd(c0, c1), c2);
                        // num = (a + b + c) - (3 - q) * c = a + b + (q - 2) * c
                        Q num = qsub(total, qmul({3, -1}, least));

                        int cmp_one = qsign(qsub(num, den));
                        if (cmp_one > 0) {
                            violations++;
                        } else if (cmp_one == 0) {
                            ties++;
                            if (!is_wheel) {
                                std::cerr << "FAIL: unexpected boundary equality outside 6-vertex wheel at m=" << m << "\n";
                                return 1;
                            }
                        }

                        int cmp_target = qcmp_ratio(num, den, spec.target_num, spec.target_den);
                        if (cmp_target > 0) {
                            std::cerr << "FAIL: exceeded expected row maximum at m=" << m
                                      << " num=" << fmt_q(num) << " den=" << fmt_q(den) << "\n";
                            return 1;
                        } else if (cmp_target == 0) {
                            hits++;
                        }

                        if (qcmp_ratio(num, den, best_num, best_den) > 0) {
                            best_num = num;
                            best_den = den;
                        }
                        configs++;
                    }
                }
            }
        }

        const auto row_t1 = std::chrono::steady_clock::now();
        const double row_sec = std::chrono::duration<double>(row_t1 - row_t0).count();

        if (configs != spec.expected_configs || violations != 0 ||
            hits != spec.expected_hits || ties != spec.expected_ties ||
            qcmp_ratio(best_num, best_den, spec.target_num, spec.target_den) != 0) {
            std::cerr << "FAIL at m=" << m << ": configs=" << configs
                      << " hits=" << hits << " ties=" << ties << " viol=" << violations << "\n";
            return 1;
        }

        total_lc += reps.size();
        total_configs += configs;
        total_ties += ties;
        total_violations += violations;

        std::cout << std::setw(1) << m << " | "
                  << std::setw(18) << visited.size() << " | "
                  << std::setw(11) << reps.size() << " | "
                  << std::setw(9) << configs << " | "
                  << std::setw(15) << spec.label << " | "
                  << std::setw(8) << hits << " | "
                  << std::setw(8) << ties << " | "
                  << std::setw(4) << violations << " | "
                  << std::fixed << std::setprecision(3) << row_sec << "\n"
                  << std::flush;
    }

    const auto t1 = std::chrono::steady_clock::now();
    const double total_sec = std::chrono::duration<double>(t1 - t0).count();

    if (total_lc != 585 || total_configs != 273579568ULL || total_ties != 24 || total_violations != 0) {
        std::cerr << "FAIL: summary totals mismatch\n";
        return 1;
    }

    std::cout << "--+--------------------+-------------+---------+-----------+----------+----------+------+--------\n";
    std::cout << "PASS: m=2..8 exhaustive verification complete: "
              << total_lc << " LC classes, " << total_configs
              << " sign-included configurations, " << total_ties
              << " wheel equalities (m=5 only), " << total_violations
              << " violations in " << std::fixed << std::setprecision(3) << total_sec << "s.\n";
    return 0;
}
