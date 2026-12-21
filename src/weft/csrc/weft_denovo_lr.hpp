#pragma once
// WEFT Error-Tolerant Noisy Long-Read De Novo Isoform Assembler (ONT cDNA / direct RNA)
// Pure C++20 / OpenMP, zero external dependencies:
//   1. Depth-free pairwise banded edit-rate estimator on a 2,048-read reservoir sample
//   2. Terminal polyA/polyT tail trimming + canonical (w=5, k_m in {11, 12, 13}) minimizer sketching
//   3. Hash-uniform inverted index + mutual-overlap co-linear minimizer chaining for gene clustering
//   4. Longest-first splice-gap-aware isoform partitioning inside each locus
//   5. Piecewise anchor-banded Needleman-Wunsch majority consensus polishing + spanning-read chimera filter
//   6. Indexed O(M) cross-locus post-polish deduplication + Barron-Rissanen/Kraft FWER gating

#include <zlib.h>
#include <algorithm>
#include <array>
#include <cmath>
#include <cstdint>
#include <cstring>
#include <fstream>
#include <map>
#include <numeric>
#include <string>
#include <tuple>
#include <unordered_map>
#include <unordered_set>
#include <utility>
#include <vector>

#ifdef _OPENMP
#include <omp.h>
#endif

namespace weft {

struct LRMinHit {
    uint64_t h;
    uint32_t pos;
    uint8_t is_rc;
};

struct LRAnchor {
    int32_t q;
    int32_t t;
};

static inline uint64_t lr_splitmix64(uint64_t x) {
    x += 0x9e3779b97f4a7c15ULL;
    x = (x ^ (x >> 30)) * 0xbf58476d1ce4e5b9ULL;
    x = (x ^ (x >> 27)) * 0x94d049bb133111ebULL;
    return x ^ (x >> 31);
}

static inline int lr_b2i(char c) {
    switch (c) {
        case 'A': case 'a': return 0;
        case 'C': case 'c': return 1;
        case 'G': case 'g': return 2;
        case 'T': case 't': case 'U': case 'u': return 3;
        default: return -1;
    }
}

static inline char lr_i2b(int b) {
    static const char T[4] = {'A', 'C', 'G', 'T'};
    return T[b & 3];
}

static inline std::string lr_revcomp(const std::string& s) {
    std::string r(s.size(), 'N');
    for (size_t i = 0; i < s.size(); ++i) {
        int b = lr_b2i(s[s.size() - 1 - i]);
        r[i] = (b >= 0) ? lr_i2b(3 - b) : 'N';
    }
    return r;
}

static inline std::string lr_norm_dna(const std::string& s) {
    std::string r(s.size(), 'N');
    for (size_t i = 0; i < s.size(); ++i) {
        int b = lr_b2i(s[i]);
        r[i] = (b >= 0) ? lr_i2b(b) : 'N';
    }
    return r;
}

// Error-tolerant terminal polyA (3') / polyT (5') tail trimmer:
// trims a terminal homopolymer tail (>= 12 bp, >= 85% A at 3' or >= 85% T at 5') so variable-length
// untrimmed polyA tails never trigger overhang rejection or duplicate contigs.
static inline void lr_trim_polya(std::string& s) {
    const int n = static_cast<int>(s.size());
    if (n < 40) return;
    // Trim 3' polyA tail using maximal-scoring suffix scan (+1 for 'A', -5 for non-'A')
    int best_sc = 0, cur_sc = 0, trim_hi = n;
    for (int i = n - 1; i >= 20; --i) {
        cur_sc += (s[i] == 'A') ? 1 : -5;
        if (cur_sc > best_sc) { best_sc = cur_sc; trim_hi = i; }
        if (cur_sc < best_sc - 20) break;
    }
    int tail_len = n - trim_hi;
    if (tail_len >= 12) {
        int a_cnt = 0;
        for (int i = trim_hi; i < n; ++i) if (s[i] == 'A') ++a_cnt;
        if (a_cnt * 100 >= tail_len * 85) s.resize(static_cast<size_t>(trim_hi));
    }
    // Trim 5' polyT tail symmetrically (for unstranded/reverse reads carrying RC polyA at 5')
    const int n2 = static_cast<int>(s.size());
    if (n2 < 40) return;
    best_sc = 0; cur_sc = 0;
    int trim_lo = 0;
    for (int i = 0; i < n2 - 20; ++i) {
        cur_sc += (s[i] == 'T') ? 1 : -5;
        if (cur_sc > best_sc) { best_sc = cur_sc; trim_lo = i + 1; }
        if (cur_sc < best_sc - 20) break;
    }
    if (trim_lo >= 12) {
        int t_cnt = 0;
        for (int i = 0; i < trim_lo; ++i) if (s[i] == 'T') ++t_cnt;
        if (t_cnt * 100 >= trim_lo * 85) s.erase(0, static_cast<size_t>(trim_lo));
    }
}

// Mirror-symmetric flush poly(A)/poly(T) detection & tail-oriented canonicalization for unstranded mode:
// Computes 3' poly(A) and 5' poly(T) tail lengths independently before trimming (exact mirror images).
static inline void lr_trim_and_orient_unstranded(std::string& s, int8_t& tailed_sense, int8_t& orig_sense) {
    const int n = static_cast<int>(s.size());
    int ta = 0, tt = 0;
    if (n >= 40) {
        int best_sc = 0, cur_sc = 0, trim_hi = n;
        for (int i = n - 1; i >= 20; --i) {
            cur_sc += (s[i] == 'A') ? 1 : -5;
            if (cur_sc > best_sc) { best_sc = cur_sc; trim_hi = i; }
            if (cur_sc < best_sc - 20) break;
        }
        int len_a = n - trim_hi;
        if (len_a >= 12) {
            int ac = 0;
            for (int i = trim_hi; i < n; ++i) if (s[i] == 'A') ++ac;
            if (ac * 100 >= len_a * 85) ta = len_a;
        }
        best_sc = 0; cur_sc = 0;
        int trim_lo = 0;
        for (int i = 0; i < n - 20; ++i) {
            cur_sc += (s[i] == 'T') ? 1 : -5;
            if (cur_sc > best_sc) { best_sc = cur_sc; trim_lo = i + 1; }
            if (cur_sc < best_sc - 20) break;
        }
        if (trim_lo >= 12) {
            int tc = 0;
            for (int i = 0; i < trim_lo; ++i) if (s[i] == 'T') ++tc;
            if (tc * 100 >= trim_lo * 85) tt = trim_lo;
        }
    }
    if (ta > 0 || tt > 0) {
        if (tt + ta + 20 <= n) {
            if (ta > 0) s.resize(static_cast<size_t>(n - ta));
            if (tt > 0) s.erase(0, static_cast<size_t>(tt));
        } else {
            s.clear();
        }
    }
    if (ta > 0 && tt == 0) {
        tailed_sense = 1;
        orig_sense = 1;
    } else if (tt > 0 && ta == 0) {
        s = lr_revcomp(s);
        tailed_sense = 1;
        orig_sense = -1;
    } else {
        tailed_sense = 0;
        std::string r = lr_revcomp(s);
        if (r < s) {
            s = std::move(r);
            orig_sense = -1;
        } else {
            orig_sense = 1;
        }
    }
}

// Extract canonical (w, k) minimizers from sequence s (skips pure homopolymers / dinucleotide repeats / N)
static inline void lr_extract_minimizers(const std::string& s, int k, int w, std::vector<LRMinHit>& out) {
    out.clear();
    if (static_cast<int>(s.size()) < k) return;
    uint64_t mask = (1ULL << (2 * k)) - 1ULL;
    uint64_t fwd = 0, rc = 0;
    int valid = 0;
    const int n = static_cast<int>(s.size());

    struct KM { uint64_t h; uint32_t pos; uint8_t is_rc; };
    std::vector<KM> ring(w);
    int r_head = 0, r_cnt = 0;
    uint32_t last_emitted = UINT32_MAX;

    for (int i = 0; i < n; ++i) {
        int b = lr_b2i(s[i]);
        if (b < 0) { valid = 0; fwd = 0; rc = 0; r_cnt = 0; continue; }
        fwd = ((fwd << 2) | static_cast<uint64_t>(b)) & mask;
        rc = (rc >> 2) | (static_cast<uint64_t>(3 - b) << (2 * (k - 1)));
        if (++valid < k) continue;
        // Skip pure homopolymers
        uint64_t a0 = fwd & 3ULL;
        uint64_t homo = 0;
        for (int t = 0; t < k; ++t) homo = (homo << 2) | a0;
        if (fwd == homo) continue;
        // Skip 2-base low-complexity dinucleotide repeats
        uint64_t d0 = fwd & 15ULL;
        if ((fwd & 255ULL) == (d0 | (d0 << 4))) {
            uint64_t rep2 = 0;
            for (int t = 0; t < k; t += 2) rep2 = (rep2 << 4) | d0;
            if ((fwd & mask) == (rep2 & mask)) continue;
        }

        uint8_t is_r = (rc < fwd) ? 1 : 0;
        uint64_t can = is_r ? rc : fwd;
        uint64_t h = lr_splitmix64(can);
        uint32_t pos = static_cast<uint32_t>(i - k + 1);

        ring[r_head] = {h, pos, is_r};
        r_head = (r_head + 1) % w;
        if (r_cnt < w) ++r_cnt;
        if (r_cnt == w) {
            int best = 0;
            for (int j = 1; j < w; ++j) {
                if (ring[j].h < ring[best].h || (ring[j].h == ring[best].h && ring[j].pos < ring[best].pos))
                    best = j;
            }
            if (ring[best].pos != last_emitted) {
                out.push_back({ring[best].h, ring[best].pos, ring[best].is_rc});
                last_emitted = ring[best].pos;
            }
        }
    }
}

// O(m log m) strictly increasing co-linear anchor chain (patience LIS on t after sorting by q)
static inline std::vector<LRAnchor> lr_colinear_chain(std::vector<LRAnchor>& pts) {
    if (pts.empty()) return {};
    std::sort(pts.begin(), pts.end(), [](const LRAnchor& a, const LRAnchor& b) {
        if (a.q != b.q) return a.q < b.q;
        return a.t > b.t;
    });
    const size_t n = pts.size();
    std::vector<int32_t> tails_t;
    std::vector<size_t> tails_idx;
    std::vector<int> prev(n, -1);
    tails_t.reserve(n);
    tails_idx.reserve(n);
    for (size_t i = 0; i < n; ++i) {
        int32_t tv = pts[i].t;
        auto it = std::lower_bound(tails_t.begin(), tails_t.end(), tv);
        size_t pos = static_cast<size_t>(it - tails_t.begin());
        if (pos > 0) prev[i] = static_cast<int>(tails_idx[pos - 1]);
        if (it == tails_t.end()) {
            tails_t.push_back(tv);
            tails_idx.push_back(i);
        } else {
            *it = tv;
            tails_idx[pos] = i;
        }
    }
    std::vector<LRAnchor> chain;
    if (tails_idx.empty()) return chain;
    int cur = static_cast<int>(tails_idx.back());
    while (cur >= 0) {
        chain.push_back(pts[cur]);
        cur = prev[cur];
    }
    std::reverse(chain.begin(), chain.end());
    return chain;
}

struct LRMinMap {
    std::unordered_map<uint64_t, std::vector<std::pair<uint32_t, uint8_t>>> by_h;
    uint32_t len = 0;
    int32_t idx_lo = 0;
    int32_t idx_hi = 0;
    void build(const std::vector<LRMinHit>& m, uint32_t L, int k_use) {
        by_h.clear(); len = L;
        if (m.empty()) { idx_lo = 0; idx_hi = static_cast<int32_t>(L); return; }
        idx_lo = static_cast<int32_t>(m.front().pos);
        idx_hi = std::min<int32_t>(static_cast<int32_t>(L), static_cast<int32_t>(m.back().pos) + k_use);
        by_h.reserve(m.size());
        for (const auto& x : m) {
            auto& v = by_h[x.h];
            if (v.size() < 4) v.push_back({x.pos, x.is_rc});
        }
    }
};

static inline std::vector<LRAnchor> lr_chain_read_to_map(
    const std::vector<LRMinHit>& qm,
    uint32_t qlen,
    const LRMinMap& tm,
    int k_use,
    bool allow_rc,
    bool& out_rc
) {
    std::vector<LRAnchor> pts_fwd, pts_rc;
    for (const auto& x : qm) {
        auto it = tm.by_h.find(x.h);
        if (it == tm.by_h.end()) continue;
        for (const auto& tp : it->second) {
            if (x.is_rc == tp.second) {
                pts_fwd.push_back({static_cast<int32_t>(x.pos), static_cast<int32_t>(tp.first)});
            } else if (allow_rc) {
                int32_t q_rev = static_cast<int32_t>(qlen) - static_cast<int32_t>(x.pos) - k_use;
                if (q_rev >= 0) pts_rc.push_back({q_rev, static_cast<int32_t>(tp.first)});
            }
        }
    }
    auto cf = lr_colinear_chain(pts_fwd);
    if (!allow_rc) { out_rc = false; return cf; }
    auto cr = lr_colinear_chain(pts_rc);
    if (cr.size() > cf.size()) { out_rc = true; return cr; }
    out_rc = false;
    return cf;
}

// Banded Levenshtein edit distance on short inter-anchor segments (<= 200 bp)
static inline int lr_banded_edit_dist(const std::string& q, int q0, int qlen, const std::string& t, int t0, int tlen) {
    if (qlen <= 0) return std::max(0, tlen);
    if (tlen <= 0) return std::max(0, qlen);
    if (qlen == tlen && std::memcmp(q.data() + q0, t.data() + t0, qlen) == 0) return 0;
    const int diff = std::abs(qlen - tlen);
    const int band = std::min(std::max(qlen, tlen), std::max(10, diff + static_cast<int>(0.30 * std::max(qlen, tlen))));
    const int W = 2 * band + 1;
    const int INF = 1000000;
    std::vector<int> prev(W, INF), cur(W, INF);
    for (int j = 0; j <= std::min(tlen, band); ++j) prev[j + band] = j;
    for (int i = 1; i <= qlen; ++i) {
        std::fill(cur.begin(), cur.end(), INF);
        int j_lo = std::max(0, i - band);
        int j_hi = std::min(tlen, i + band);
        for (int j = j_lo; j <= j_hi; ++j) {
            int d = j - i + band;
            int best = INF;
            if (j > 0 && d > 0) best = std::min(best, cur[d - 1] + 1);
            if (d + 1 < W) best = std::min(best, prev[d + 1] + 1);
            if (j > 0) {
                int cost = (q[q0 + i - 1] == t[t0 + j - 1]) ? 0 : 1;
                best = std::min(best, prev[d] + cost);
            } else {
                best = std::min(best, prev[d + 1] + 1);
            }
            cur[d] = best;
        }
        std::swap(prev, cur);
    }
    int fd = tlen - qlen + band;
    return (fd >= 0 && fd < W) ? prev[fd] : INF;
}

// Depth-free empirical per-base error estimator on a bounded reservoir sample of single-end reads:
// Measures direct pairwise edit distance between overlapping same-isoform read pairs (2*eps*(1-eps) -> eps).
// Completely invariant to sequencing depth (10 reads/tx to 1.1M+ reads) and works identically on FASTQ and FASTA!
static inline double lr_estimate_depth_free_error(
    const std::vector<std::string>& sample_reads,
    bool allow_rc,
    int& out_n_pairs
) {
    out_n_pairs = 0;
    const size_t ns = sample_reads.size();
    if (ns < 2) return 0.0;

    constexpr int K_PROBE = 11;
    constexpr int W_PROBE = 5;
    std::vector<std::string> seqs(ns);
    for (size_t i = 0; i < ns; ++i) {
        seqs[i] = lr_norm_dna(sample_reads[i]);
        lr_trim_polya(seqs[i]);
    }
    std::sort(seqs.begin(), seqs.end());
    std::vector<std::vector<LRMinHit>> mins(ns);
    for (size_t i = 0; i < ns; ++i) {
        lr_extract_minimizers(seqs[i], K_PROBE, W_PROBE, mins[i]);
    }

    std::unordered_map<uint64_t, std::vector<uint32_t>> inv;
    inv.reserve(ns * 16);
    for (size_t i = 0; i < ns; ++i) {
        std::unordered_set<uint64_t> seen;
        for (const auto& mh : mins[i]) {
            if (seen.insert(mh.h).second) {
                auto& v = inv[mh.h];
                if (v.size() < 32) v.push_back(static_cast<uint32_t>(i));
            }
        }
    }

    double tot_edits = 0.0;
    double tot_bp = 0.0;
    int n_topo_pairs = 0, n_dovetails = 0;
    std::unordered_map<uint32_t, uint32_t> hits;
    for (size_t i = 0; i < ns && out_n_pairs < 96; ++i) {
        if (mins[i].size() < 5) continue;
        hits.clear();
        size_t step = std::max<size_t>(1, mins[i].size() / 48);
        for (size_t k_i = 0; k_i < mins[i].size(); k_i += step) {
            auto it = inv.find(mins[i][k_i].h);
            if (it == inv.end()) continue;
            for (uint32_t j : it->second) if (j > i) ++hits[j];
        }
        uint32_t best_j = UINT32_MAX, best_h = 4;
        std::vector<uint32_t> topo_js;
        for (const auto& kv : hits) {
            if (kv.second > best_h || (kv.second == best_h && kv.first < best_j)) {
                best_h = kv.second; best_j = kv.first;
            }
            if (kv.second >= 4) topo_js.push_back(kv.first);
        }
        if (best_j == UINT32_MAX) continue;
        std::sort(topo_js.begin(), topo_js.end());
        LRMinMap mm_i;
        mm_i.build(mins[i], static_cast<uint32_t>(seqs[i].size()), K_PROBE);
        // Check alignment topology deterministically on median-index overlapping partner (zero RNG!)
        if (!topo_js.empty()) {
            uint32_t samp_j = topo_js[topo_js.size() / 2];
            bool rc_s = false;
            auto ch_s = lr_chain_read_to_map(mins[samp_j], static_cast<uint32_t>(seqs[samp_j].size()), mm_i, K_PROBE, allow_rc, rc_s);
            if (ch_s.size() >= 4) {
                int32_t qls = static_cast<int32_t>(seqs[samp_j].size()), tls = static_cast<int32_t>(seqs[i].size());
                int32_t ql_s = ch_s.front().q, tl_s = ch_s.front().t;
                int32_t qr_s = qls - (ch_s.back().q + K_PROBE), tr_s = tls - (ch_s.back().t + K_PROBE);
                int32_t min_ls = std::min(qls, tls);
                int32_t dov_thr = std::max<int32_t>(40, static_cast<int32_t>(0.25 * min_ls));
                bool is_dovetail = ((ql_s > dov_thr && tr_s > dov_thr) || (tl_s > dov_thr && qr_s > dov_thr));
                ++n_topo_pairs;
                if (is_dovetail) ++n_dovetails;
            }
        }
        bool rc_f = false;
        auto ch = lr_chain_read_to_map(mins[best_j], static_cast<uint32_t>(seqs[best_j].size()), mm_i, K_PROBE, allow_rc, rc_f);
        if (ch.size() < 5) continue;
        int32_t qspan = ch.back().q - ch.front().q + K_PROBE;
        int32_t tspan = ch.back().t - ch.front().t + K_PROBE;
        int32_t max_l = static_cast<int32_t>(std::max(seqs[best_j].size(), seqs[i].size()));
        if (qspan < 180 || tspan < 180) continue;
        if (qspan < static_cast<int32_t>(0.75 * max_l) || tspan < static_cast<int32_t>(0.75 * max_l)) continue;

        std::string qseq = rc_f ? lr_revcomp(seqs[best_j]) : seqs[best_j];
        const std::string& tseq = seqs[i];
        int pair_ed = 0, pair_bp = 0;
        bool clean_iso = true;
        for (size_t a = 0; a < ch.size(); ++a) {
            pair_bp += K_PROBE;
            if (a + 1 < ch.size()) {
                int q1 = ch[a].q + K_PROBE, t1 = ch[a].t + K_PROBE;
                int q2 = ch[a + 1].q, t2 = ch[a + 1].t;
                int ql = q2 - q1, tl = t2 - t1;
                if (ql < 0 || tl < 0) {
                    int ov = std::max(-ql, -tl);
                    pair_bp -= std::min(ov, K_PROBE);
                    continue;
                }
                int dmax = std::max(ql, tl);
                if (dmax > 200 || std::abs(ql - tl) > std::max(20, static_cast<int>(0.25 * dmax))) {
                    clean_iso = false;
                    break;
                }
                int ed = lr_banded_edit_dist(qseq, q1, ql, tseq, t1, tl);
                if (ed >= 100000) { clean_iso = false; break; }
                pair_ed += ed;
                pair_bp += std::max(ql, tl);
            }
        }
        if (clean_iso && pair_bp >= 100) {
            tot_edits += static_cast<double>(pair_ed);
            tot_bp += static_cast<double>(pair_bp);
            ++out_n_pairs;
        }
    }
    // Dispatch to whole-molecule engine only when observed staggered dovetails sit significantly below 0.50
    // (one-sided binomial z <= -3.0, p < 0.0013), keeping shotgun fragment libraries (read <= ~60% of transcript) on the k-mer engine.
    if (out_n_pairs < 3 || tot_bp < 300.0) { out_n_pairs = 0; return 0.0; }
    if (n_topo_pairs >= 6) {
        double z_dov = (static_cast<double>(n_dovetails) - 0.5 * static_cast<double>(n_topo_pairs))
                     / (0.5 * std::sqrt(static_cast<double>(n_topo_pairs)));
        if (z_dov > -3.0) { out_n_pairs = 0; return 0.0; }
    }
    double d = std::min(0.45, tot_edits / tot_bp);
    // Approximate independent-error inversion: d ~ 2*eps*(1 - eps) => eps ~ (1 - sqrt(1 - 2*d)) / 2
    return 0.5 * (1.0 - std::sqrt(std::max(0.0, 1.0 - 2.0 * d)));
}

// Banded Needleman-Wunsch alignment between two short segments (typically 10..200 bp between minimizer anchors)
struct ConsensusPile {
    int L = 0;
    std::vector<std::array<uint32_t, 5>> base_cnt; // A, C, G, T, DEL
    std::vector<std::unordered_map<std::string, uint32_t>> ins_cnt;
    std::vector<uint32_t> cov;

    void init(const std::string& tmpl) {
        L = static_cast<int>(tmpl.size());
        base_cnt.assign(L, {0, 0, 0, 0, 0});
        ins_cnt.assign(L + 1, {});
        cov.assign(L, 0);
        for (int i = 0; i < L; ++i) {
            int b = lr_b2i(tmpl[i]);
            if (b >= 0) { base_cnt[i][b] += 1; cov[i] += 1; }
        }
    }

    void add_segment_nw(const std::string& q, int q0, int qlen, const std::string& t, int t0, int tlen) {
        if (tlen <= 0 && qlen <= 0) return;
        if (tlen <= 0) {
            if (qlen <= 15 && t0 >= 0 && t0 <= L) ins_cnt[t0][q.substr(q0, qlen)] += 1;
            return;
        }
        if (qlen <= 0) {
            for (int j = 0; j < tlen && t0 + j < L; ++j) { base_cnt[t0 + j][4] += 1; cov[t0 + j] += 1; }
            return;
        }
        if (qlen == tlen && std::memcmp(q.data() + q0, t.data() + t0, qlen) == 0) {
            for (int j = 0; j < tlen; ++j) {
                int b = lr_b2i(q[q0 + j]);
                if (b >= 0) base_cnt[t0 + j][b] += 1;
                cov[t0 + j] += 1;
            }
            return;
        }
        if (std::max(qlen, tlen) > 400) return;

        const int diff = std::abs(qlen - tlen);
        const int band = std::min(std::max(qlen, tlen), std::max(12, diff + static_cast<int>(0.25 * std::max(qlen, tlen))));
        const int W = 2 * band + 1;
        const int NEG = -10000000;
        std::vector<int> dp((qlen + 1) * W, NEG);
        std::vector<uint8_t> bt((qlen + 1) * W, 0);
        auto idx = [&](int i, int j) -> int {
            int d = j - i + band;
            return (d >= 0 && d < W) ? (i * W + d) : -1;
        };
        dp[idx(0, 0)] = 0;
        for (int i = 0; i <= qlen; ++i) {
            int j_lo = std::max(0, i - band);
            int j_hi = std::min(tlen, i + band);
            for (int j = j_lo; j <= j_hi; ++j) {
                if (i == 0 && j == 0) continue;
                int best = NEG; uint8_t dir = 0;
                if (i > 0 && j > 0) {
                    int pi = idx(i - 1, j - 1);
                    if (pi >= 0 && dp[pi] > NEG / 2) {
                        int sc = dp[pi] + ((q[q0 + i - 1] == t[t0 + j - 1]) ? 2 : -2);
                        if (sc > best) { best = sc; dir = 1; }
                    }
                }
                if (i > 0) {
                    int pi = idx(i - 1, j);
                    if (pi >= 0 && dp[pi] > NEG / 2) {
                        int sc = dp[pi] - 3;
                        if (sc > best) { best = sc; dir = 2; }
                    }
                }
                if (j > 0) {
                    int pi = idx(i, j - 1);
                    if (pi >= 0 && dp[pi] > NEG / 2) {
                        int sc = dp[pi] - 3;
                        if (sc > best) { best = sc; dir = 3; }
                    }
                }
                int ci = idx(i, j);
                dp[ci] = best;
                bt[ci] = dir;
            }
        }
        int ci = qlen, cj = tlen;
        if (idx(ci, cj) < 0 || dp[idx(ci, cj)] <= NEG / 2) return;
        std::string cur_ins;
        while (ci > 0 || cj > 0) {
            int k = idx(ci, cj);
            uint8_t d = (k >= 0) ? bt[k] : 0;
            if (d == 2) {
                cur_ins.push_back(q[q0 + ci - 1]);
                --ci;
            } else {
                if (!cur_ins.empty()) {
                    std::reverse(cur_ins.begin(), cur_ins.end());
                    if (cur_ins.size() <= 15 && t0 + cj >= 0 && t0 + cj <= L)
                        ins_cnt[t0 + cj][cur_ins] += 1;
                    cur_ins.clear();
                }
                if (d == 1) {
                    int b = lr_b2i(q[q0 + ci - 1]);
                    if (b >= 0 && t0 + cj - 1 < L) base_cnt[t0 + cj - 1][b] += 1;
                    if (t0 + cj - 1 < L) cov[t0 + cj - 1] += 1;
                    --ci; --cj;
                } else if (d == 3) {
                    if (t0 + cj - 1 < L) { base_cnt[t0 + cj - 1][4] += 1; cov[t0 + cj - 1] += 1; }
                    --cj;
                } else {
                    break;
                }
            }
        }
        if (!cur_ins.empty()) {
            std::reverse(cur_ins.begin(), cur_ins.end());
            if (cur_ins.size() <= 15 && t0 >= 0 && t0 <= L) ins_cnt[t0][cur_ins] += 1;
        }
    }

    std::string call_consensus() const {
        uint32_t peak_c = 0;
        for (uint32_t c : cov) if (c > peak_c) peak_c = c;
        uint32_t min_c = (peak_c >= 10) ? 3u : 2u;
        int lo = 0, hi = L - 1;
        while (lo < L && cov[lo] < min_c) ++lo;
        while (hi >= lo && cov[hi] < min_c) --hi;
        if (hi - lo + 1 < 100) return {};
        std::string out;
        out.reserve(hi - lo + 64);
        for (int i = lo; i <= hi; ++i) {
            if (i > lo && !ins_cnt[i].empty()) {
                uint32_t span_c = std::min(cov[i - 1], cov[i]);
                uint32_t tot_ins = 0, best_ic = 0;
                std::string best_is;
                for (const auto& kv : ins_cnt[i]) {
                    tot_ins += kv.second;
                    if (kv.second > best_ic || (kv.second == best_ic && kv.first < best_is)) {
                        best_ic = kv.second; best_is = kv.first;
                    }
                }
                if (tot_ins * 2 > span_c && !best_is.empty()) out.append(best_is);
            }
            const auto& bc = base_cnt[i];
            int best_b = 0;
            for (int b = 1; b < 5; ++b) if (bc[b] > bc[best_b]) best_b = b;
            if (best_b < 4) out.push_back(lr_i2b(best_b));
        }
        return out;
    }
};

struct LRDeNovoIsoform {
    int locus_id = 0;
    int iso_idx = 0;
    std::string seq;
    double support = 0.0;
    int64_t t_votes = 0;
    int64_t o_votes = 0;
    int64_t n_reads = 0;
};

static inline std::vector<LRDeNovoIsoform> run_denovo_longread_core(
    std::vector<std::string>&& raw_reads,
    int n_threads,
    int stranded_mode,
    double eps_est,
    int& out_km_used,
    int& out_n_loci
) {
    out_n_loci = 0;
    const size_t N = raw_reads.size();
    if (N < 2) { out_km_used = 12; return {}; }

#ifdef _OPENMP
    if (n_threads > 0) omp_set_num_threads(n_threads);
#else
    (void)n_threads;
#endif

    // 1. Normalize DNA (U->T), trim variable terminal polyA/polyT tails, & canonicalize read order
    //    (sorting normalized sequences by (length desc, lex asc) guarantees 100% invariance to input file row order!)
    std::vector<std::string> seqs = std::move(raw_reads);
    const bool is_unstranded = (stranded_mode == 0 || stranded_mode == 3);
    std::vector<int8_t> read_tailed(N, 0), read_orig(N, 1);
    #pragma omp parallel for schedule(dynamic, 64)
    for (size_t i = 0; i < N; ++i) {
        if (is_unstranded) {
            seqs[i] = lr_norm_dna(seqs[i]);
            lr_trim_and_orient_unstranded(seqs[i], read_tailed[i], read_orig[i]);
        } else {
            seqs[i] = (stranded_mode == 2) ? lr_revcomp(seqs[i]) : lr_norm_dna(seqs[i]);
            lr_trim_polya(seqs[i]);
        }
    }
    {
        std::vector<size_t> sidx(N);
        std::iota(sidx.begin(), sidx.end(), 0);
        std::sort(sidx.begin(), sidx.end(), [&](size_t a, size_t b) {
            if (seqs[a].size() != seqs[b].size()) return seqs[a].size() > seqs[b].size();
            return seqs[a] < seqs[b];
        });
        std::vector<std::string> s_sorted(N);
        std::vector<int8_t> t_sorted(N), o_sorted(N);
        for (size_t i = 0; i < N; ++i) {
            s_sorted[i] = std::move(seqs[sidx[i]]);
            t_sorted[i] = read_tailed[sidx[i]];
            o_sorted[i] = read_orig[sidx[i]];
        }
        seqs = std::move(s_sorted);
        read_tailed = std::move(t_sorted);
        read_orig = std::move(o_sorted);
    }

    // Zero-hash error calibration from a uniform Bresenham stride of up to 4,096 reads across canonically sorted `seqs`
    // (guarantees LR k_m and contigs are 100% independent of any Pass-0 hash salt!)
    double eps_cal = eps_est;
    {
        size_t ns_cal = std::min<size_t>(N, 4096);
        std::vector<std::string> cal_samp;
        cal_samp.reserve(ns_cal);
        for (size_t si = 0; si < ns_cal; ++si) {
            cal_samp.push_back(seqs[(si * N) / ns_cal]);
        }
        int cal_pairs = 0;
        double e_b = lr_estimate_depth_free_error(cal_samp, is_unstranded, cal_pairs);
        if (cal_pairs >= 4 && e_b > 0.0) eps_cal = e_b;
    }

    // Error-calibrated minimizer k_m in [11, 13] via (1 - eps)^k_m ~ 0.35 (using zero-hash eps_cal)
    double e_cl = std::max(0.02, std::min(0.25, eps_cal));
    int km = static_cast<int>(std::floor(std::log(0.35) / std::log(1.0 - e_cl)));
    km = std::max(11, std::min(13, km));
    out_km_used = km;
    const int W_MIN = 5;
    std::vector<std::vector<LRMinHit>> mins(N);
    std::vector<int32_t> idx_lo(N, 0), idx_hi(N, 0);
    #pragma omp parallel for schedule(dynamic, 64)
    for (size_t i = 0; i < N; ++i) {
        lr_extract_minimizers(seqs[i], km, W_MIN, mins[i]);
        if (!mins[i].empty()) {
            idx_lo[i] = static_cast<int32_t>(mins[i].front().pos);
            idx_hi[i] = std::min<int32_t>(static_cast<int32_t>(seqs[i].size()), static_cast<int32_t>(mins[i].back().pos) + km);
        }
    }

    // 2. Parallel 64-shard wave-compacted flat-CSR inverted minimizer index (bit-exact canonical parity with v1!):
    //    - Sharded by splitmix64(h) >> 58 (uniform 1/64 load balance even on window-minimum hashes & k < 29).
    //    - Per-read dedup sorts by (h, pos) and keeps the FIRST occurrence in scan order (exact match to seen_r).
    //    - 8 waves x 8 shards with 16-byte packed RawPost keeps transient staging at ~1/8th of raw minimizers!
    //    - 64-bit Bresenham stride over canonical `order` (<= 128 length quantiles), flat CSR + len==0 empty sentinel (h==0 safe!).
    std::vector<uint32_t> order(N);
    std::iota(order.begin(), order.end(), 0);
    std::sort(order.begin(), order.end(), [&](uint32_t a, uint32_t b) {
        if (seqs[a].size() != seqs[b].size()) return seqs[a].size() > seqs[b].size();
        return a < b;
    });
    std::vector<uint32_t> rank_of(N, 0);
    for (uint32_t r = 0; r < N; ++r) rank_of[order[r]] = r;

    auto lr_shard_mix = [](uint64_t x) -> uint64_t {
        x += 0x9e3779b97f4a7c15ULL;
        x = (x ^ (x >> 30)) * 0xbf58476d1ce4e5b9ULL;
        x = (x ^ (x >> 27)) * 0x94d049bb133111ebULL;
        return x ^ (x >> 31);
    };

    struct InvEntry { uint32_t rid; uint32_t pos; uint8_t is_rc; };
    struct RawPost { uint64_t h; uint32_t ord_rank; uint32_t pos_rc; }; // 16 bytes packed (pos << 1 | is_rc)
    struct CsrSlot { uint64_t h; uint32_t off; uint32_t len; }; // len == 0 marks empty slot (h == 0 safe!)
    struct InvShard {
        std::vector<InvEntry> entries;
        std::vector<CsrSlot> table;
        size_t mask = 0;
        inline std::pair<const InvEntry*, uint32_t> find(uint64_t key, uint64_t mixed) const {
            if (table.empty()) return {nullptr, 0};
            size_t idx = static_cast<size_t>(mixed) & mask;
            while (true) {
                const auto& sl = table[idx];
                if (sl.len == 0) return {nullptr, 0};
                if (sl.h == key) return {entries.data() + sl.off, sl.len};
                idx = (idx + 1) & mask;
            }
        }
    };

    constexpr size_t N_SH = 64;
    constexpr size_t W_SH = 8; // 8 waves of 8 shards -> peak transient staging <= 12.5% of total!
    std::array<InvShard, N_SH> inv_shards;
    int n_thr = 1;
#ifdef _OPENMP
    n_thr = std::max(1, omp_get_max_threads());
#endif
    // Note: keep original scan order of `mins[i]` intact for Step 3 chaining, dedup only into a wave-local tiny buffer!
    for (size_t w0 = 0; w0 < N_SH; w0 += W_SH) {
        std::vector<std::array<std::vector<RawPost>, W_SH>> tl_b(static_cast<size_t>(n_thr));
        #pragma omp parallel
        {
            int tid = 0;
#ifdef _OPENMP
            tid = omp_get_thread_num();
#endif
            auto& my_b = tl_b[static_cast<size_t>(tid)];
            std::vector<LRMinHit> tmp;
            #pragma omp for schedule(dynamic, 128)
            for (size_t i = 0; i < N; ++i) {
                const auto& mv = mins[i];
                if (mv.empty()) continue;
                tmp.clear();
                for (const auto& mh : mv) {
                    size_t sh = static_cast<size_t>(lr_shard_mix(mh.h) >> 58) & (N_SH - 1);
                    if (sh >= w0 && sh < w0 + W_SH) tmp.push_back(mh);
                }
                if (tmp.empty()) continue;
                std::sort(tmp.begin(), tmp.end(), [](const LRMinHit& a, const LRMinHit& b) {
                    if (a.h != b.h) return a.h < b.h;
                    return a.pos < b.pos;
                });
                uint32_t rk = rank_of[i];
                for (size_t k = 0; k < tmp.size(); ++k) {
                    if (k > 0 && tmp[k].h == tmp[k - 1].h) continue; // first occurrence in scan order!
                    size_t loc_s = (static_cast<size_t>(lr_shard_mix(tmp[k].h) >> 58) & (N_SH - 1)) - w0;
                    uint32_t prc = (std::min<uint32_t>(tmp[k].pos, 0x7FFFFFFFU) << 1) | static_cast<uint32_t>(tmp[k].is_rc & 1U);
                    my_b[loc_s].push_back({tmp[k].h, rk, prc});
                }
            }
        }
        std::array<std::vector<RawPost>, W_SH> wave_b;
        for (size_t ls = 0; ls < W_SH; ++ls) {
            size_t tot = 0;
            for (int t = 0; t < n_thr; ++t) tot += tl_b[static_cast<size_t>(t)][ls].size();
            wave_b[ls].reserve(tot);
            for (int t = 0; t < n_thr; ++t) {
                auto& v = tl_b[static_cast<size_t>(t)][ls];
                wave_b[ls].insert(wave_b[ls].end(), v.begin(), v.end());
                std::vector<RawPost>().swap(v);
            }
        }
        #pragma omp parallel for schedule(dynamic, 1)
        for (size_t ls = 0; ls < W_SH; ++ls) {
            auto& b = wave_b[ls];
            if (b.empty()) continue;
            std::sort(b.begin(), b.end(), [](const RawPost& a, const RawPost& c) {
                if (a.h != c.h) return a.h < c.h;
                return a.ord_rank < c.ord_rank;
            });
            size_t n_keys = 0, n_ent = 0;
            for (size_t p = 0; p < b.size(); ) {
                size_t q = p + 1;
                while (q < b.size() && b[q].h == b[p].h) ++q;
                uint32_t d = static_cast<uint32_t>(q - p);
                if (d >= 2) { ++n_keys; n_ent += std::min<uint32_t>(d, 128U); }
                p = q;
            }
            if (n_keys == 0) { std::vector<RawPost>().swap(b); continue; }
            auto& sh = inv_shards[w0 + ls];
            sh.entries.reserve(n_ent);
            size_t tcap = 16;
            while (tcap < n_keys * 2) tcap <<= 1;
            sh.table.assign(tcap, {0ULL, 0U, 0U});
            sh.mask = tcap - 1;
            for (size_t p = 0; p < b.size(); ) {
                size_t q = p + 1;
                while (q < b.size() && b[q].h == b[p].h) ++q;
                uint32_t d = static_cast<uint32_t>(q - p);
                if (d >= 2) {
                    uint64_t key = b[p].h;
                    uint32_t off = static_cast<uint32_t>(sh.entries.size());
                    uint32_t kept_c = 0;
                    if (d <= 128U) {
                        for (size_t k = p; k < q; ++k) {
                            sh.entries.push_back({order[b[k].ord_rank], b[k].pos_rc >> 1, static_cast<uint8_t>(b[k].pos_rc & 1U)});
                        }
                        kept_c = d;
                    } else {
                        for (uint32_t idx_s = 0; idx_s < d && kept_c < 128U; ++idx_s) {
                            if (static_cast<uint64_t>(idx_s) * 128ULL >= static_cast<uint64_t>(kept_c) * static_cast<uint64_t>(d)) {
                                const auto& rp = b[p + idx_s];
                                sh.entries.push_back({order[rp.ord_rank], rp.pos_rc >> 1, static_cast<uint8_t>(rp.pos_rc & 1U)});
                                ++kept_c;
                            }
                        }
                    }
                    size_t slot = static_cast<size_t>(lr_shard_mix(key)) & sh.mask;
                    while (sh.table[slot].len != 0) slot = (slot + 1) & sh.mask;
                    sh.table[slot] = {key, off, kept_c};
                }
                p = q;
            }
            std::vector<RawPost>().swap(b);
        }
    }

    // 3. Union-Find with strand parity for gene-locus clustering
    std::vector<uint32_t> uf_p(N), uf_sz(N, 1);
    std::vector<uint8_t> uf_flip(N, 0);
    std::iota(uf_p.begin(), uf_p.end(), 0);
    auto uf_find = [&](auto& self, uint32_t x) -> std::pair<uint32_t, uint8_t> {
        if (uf_p[x] == x) return {x, 0};
        auto [r, f] = self(self, uf_p[x]);
        uf_p[x] = r;
        uf_flip[x] ^= f;
        return {r, uf_flip[x]};
    };
    auto uf_union = [&](uint32_t a, uint32_t b, uint8_t rel_flip) {
        auto [ra, fa] = uf_find(uf_find, a);
        auto [rb, fb] = uf_find(uf_find, b);
        if (ra == rb) return;
        if (uf_sz[ra] < uf_sz[rb]) { std::swap(ra, rb); std::swap(fa, fb); }
        uf_p[rb] = ra;
        uf_flip[rb] = fa ^ fb ^ rel_flip;
        uf_sz[ra] += uf_sz[rb];
    };

    const bool allow_rc = (stranded_mode == 0 || stranded_mode == 3);
    struct EdgeRec { uint32_t u, v; uint8_t flip; };
    std::vector<std::vector<EdgeRec>> thread_edges;
    #pragma omp parallel
    {
        int tid = 0, nt = 1;
        #ifdef _OPENMP
        tid = omp_get_thread_num(); nt = omp_get_num_threads();
        #endif
        #pragma omp single
        thread_edges.resize(nt);

        std::unordered_map<uint32_t, uint32_t> hit_cnt;
        #pragma omp for schedule(dynamic, 32)
        for (size_t oi = 0; oi < N; ++oi) {
            uint32_t i = order[oi];
            if (mins[i].size() < 4) continue;
            hit_cnt.clear();
            size_t step = std::max<size_t>(1, mins[i].size() / 80);
            for (size_t k_i = 0; k_i < mins[i].size(); k_i += step) {
                uint64_t mh_k = mins[i][k_i].h;
                uint64_t mh_mix = lr_shard_mix(mh_k);
                auto [e_ptr, e_len] = inv_shards[static_cast<size_t>(mh_mix >> 58) & (N_SH - 1)].find(mh_k, mh_mix);
                if (e_len == 0) continue;
                for (uint32_t ei = 0; ei < e_len; ++ei) {
                    const auto& e = e_ptr[ei];
                    if (e.rid != i) ++hit_cnt[e.rid];
                }
            }
            if (hit_cnt.empty()) continue;
            std::vector<std::pair<uint32_t, uint32_t>> cands;
            for (const auto& kv : hit_cnt) if (kv.second >= 4) cands.push_back({kv.second, kv.first});
            if (cands.empty()) continue;
            std::sort(cands.begin(), cands.end(), [](const auto& a, const auto& b) {
                if (a.first != b.first) return a.first > b.first;
                return a.second < b.second;
            });
            if (cands.size() > 6) cands.resize(6);

            LRMinMap mm_i;
            mm_i.build(mins[i], static_cast<uint32_t>(seqs[i].size()), km);
            int linked = 0;
            for (const auto& [sc, j] : cands) {
                bool rc_f = false;
                auto ch = lr_chain_read_to_map(mins[j], static_cast<uint32_t>(seqs[j].size()), mm_i, km, allow_rc, rc_f);
                if (ch.size() >= 5) {
                    int32_t qlen_j = static_cast<int32_t>(seqs[j].size());
                    int32_t qspan = ch.back().q - ch.front().q + km;
                    int32_t tspan = ch.back().t - ch.front().t + km;
                    int32_t q_lo_j = rc_f ? (qlen_j - idx_hi[j]) : idx_lo[j];
                    int32_t q_hi_j = rc_f ? (qlen_j - idx_lo[j]) : idx_hi[j];
                    int32_t ql = std::max(0, ch.front().q - q_lo_j);
                    int32_t qr = std::max(0, q_hi_j - (ch.back().q + km));
                    int32_t tl = std::max(0, ch.front().t - mm_i.idx_lo);
                    int32_t tr = std::max(0, mm_i.idx_hi - (ch.back().t + km));
                    int32_t max_idx_l = std::max(q_hi_j - q_lo_j, mm_i.idx_hi - mm_i.idx_lo);
                    // Mutual >=0.75 overlap prevents both chimeric gene fusions and collapsing contained alt-start isoforms!
                    if (qspan >= 180 && tspan >= 180 &&
                        qspan >= static_cast<int32_t>(0.75 * max_idx_l) && tspan >= static_cast<int32_t>(0.75 * max_idx_l) &&
                        static_cast<int32_t>(ch.size()) * 90 >= std::min(qspan, tspan) &&
                        std::min(ql, tl) <= 150 && std::min(qr, tr) <= 150) {
                        thread_edges[tid].push_back({i, j, rc_f ? uint8_t(1) : uint8_t(0)});
                        if (++linked >= 3) break;
                    }
                }
            }
        }
    }
    for (auto& sh : inv_shards) { sh.entries.clear(); sh.entries.shrink_to_fit(); sh.table.clear(); sh.table.shrink_to_fit(); }

    std::vector<EdgeRec> all_edges;
    for (const auto& te : thread_edges) all_edges.insert(all_edges.end(), te.begin(), te.end());
    std::sort(all_edges.begin(), all_edges.end(), [](const EdgeRec& a, const EdgeRec& b) {
        if (a.u != b.u) return a.u < b.u;
        return a.v < b.v;
    });
    for (const auto& e : all_edges) uf_union(e.u, e.v, e.flip);

    std::map<uint32_t, std::vector<uint32_t>> locus_reads;
    for (uint32_t i = 0; i < N; ++i) {
        auto [r, f] = uf_find(uf_find, i);
        if (f && allow_rc) {
            seqs[i] = lr_revcomp(seqs[i]);
            read_tailed[i] = static_cast<int8_t>(-read_tailed[i]);
            read_orig[i] = static_cast<int8_t>(-read_orig[i]);
            lr_extract_minimizers(seqs[i], km, W_MIN, mins[i]);
            if (!mins[i].empty()) {
                idx_lo[i] = static_cast<int32_t>(mins[i].front().pos);
                idx_hi[i] = std::min<int32_t>(static_cast<int32_t>(seqs[i].size()), static_cast<int32_t>(mins[i].back().pos) + km);
            }
        }
        locus_reads[r].push_back(i);
    }

    std::vector<std::vector<uint32_t>> active_loci;
    for (auto& kv : locus_reads) {
        if (kv.second.size() >= 2) active_loci.push_back(std::move(kv.second));
    }
    out_n_loci = static_cast<int>(active_loci.size());
    if (active_loci.empty()) return {};

    // Splice-gap compatibility using indexed non-homopolymer bounds (immune to residual homopolymer tails!)
    auto is_splice_compat = [&](const std::vector<LRAnchor>& ch,
                                int32_t q_lo, int32_t q_hi,
                                int32_t t_lo, int32_t t_hi,
                                double eps_r) -> bool {
        if (ch.size() < 4) return false;
        int32_t qlen = std::max(1, q_hi - q_lo);
        int32_t tlen = std::max(1, t_hi - t_lo);
        int32_t qspan = ch.back().q - ch.front().q + km;
        int32_t tspan = ch.back().t - ch.front().t + km;
        int32_t min_l = std::min(qlen, tlen);
        if (qspan < static_cast<int32_t>(0.55 * min_l) || tspan < static_cast<int32_t>(0.55 * min_l)) return false;
        for (size_t k_i = 0; k_i + 1 < ch.size(); ++k_i) {
            int32_t dq = ch[k_i + 1].q - ch[k_i].q;
            int32_t dt = ch[k_i + 1].t - ch[k_i].t;
            int32_t dmax = std::max(dq, dt);
            int32_t gap_diff = std::abs(dq - dt);
            double tol = std::max(20.0, 2.5 * std::sqrt(eps_r * static_cast<double>(dmax)) + 0.10 * static_cast<double>(dmax));
            if (static_cast<double>(gap_diff) > tol) return false;
        }
        int32_t q_left = std::max(0, ch.front().q - q_lo);
        int32_t t_left = std::max(0, ch.front().t - t_lo);
        int32_t q_right = std::max(0, q_hi - (ch.back().q + km));
        int32_t t_right = std::max(0, t_hi - (ch.back().t + km));
        if (std::min(q_left, t_left) > 60 || std::min(q_right, t_right) > 60) return false;
        if (tspan < static_cast<int32_t>(0.65 * tlen)) {
            if (std::min(t_left, t_right) > 120) return false;
            if (tlen > static_cast<int32_t>(2.5 * qlen)) return false;
        }
        return true;
    };

    // 4. Solve each gene locus in parallel
    std::vector<std::vector<LRDeNovoIsoform>> locus_isos(active_loci.size());
    const double locus_gate = std::log(static_cast<double>(std::max(out_n_loci, 1)) / 0.01);

    #pragma omp parallel for schedule(dynamic, 1)
    for (size_t li = 0; li < active_loci.size(); ++li) {
        auto& rids = active_loci[li];
        std::sort(rids.begin(), rids.end(), [&](uint32_t a, uint32_t b) {
            if (seqs[a].size() != seqs[b].size()) return seqs[a].size() > seqs[b].size();
            return a < b;
        });

        struct IsoCluster {
            uint32_t rep_rid;
            LRMinMap rep_mm;
            std::vector<uint32_t> members;
        };
        std::vector<IsoCluster> clusters;
        clusters.reserve(32);
        std::unordered_map<uint64_t, std::vector<uint32_t>> ex_inv;
        std::unordered_map<uint32_t, uint32_t> cl_votes;

        for (uint32_t rid : rids) {
            int best_ci = -1;
            double best_sc = -1.0;
            std::vector<uint32_t> cand_cis;
            if (clusters.size() <= 16) {
                cand_cis.resize(clusters.size());
                std::iota(cand_cis.begin(), cand_cis.end(), 0);
            } else {
                cl_votes.clear();
                size_t step_m = std::max<size_t>(1, mins[rid].size() / 64);
                for (size_t mi = 0; mi < mins[rid].size(); mi += step_m) {
                    auto it = ex_inv.find(mins[rid][mi].h);
                    if (it == ex_inv.end()) continue;
                    for (uint32_t cid : it->second) ++cl_votes[cid];
                }
                std::vector<std::pair<uint32_t, uint32_t>> vp;
                for (const auto& kv : cl_votes) if (kv.second >= 3) vp.push_back({kv.second, kv.first});
                std::sort(vp.begin(), vp.end(), [](const auto& a, const auto& b) {
                    if (a.first != b.first) return a.first > b.first;
                    return a.second < b.second;
                });
                if (vp.size() > 16) vp.resize(16);
                for (const auto& kv : vp) cand_cis.push_back(kv.second);
            }
            for (uint32_t ci : cand_cis) {
                bool rc_dummy = false;
                auto ch = lr_chain_read_to_map(mins[rid], static_cast<uint32_t>(seqs[rid].size()), clusters[ci].rep_mm, km, false, rc_dummy);
                if (is_splice_compat(ch, idx_lo[rid], idx_hi[rid], clusters[ci].rep_mm.idx_lo, clusters[ci].rep_mm.idx_hi, e_cl)) {
                    double sc = static_cast<double>(ch.size()) / static_cast<double>(std::max<size_t>(mins[rid].size(), 1));
                    if (sc > best_sc) { best_sc = sc; best_ci = static_cast<int>(ci); }
                }
            }
            if (best_ci >= 0) {
                clusters[best_ci].members.push_back(rid);
            } else if (clusters.size() < 512) {
                uint32_t new_cid = static_cast<uint32_t>(clusters.size());
                IsoCluster nc;
                nc.rep_rid = rid;
                nc.rep_mm.build(mins[rid], static_cast<uint32_t>(seqs[rid].size()), km);
                nc.members.push_back(rid);
                for (const auto& kv : nc.rep_mm.by_h) ex_inv[kv.first].push_back(new_cid);
                clusters.push_back(std::move(nc));
            }
        }

        // Polish each candidate isoform cluster with >= 2 reads
        struct PolIso { std::string seq; double cnt; int64_t t_votes; int64_t o_votes; int64_t n_reads; std::vector<LRMinHit> m; LRMinMap mm; };
        std::vector<PolIso> polished;
        for (auto& cl : clusters) {
            if (cl.members.size() < 2) continue;
            size_t n_cand_t = std::min<size_t>(cl.members.size(), std::max<size_t>(3, std::min<size_t>(15, cl.members.size() / 4 + 1)));
            std::unordered_map<uint64_t, uint32_t> cl_m_cnt;
            size_t cnt_step = std::max<size_t>(1, cl.members.size() / 40);
            for (size_t mi = 0; mi < cl.members.size(); mi += cnt_step) {
                for (const auto& mh : mins[cl.members[mi]]) ++cl_m_cnt[mh.h];
            }
            uint32_t tmpl_rid = cl.members[0];
            double best_tsc = -1.0;
            for (size_t ci_t = 0; ci_t < n_cand_t; ++ci_t) {
                uint32_t cr = cl.members[ci_t];
                double sc = 0.0;
                for (const auto& mh : mins[cr]) {
                    auto it = cl_m_cnt.find(mh.h);
                    if (it != cl_m_cnt.end() && it->second >= 2) sc += std::log1p(static_cast<double>(it->second));
                }
                sc /= std::sqrt(static_cast<double>(std::max<size_t>(seqs[cr].size(), 100)));
                if (sc > best_tsc) { best_tsc = sc; tmpl_rid = cr; }
            }
            const std::string& tmpl_s = seqs[tmpl_rid];
            LRMinMap tmpl_mm;
            tmpl_mm.build(mins[tmpl_rid], static_cast<uint32_t>(tmpl_s.size()), km);

            ConsensusPile pile;
            pile.init(tmpl_s);
            int n_full_span = 1;
            const int32_t t_L = static_cast<int32_t>(tmpl_s.size());
            std::vector<size_t> pol_idxs;
            pol_idxs.reserve(64);
            size_t n_top = std::min<size_t>(cl.members.size(), 35);
            for (size_t mi = 0; mi < n_top; ++mi) pol_idxs.push_back(mi);
            if (cl.members.size() > 35) {
                size_t rem = cl.members.size() - 35;
                size_t step = std::max<size_t>(1, rem / 25);
                for (size_t mi = 35; mi < cl.members.size(); mi += step) pol_idxs.push_back(mi);
            }
            for (size_t mi : pol_idxs) {
                uint32_t qid = cl.members[mi];
                if (qid == tmpl_rid) continue;
                bool rc_d = false;
                auto ch = lr_chain_read_to_map(mins[qid], static_cast<uint32_t>(seqs[qid].size()), tmpl_mm, km, false, rc_d);
                if (ch.size() < 3) continue;
                if (ch.front().t <= t_L / 3 && (ch.back().t + km) >= (2 * t_L) / 3) ++n_full_span;
                const std::string& qs = seqs[qid];
                int32_t fl_l = std::min<int32_t>(std::min(ch.front().q, ch.front().t), 120);
                if (fl_l > 0) pile.add_segment_nw(qs, ch.front().q - fl_l, fl_l, tmpl_s, ch.front().t - fl_l, fl_l);
                for (size_t a = 0; a < ch.size(); ++a) {
                    pile.add_segment_nw(qs, ch[a].q, km, tmpl_s, ch[a].t, km);
                    if (a + 1 < ch.size()) {
                        int32_t q1 = ch[a].q + km, t1 = ch[a].t + km;
                        int32_t q2 = ch[a + 1].q, t2 = ch[a + 1].t;
                        if ((q2 > q1 || t2 > t1) && q2 >= q1 && t2 >= t1) {
                            pile.add_segment_nw(qs, q1, q2 - q1, tmpl_s, t1, t2 - t1);
                        }
                    }
                }
                int32_t q_rem = static_cast<int32_t>(qs.size()) - (ch.back().q + km);
                int32_t t_rem = static_cast<int32_t>(tmpl_s.size()) - (ch.back().t + km);
                int32_t fl_r = std::min<int32_t>(std::min(q_rem, t_rem), 120);
                if (fl_r > 0) pile.add_segment_nw(qs, ch.back().q + km, fl_r, tmpl_s, ch.back().t + km, fl_r);
            }
            if (n_full_span < 2) continue;
            std::string cons = pile.call_consensus();
            if (cons.size() < 150) continue;
            int64_t cl_tv = 0, cl_ov = 0;
            for (uint32_t cr : cl.members) { cl_tv += read_tailed[cr]; cl_ov += read_orig[cr]; }
            PolIso pi;
            pi.seq = std::move(cons);
            pi.cnt = static_cast<double>(cl.members.size());
            pi.t_votes = cl_tv;
            pi.o_votes = cl_ov;
            pi.n_reads = static_cast<int64_t>(cl.members.size());
            lr_extract_minimizers(pi.seq, 15, 5, pi.m);
            pi.mm.build(pi.m, static_cast<uint32_t>(pi.seq.size()), 15);
            polished.push_back(std::move(pi));
        }

        // Post-polish within-locus deduplication (explicit k_use = 15!)
        std::sort(polished.begin(), polished.end(), [](const PolIso& a, const PolIso& b) {
            double sa = static_cast<double>(a.seq.size()) * std::log1p(a.cnt);
            double sb = static_cast<double>(b.seq.size()) * std::log1p(b.cnt);
            if (sa != sb) return sa > sb;
            return a.cnt > b.cnt;
        });
        std::vector<PolIso> merged;
        for (auto& pi : polished) {
            bool dup = false;
            for (auto& ex : merged) {
                bool rc_d = false;
                auto ch = lr_chain_read_to_map(pi.m, static_cast<uint32_t>(pi.seq.size()), ex.mm, 15, false, rc_d);
                if (ch.size() >= 4) {
                    int32_t ql_p = static_cast<int32_t>(pi.seq.size()), tl_e = static_cast<int32_t>(ex.seq.size());
                    int32_t qspan = ch.back().q - ch.front().q + 15;
                    int32_t max_l = std::max(ql_p, tl_e);
                    int32_t min_l = std::min(ql_p, tl_e);
                    int32_t q_l = ch.front().q, t_l = ch.front().t;
                    int32_t q_r = ql_p - (ch.back().q + 15), t_r = tl_e - (ch.back().t + 15);
                    bool full_same = (qspan >= static_cast<int32_t>(0.85 * max_l));
                    bool trunc_sub = (ql_p <= tl_e && qspan >= static_cast<int32_t>(0.82 * min_l) &&
                                      std::min(q_l, t_l) <= 100 && std::min(q_r, t_r) <= 100 &&
                                      (pi.cnt < 0.25 * ex.cnt));
                    bool no_gap = (full_same || trunc_sub) && (static_cast<int32_t>(ch.size()) * 90 >= qspan);
                    for (size_t a = 0; no_gap && a + 1 < ch.size(); ++a) {
                        if (std::abs((ch[a + 1].q - ch[a].q) - (ch[a + 1].t - ch[a].t)) > 20) no_gap = false;
                    }
                    if (no_gap) {
                        ex.cnt += pi.cnt;
                        ex.t_votes += pi.t_votes;
                        ex.o_votes += pi.o_votes;
                        ex.n_reads += pi.n_reads;
                        if (pi.seq.size() > ex.seq.size() && pi.cnt >= 0.5 * ex.cnt) { ex.seq = pi.seq; ex.m = pi.m; ex.mm = pi.mm; }
                        dup = true; break;
                    }
                }
            }
            if (!dup) merged.push_back(std::move(pi));
        }

        double loc_tot = 0.0;
        for (const auto& m : merged) loc_tot += m.cnt;
        int iso_k = 0;
        for (const auto& m : merged) {
            if (m.cnt < 2.0) continue;
            double mu_noise = std::max(0.01, loc_tot * e_cl * e_cl * e_cl);
            if (iso_k > 0 && m.cnt <= mu_noise * 2.0) continue;
            double llr = m.cnt * std::log(m.cnt / mu_noise) - (m.cnt - mu_noise);
            double pen = std::log(std::max(static_cast<double>(m.seq.size()), 100.0)) + 0.5 * std::log(m.cnt + 1.0);
            if (iso_k == 0 && (llr - pen) <= locus_gate) continue;
            if (iso_k > 0 && (llr - pen) <= std::log(std::max(static_cast<double>(merged.size()), 2.0) / 0.01)) continue;
            ++iso_k;
            locus_isos[li].push_back({static_cast<int>(li + 1), iso_k, m.seq, m.cnt, m.t_votes, m.o_votes, m.n_reads});
        }
    }

    std::vector<LRDeNovoIsoform> raw_out;
    for (auto& v : locus_isos) for (auto& x : v) raw_out.push_back(std::move(x));
    if (raw_out.size() <= 1) return raw_out;

    // 5. Indexed O(M) cross-locus post-polish deduplication & 5'-truncation absorption (calibrated k_cl = km + derived max_anc_gap)
    std::sort(raw_out.begin(), raw_out.end(), [](const LRDeNovoIsoform& a, const LRDeNovoIsoform& b) {
        if (a.seq.size() != b.seq.size()) return a.seq.size() > b.seq.size();
        if (a.support != b.support) return a.support > b.support;
        return a.seq < b.seq;
    });
    struct GItem { LRDeNovoIsoform iso; std::vector<LRMinHit> m; LRMinMap mm; };
    std::vector<GItem> kept;
    kept.reserve(raw_out.size());
    std::unordered_map<uint64_t, std::vector<uint32_t>> g_inv;
    std::unordered_map<uint32_t, uint32_t> g_votes;
    const int k_cl = km;
    const double e_cl_gap = std::max(0.002, std::min(0.25, eps_cal));
    const int32_t max_anc_gap = std::max<int32_t>(
        150, static_cast<int32_t>(std::ceil((3.0 * std::log(1e4)) / std::pow(1.0 - e_cl_gap, static_cast<double>(k_cl)))));

    for (auto& x : raw_out) {
        std::vector<LRMinHit> xm;
        lr_extract_minimizers(x.seq, k_cl, 5, xm);
        bool absorbed = false;
        std::vector<uint32_t> cands;
        if (kept.size() <= 32) {
            cands.resize(kept.size());
            std::iota(cands.begin(), cands.end(), 0);
        } else {
            g_votes.clear();
            for (const auto& mh : xm) {
                auto it = g_inv.find(mh.h);
                if (it == g_inv.end()) continue;
                for (uint32_t gi : it->second) ++g_votes[gi];
            }
            for (const auto& kv : g_votes) if (kv.second >= 4) cands.push_back(kv.first);
            std::sort(cands.begin(), cands.end());
        }
        for (uint32_t gi : cands) {
            auto& g = kept[gi];
            bool rc_d = false;
            auto ch = lr_chain_read_to_map(xm, static_cast<uint32_t>(x.seq.size()), g.mm, k_cl, allow_rc, rc_d);
            if (ch.size() < 5) continue;
            int32_t ql = static_cast<int32_t>(x.seq.size()), tl = static_cast<int32_t>(g.iso.seq.size());
            int32_t qspan = ch.back().q - ch.front().q + k_cl;
            int32_t q_l = ch.front().q, t_l = ch.front().t;
            int32_t q_r = ql - (ch.back().q + k_cl), t_r = tl - (ch.back().t + k_cl);
            bool no_gap = (qspan >= static_cast<int32_t>(0.85 * ql) && static_cast<int32_t>(ch.size()) * 90 >= qspan && q_l <= 110 && q_r <= 110 && std::min(t_l, t_r) <= 130);
            for (size_t a = 0; no_gap && a + 1 < ch.size(); ++a) {
                int32_t dq_a = ch[a + 1].q - ch[a].q, dt_a = ch[a + 1].t - ch[a].t;
                if (std::abs(dq_a - dt_a) > 20 || std::max(dq_a, dt_a) > max_anc_gap) no_gap = false;
            }
            if (no_gap && (qspan >= static_cast<int32_t>(0.85 * tl) || x.support < 0.40 * g.iso.support)) {
                int64_t sgn = rc_d ? -1 : 1;
                g.iso.support += x.support;
                g.iso.t_votes += sgn * x.t_votes;
                g.iso.o_votes += sgn * x.o_votes;
                g.iso.n_reads += x.n_reads;
                absorbed = true;
                break;
            }
        }
        if (!absorbed) {
            uint32_t new_gi = static_cast<uint32_t>(kept.size());
            GItem gi;
            gi.iso = std::move(x);
            gi.m = std::move(xm);
            gi.mm.build(gi.m, static_cast<uint32_t>(gi.iso.seq.size()), k_cl);
            for (const auto& kv : gi.mm.by_h) {
                auto& gv = g_inv[kv.first];
                if (gv.size() < 64) gv.push_back(new_gi);
            }
            kept.push_back(std::move(gi));
        }
    }
    std::vector<LRDeNovoIsoform> out;
    out.reserve(kept.size());
    for (auto& g : kept) {
        if (allow_rc) {
            // Mirror-symmetric signal-strength strand rule (zero constants):
            // Tails orient the contig only when |t_votes| * n_reads >= o_votes^2
            // (so a single spurious 5'-T artifact read never outvotes a sense read majority,
            // while mixed-strand tailed cDNA and antisense poly(T) cDNA still orient to sense).
            int64_t n_r = std::max<int64_t>(1, g.iso.n_reads);
            int64_t at = (g.iso.t_votes < 0) ? -g.iso.t_votes : g.iso.t_votes;
            int64_t ao = (g.iso.o_votes < 0) ? -g.iso.o_votes : g.iso.o_votes;
            bool use_tails = (at > 0 && static_cast<double>(at) * static_cast<double>(n_r) >= static_cast<double>(ao) * static_cast<double>(ao));
            if (use_tails) {
                if (g.iso.t_votes < 0) g.iso.seq = lr_revcomp(g.iso.seq);
            } else if (g.iso.o_votes < 0) {
                g.iso.seq = lr_revcomp(g.iso.seq);
            } else if (g.iso.o_votes == 0) {
                std::string rc_c = lr_revcomp(g.iso.seq);
                if (rc_c < g.iso.seq) g.iso.seq = std::move(rc_c);
            }
        }
        out.push_back(std::move(g.iso));
    }
    return out;
}

}  // namespace weft
