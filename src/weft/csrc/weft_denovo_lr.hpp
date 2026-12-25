// WEFT Long-Read De Novo Isoform Engine (C++20 / OpenMP; OpenMP-free portable)
// Self-calibrating canonical open-syncmer chaining, strand-aware clustering with mutual-overlap
// anti-chimera bridging, arm-spanning ligation-chimera splitting, peak-sharpness vs. monotone
// degradation containment testing, closed-form error-calibrated Poisson support floor,
// quality-weighted consensus polishing, and cross-locus post-polish consolidation.
#pragma once

#include <algorithm>
#include <atomic>
#include <array>
#include <cmath>
#include <cstdint>
#include <cstring>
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

#include "weft_lr_layout.hpp"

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

// Error-tolerant terminal polyA (3') / polyT (5') tail trimmer
static inline void lr_trim_polya(std::string& s, std::string* q = nullptr) {
    const int n = static_cast<int>(s.size());
    if (n < 40) return;
    const bool has_q = (q && q->size() == s.size());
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
        if (a_cnt * 100 >= tail_len * 85) {
            s.resize(static_cast<size_t>(trim_hi));
            if (has_q) q->resize(static_cast<size_t>(trim_hi));
        }
    }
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
        if (t_cnt * 100 >= trim_lo * 85) {
            s.erase(0, static_cast<size_t>(trim_lo));
            if (has_q) q->erase(0, static_cast<size_t>(trim_lo));
        }
    }
}

// Canonical (w, k) minimizer extraction for Pass-0 pairwise edit-rate probe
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

// Banded Levenshtein edit distance on short inter-anchor segments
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

// Depth-free empirical per-base error & whole-molecule topology estimator on canonical sample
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
    if (out_n_pairs < 3 || tot_bp < 300.0) { out_n_pairs = 0; return 0.0; }
    if (n_topo_pairs >= 6) {
        double z_dov = (static_cast<double>(n_dovetails) - 0.5 * static_cast<double>(n_topo_pairs))
                     / (0.5 * std::sqrt(static_cast<double>(n_topo_pairs)));
        if (z_dov > -3.0) { out_n_pairs = 0; return 0.0; }
    }
    double d = std::min(0.45, tot_edits / tot_bp);
    return 0.5 * (1.0 - std::sqrt(std::max(0.0, 1.0 - 2.0 * d)));
}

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
    std::vector<std::string>&& raw_quals,
    int n_threads,
    int stranded_mode,
    int& out_km_used,
    int& out_n_loci
) {
    out_n_loci = 0;
    out_km_used = 15;
    const size_t N = raw_reads.size();
    if (N < 2) return {};

    auto resolve_lr_threads = [](int req) -> int {
        if (req > 0) return req;
        int nt = 1;
#ifdef _OPENMP
        nt = std::max(1, omp_get_max_threads());
#endif
        const char* env_omp = std::getenv("OMP_NUM_THREADS");
        if (!env_omp || !*env_omp) {
            int q_cpus = 0;
            if (FILE* f = std::fopen("/sys/fs/cgroup/cpu.max", "r")) {
                char tok[64]; long long per = 0;
                if (std::fscanf(f, "%63s %lld", tok, &per) == 2 && std::strcmp(tok, "max") != 0 && per > 0) {
                    long long q = std::atoll(tok);
                    if (q > 0) q_cpus = std::max(1, static_cast<int>(q / per));
                }
                std::fclose(f);
            } else if (FILE* fq = std::fopen("/sys/fs/cgroup/cpu/cpu.cfs_quota_us", "r")) {
                long long q = -1, per = 0;
                if (std::fscanf(fq, "%lld", &q) == 1 && q > 0) {
                    if (FILE* fp = std::fopen("/sys/fs/cgroup/cpu/cpu.cfs_period_us", "r")) {
                        if (std::fscanf(fp, "%lld", &per) == 1 && per > 0)
                            q_cpus = std::max(1, static_cast<int>(q / per));
                        std::fclose(fp);
                    }
                }
                std::fclose(fq);
            }
            if (q_cpus > 0) nt = std::min(nt, q_cpus);
        }
        return std::max(1, nt);
    };
    const int eff_threads = resolve_lr_threads(n_threads);
    const bool is_unstranded = (stranded_mode == 0 || stranded_mode == 3);
    std::vector<wl::Read> R(N);
#ifdef _OPENMP
#pragma omp parallel for schedule(dynamic, 64) num_threads(eff_threads)
#endif
    for (size_t i = 0; i < N; ++i) {
        std::string s = std::move(raw_reads[i]);
        std::string q = (i < raw_quals.size() && raw_quals[i].size() == s.size()) ? std::move(raw_quals[i]) : std::string();
        std::string* qp = q.empty() ? nullptr : &q;
        if (!is_unstranded && stranded_mode == 2) {
            s = lr_revcomp(s);
            if (qp) std::reverse(qp->begin(), qp->end());
        }
        s = lr_norm_dna(s);
        R[i].s = std::move(s);
        R[i].q = std::move(q);
        R[i].flip = 0;
        R[i].tail = 0;
    }
    std::vector<std::string>().swap(raw_reads);
    std::vector<std::string>().swap(raw_quals);

    wl::Cfg cf;
    cf.threads = eff_threads;
    cf.verbose = 0;
    cf.chim = 1;
    cf.stranded = !is_unstranded;
    int k_actual = 13;
    std::vector<wl::Iso> isos = wl::run_layout(R, cf, &k_actual);
    out_km_used = k_actual;

    std::unordered_set<int> loci_seen;
    std::vector<LRDeNovoIsoform> out;
    out.reserve(isos.size());
    std::unordered_map<int, int> loc_iso_cnt;
    for (auto& x : isos) {
        if (x.seq.size() < 100) continue;
        // Strand orientation (tail-strength rule: |vt|*n_reads >= vo^2 overrides input strand; otherwise keep input strand):
        const int64_t n_sup_tot = static_cast<int64_t>(std::max(1, x.n_own + x.n_abs));
        if (is_unstranded) {
            const int64_t avt = std::abs(static_cast<int64_t>(x.vt));
            const int64_t vo64 = static_cast<int64_t>(x.vo);
            if (avt > 0 && avt * n_sup_tot >= vo64 * vo64) {
                if (x.vt < 0) x.seq = lr_revcomp(x.seq);
            } else if (x.vo < 0) {
                x.seq = lr_revcomp(x.seq);
            } else if (x.vo == 0) {
                std::string rc = lr_revcomp(x.seq);
                if (rc < x.seq) x.seq = std::move(rc);
            }
        } else {
            if (x.vo < 0) x.seq = lr_revcomp(x.seq);
        }
        loci_seen.insert(x.locus);
        int lid = x.locus + 1;
        int iidx = ++loc_iso_cnt[lid];
        LRDeNovoIsoform o;
        o.locus_id = lid;
        o.iso_idx = iidx;
        o.seq = std::move(x.seq);
        o.support = static_cast<double>(std::max(1, x.n_own + x.n_abs));
        o.t_votes = x.vt;
        o.o_votes = x.vo;
        o.n_reads = static_cast<int64_t>(std::max(1, x.n_own + x.n_abs));
        out.push_back(std::move(o));
    }
    out_n_loci = static_cast<int>(loci_seen.size());
    std::sort(out.begin(), out.end(), [](const LRDeNovoIsoform& a, const LRDeNovoIsoform& b) {
        if (a.support != b.support) return a.support > b.support;
        if (a.seq.size() != b.seq.size()) return a.seq.size() > b.seq.size();
        return a.seq < b.seq;
    });
    return out;
}

}  // namespace weft
