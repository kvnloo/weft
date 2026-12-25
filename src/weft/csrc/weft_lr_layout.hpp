
// De novo assembly of long transcript reads on locus pseudo-genomes: every read is laid out on one linear sequence per locus,
// shared exons are polished by all molecules that carry them, and transcripts are the paths that credible molecules take. All
// error, length and noise scales are measured on the sample.
#pragma once
#include "weft_lr_aligner.hpp"
#include "weft_lr_consensus.hpp"
#include <unordered_set>
namespace wl {

struct Cfg {
    int threads = 16;
    double eps = 0.0;
    int D = 0;
    int k = 0, w = 0;
    int verbose = 0;
    string dbg;
    int mlcap = 40;
    int mlround = 20;
    int chim = 1;
    int rounds = 4;
    bool stranded = false;
};

struct Edge {
    uint32_t i, j;
    uint8_t flip;
};
struct Iso {
    int locus;
    int gid = 0;
    string seq;
    int n_own = 0, n_abs = 0, njunc = 0;
    int64_t vt = 0, vo = 0;
    double depth = 0;
    double priv = 0;
    double err = 0;
    int nobs = 0;
    bool sharp_5p = false, sharp_3p = false;
};

// colinear chain of seed hits between two reads with gap costs; returns covered bases on q and t
static bool pair_chain(vector<pair<int, int>>& h, int k, int& nsup, int& cq, int& ct, int& nisl, int& nbase, int* qlo = nullptr,
                       int* qhi = nullptr, int* tlo = nullptr, int* thi = nullptr) {
    std::sort(h.begin(), h.end());
    h.erase(std::unique(h.begin(), h.end()), h.end());
    int n = (int)h.size();
    if (n < 3) return false;
    vector<double> f(n);
    vector<int> p(n, -1);
    int b = 0;
    for (int i = 0; i < n; ++i) {
        f[i] = k;
        for (int j = i - 1; j >= 0 && j >= i - 150; --j) {
            int dq = h[i].first - h[j].first, dt = h[i].second - h[j].second;
            if (dq <= 0 || dt <= 0) continue;
            double s = f[j] + std::min(k, std::min(dq, dt)) - gapcost(std::abs(dq - dt));
            if (s > f[i]) {
                f[i] = s;
                p[i] = j;
            }
        }
        if (f[i] > f[b]) b = i;
    }
    vector<int> c;
    for (int i = b; i >= 0; i = p[i]) c.push_back(i);
    std::reverse(c.begin(), c.end());
    nsup = (int)c.size();
    cq = ct = k;
    nisl = 1;
    nbase = k;
    if (qlo) {
        *qlo = h[c[0]].first;
        *qhi = h[c.back()].first + k;
        *tlo = h[c[0]].second;
        *thi = h[c.back()].second + k;
    }
    for (size_t x = 1; x < c.size(); ++x) {
        int dq = h[c[x]].first - h[c[x - 1]].first, dt = h[c[x]].second - h[c[x - 1]].second;
        int g = std::abs(dq - dt);
        int mn = std::min(dq, dt);
        if (g == 0 && mn <= k) nbase += mn;
        else {
            ++nisl;
            nbase += std::min(k, mn);
        }
        if (mn <= 250 && g <= 20 + mn / 5) {
            cq += mn;
            ct += mn;
        } else {
            cq += std::min(k, mn);
            ct += std::min(k, mn);
        }
    }
    return true;
}

struct Locus {
    vector<uint32_t> rid;
    vector<uint8_t> flip;
};

struct Itv {
    uint32_t r;
    int lo, hi;
    uint8_t p_end_l;  // partner starts near its own 5' end (valid right-arm chimera partner)
    uint8_t p_end_r;  // partner ends near its own 3' end (valid left-arm chimera partner)
};
// a molecule is a chimera when many overlaps end and many begin at one point and (almost) none runs across it
struct ChimSplit {
    uint32_t r;
    int l_end, r_beg;
};
static vector<ChimSplit> find_chimeras(const vector<Read>& R, vector<Itv>& iv, int margin) {
    std::sort(iv.begin(), iv.end(), [](const Itv& a, const Itv& b) {
        if (a.r != b.r) return a.r < b.r;
        if (a.lo != b.lo) return a.lo < b.lo;
        return a.hi < b.hi;
    });
    vector<ChimSplit> out;
    // Empirically calibrate the non-chimeric interior spanning fraction s0 directly from the sample's own overlaps:
    // at the midpoint L/2 of every read with >= 4 overlaps, measure the fraction of overlaps spanning [L/2 - margin, L/2 + margin].
    vector<double> mid_span_fracs;
    for (size_t x = 0; x < iv.size();) {
        size_t y = x;
        while (y < iv.size() && iv[y].r == iv[x].r) ++y;
        const int n = (int)(y - x);
        const int L = (int)R[iv[x].r].s.size();
        if (n >= 4 && L >= 240) {
            int mid = L / 2, nsp = 0;
            for (size_t z = x; z < y; ++z)
                if (iv[z].lo < mid - margin && iv[z].hi > mid + margin) ++nsp;
            mid_span_fracs.push_back((double)nsp / (double)n);
        }
        x = y;
    }
    double s0 = 0.50;
    if (mid_span_fracs.size() >= 10) {
        std::sort(mid_span_fracs.begin(), mid_span_fracs.end());
        s0 = std::max(0.25, std::min(0.80, mid_span_fracs[mid_span_fracs.size() / 2]));
    }
    const double c0 = 0.02, prior = std::log(10.0);
    const double a = std::log(s0 / c0), b = std::log((1.0 - s0) / (1.0 - c0));
    for (size_t x = 0; x < iv.size();) {
        size_t y = x;
        while (y < iv.size() && iv[y].r == iv[x].r) ++y;
        const int n = (int)(y - x);
        if (n >= 6) {
            vector<int> cand;
            for (size_t z = x; z < y; ++z) cand.push_back(iv[z].hi);
            std::sort(cand.begin(), cand.end());
            cand.erase(std::unique(cand.begin(), cand.end()), cand.end());
            vector<int> lo, hi;
            lo.reserve(n);
            hi.reserve(n);
            for (size_t z = x; z < y; ++z) {
                lo.push_back(iv[z].lo);
                hi.push_back(iv[z].hi);
            }
            std::sort(lo.begin(), lo.end());
            std::sort(hi.begin(), hi.end());
            double best = 1e18;
            int bp = -1;
            const int L = (int)R[iv[x].r].s.size();
            int last = -1000;
            for (int p0 : cand) {
                if (p0 - last < 10) continue;
                last = p0;
                int p = p0 + margin / 2;
                if (p < 100 || p > L - 100) continue;  // left: hi<=p+margin ; right: lo>=p-margin
                int nl = (int)(std::upper_bound(hi.begin(), hi.end(), p + margin) - hi.begin()),
                    nr = (int)(lo.end() - std::lower_bound(lo.begin(), lo.end(), p - margin));
                int sp = n - nl - nr;
                if (sp < 0) sp = 0;
                if (std::min(nl, nr) < 3) continue;
                // Require genuinely disjoint arm-spanning overlap support on BOTH sides of the breakpoint
                // (prevents unrelated reads sharing a diverged internal repeat from splitting inside the repeat!).
                const int l_reach = p / 2;
                const int r_reach = p + (L - p) / 2;
                const int min_l_span = std::min(150, std::max(80, p / 2));
                const int min_r_span = std::min(150, std::max(80, (L - p) / 2));
                int nl_arm = 0, nr_arm = 0;
                for (size_t z = x; z < y; ++z) {
                    const int zlo = iv[z].lo, zhi = iv[z].hi, zlen = zhi - zlo;
                    if (zhi <= p + margin && zlo <= l_reach && zlen >= min_l_span && iv[z].p_end_r) ++nl_arm;
                    if (zlo >= p - margin && zhi >= r_reach && zlen >= min_r_span && iv[z].p_end_l) ++nr_arm;
                }
                int m = std::min(nl_arm, nr_arm);
                if (m < 3 || sp >= m || (sp >= 4 && sp * 10 >= m)) continue;
                double llr = sp * a + m * b + prior;
                if (llr < best) {
                    best = llr;
                    bp = p;
                }
            }
            if (best < 0) {
                // Trim unanchored junction / internal poly(A) linker cleanly between anchored left end and right start.
                int max_l = 0, min_r = L;
                for (size_t z = x; z < y; ++z) {
                    if (iv[z].hi <= bp + margin && iv[z].hi > max_l) max_l = iv[z].hi;
                    if (iv[z].lo >= bp - margin && iv[z].lo < min_r) min_r = iv[z].lo;
                }
                int l_end = (max_l >= 100 && max_l <= bp + margin) ? std::min(bp, max_l) : bp;
                int r_beg = (min_r <= L - 100 && min_r >= bp - margin) ? std::max(bp, min_r) : bp;
                if (l_end > r_beg) { int mid_b = (l_end + r_beg) / 2; l_end = mid_b; r_beg = mid_b; }
                out.push_back({iv[x].r, l_end, r_beg});
            }
        }
        x = y;
    }
    return out;
}
static vector<Locus> cluster_reads(const vector<Read>& R, const Cfg& cf, int k, int w,
                                   vector<ChimSplit>* chim = nullptr) {
    const size_t N = R.size();
    Timer tm;
    struct Ent {
        uint64_t h;
        uint32_t rid;
        uint32_t pr;
    };
    vector<vector<Seed>> sd(N);
#pragma omp parallel for schedule(dynamic, 256)
    for (size_t i = 0; i < N; ++i) { get_seeds(R[i].s, k, w, sd[i]); }
    vector<size_t> off(N + 1, 0);
    for (size_t i = 0; i < N; ++i) off[i + 1] = off[i] + sd[i].size();
    vector<Ent> E(off[N]);
#pragma omp parallel for schedule(static)
    for (size_t i = 0; i < N; ++i) {
        size_t o = off[i];
        for (auto& s : sd[i]) E[o++] = {s.h, (uint32_t)i, (s.pos << 1) | s.rev};
    }
    // bucketed parallel sort on top bits
    const int BB = 12;
    vector<size_t> cnt((1 << BB) + 1, 0);
    for (auto& e : E) ++cnt[(e.h >> (64 - BB)) + 1];
    for (int b = 0; b < (1 << BB); ++b) cnt[b + 1] += cnt[b];
    vector<Ent> F(E.size());
    {
        auto c = cnt;
        for (auto& e : E) F[c[e.h >> (64 - BB)]++] = e;
    }
    vector<Ent>().swap(E);
#pragma omp parallel for schedule(dynamic, 8)
    for (int b = 0; b < (1 << BB); ++b)
        std::sort(F.begin() + cnt[b], F.begin() + cnt[b + 1], [](const Ent& a, const Ent& c) {
            if (a.h != c.h) return a.h < c.h;
            if (a.rid != c.rid) return a.rid < c.rid;
            return a.pr < c.pr;
        });
    if (cf.verbose) fprintf(stderr, "[layout] seeds k=%d w=%d n=%zu %.1fs\n", k, w, F.size(), tm.s());
    // directory
    const int DB = std::min(26, std::max(12, (int)std::ceil(std::log2((double)F.size() + 2))));
    vector<uint64_t> dir((1ULL << DB) + 1, 0);
    for (auto& e : F) ++dir[(e.h >> (64 - DB)) + 1];
    for (size_t b = 0; b < (1ULL << DB); ++b) dir[b + 1] += dir[b];
    const int HUB = 64, TOP = chim ? 24 : 10;
    const int cmin = 3;  // candidate pre-filter only; the decision is the expected number of chance chains below
    vector<std::array<float, 4>> comp(N);
    vector<float> hrun_p(N, 0.25f);
#pragma omp parallel for schedule(static)
    for (size_t i = 0; i < N; ++i) {
        std::array<float, 4> c{0, 0, 0, 0};
        int same_lag[7] = {0, 0, 0, 0, 0, 0, 0}, tot_lag[7] = {0, 0, 0, 0, 0, 0, 0};
        const string& rs_i = R[i].s;
        const int Lr = (int)rs_i.size();
        for (int idx_p = 0; idx_p < Lr; ++idx_p) {
            int b = b2i(rs_i[idx_p]);
            if (b >= 0) {
                c[b] += 1;
                for (int lag = 1; lag <= 6 && idx_p >= lag; ++lag) {
                    int bp = b2i(rs_i[idx_p - lag]);
                    if (bp >= 0) {
                        ++tot_lag[lag];
                        if (b == bp) ++same_lag[lag];
                    }
                }
            }
        }
        float t = c[0] + c[1] + c[2] + c[3];
        for (int b = 0; b < 4; ++b) c[b] /= std::max(1.f, t);
        comp[i] = c;
        // Period 1..6 autocorrelation: homopolymer and short-tandem-repeat reads have elevated chance-match rates.
        float p_same = 0.25f;
        for (int lag = 1; lag <= 6; ++lag) {
            if (tot_lag[lag] > 0) p_same = std::max(p_same, (float)same_lag[lag] / (float)tot_lag[lag]);
        }
        hrun_p[i] = p_same;
    }
    const double lpair = 2 * std::log((double)N) - std::log(2.0) - std::log(0.01);
    // Expected chance colinear islands given base composition AND Markov-1 homopolymer correlation; accept below 0.01
    auto pair_ok = [&](size_t i, size_t j, int m, int B) {
        double p = 0, q = 0;
        for (int b = 0; b < 4; ++b) {
            p += (double)comp[i][b] * comp[j][b];
            q += (double)comp[i][b] * comp[j][3 - b];
        }
        double p_run = std::min(0.95, std::sqrt((double)hrun_p[i] * (double)hrun_p[j]));
        double peff = std::max(std::max(p, q), p_run);
        return lpair + m * std::log(std::max(1.0, (double)sd[i].size() * sd[j].size() * w)) - 2 * std::lgamma(m + 1.0) +
                   B * std::log(std::min(0.99, peff)) <
               0;
    };
    vector<vector<Edge>> TE(cf.threads);
    vector<vector<Itv>> TI(cf.threads);
    std::atomic<size_t> nolink{0};
#pragma omp parallel num_threads(cf.threads)
    {
        int tid = omp_get_thread_num();
        vector<uint32_t> cs(N, 0), co(N, 0);
        vector<uint32_t> touched;
        auto& out = TE[tid];
#pragma omp for schedule(dynamic, 64)
        for (size_t i = 0; i < N; ++i) {
            touched.clear();
            uint64_t last = ~0ULL;
            auto range = [&](uint64_t h) -> pair<const Ent*, const Ent*> {
                size_t b = h >> (64 - DB);
                const Ent* a = F.data() + dir[b];
                const Ent* e = F.data() + dir[b + 1];
                a = std::lower_bound(a, e, h, [](const Ent& x, uint64_t v) { return x.h < v; });
                const Ent* z = std::upper_bound(a, e, h, [](uint64_t v, const Ent& x) { return v < x.h; });
                return {a, z};
            };
            // In the main clustering pass (!chim), R is sorted longest first, so any j with
            // R[j].s.size() * 3 > R[i].s.size() * 5 cannot satisfy ct >= 0.60 * Lj (since ct <= Li).
            // Skip length-ineligible partners before counting toward HUB so deep longer isoforms never starve shorter ones.
            uint32_t rmin = 0;
            if (!chim) {
                size_t lo_b = 0, hi_b = i;
                const size_t lim5 = R[i].s.size() * 5;
                while (lo_b < hi_b) {
                    size_t mid = lo_b + (hi_b - lo_b) / 2;
                    if (R[mid].s.size() * 3 > lim5) lo_b = mid + 1;
                    else hi_b = mid;
                }
                rmin = static_cast<uint32_t>(lo_b);
            }
            vector<pair<const Ent*, const Ent*>> rg(sd[i].size());
            for (size_t x = 0; x < sd[i].size(); ++x) {
                auto& s = sd[i][x];
                auto r = range(s.h);
                rg[x] = r;
                (void)last;
                int c = 0;
                uint32_t pj = ~0u;
                const Ent* e0 = (!chim && rmin > 0)
                    ? std::lower_bound(r.first, r.second, rmin, [](const Ent& a, uint32_t v) { return a.rid < v; })
                    : r.first;
                for (const Ent* e = e0; e < r.second && c < HUB; ++e) {
                    if (e->rid >= i) break;
                    if (e->rid == pj) continue;
                    pj = e->rid;
                    ++c;
                    if (cf.stranded && ((e->pr & 1) != s.rev)) continue;
                    if (!cs[e->rid] && !co[e->rid]) touched.push_back(e->rid);
                    if ((e->pr & 1) == s.rev) ++cs[e->rid];
                    else ++co[e->rid];
                }
            }
            vector<std::tuple<uint32_t, uint32_t, uint8_t>> cd;
            for (uint32_t j : touched) {
                uint32_t a = cs[j], b = cf.stranded ? 0u : co[j];
                uint32_t m = std::max(a, b);
                if ((int)m >= cmin) {
                    uint8_t fl = (uint8_t)(b > a);
                    // In unstranded mode, never link reads whose detected poly(A)/poly(T) tail orientations disagree!
                    bool tail_ok = cf.stranded || R[i].tail == 0 || R[j].tail == 0 ||
                                   ((fl ? -R[i].tail : R[i].tail) == R[j].tail);
                    if (tail_ok) cd.push_back({m, j, fl});
                }
                cs[j] = co[j] = 0;
            }
            if (cd.empty()) {
                ++nolink;
                continue;
            }
            auto cmp = [](const auto& a, const auto& b) {
                if (std::get<0>(a) != std::get<0>(b)) return std::get<0>(a) > std::get<0>(b);
                return std::get<1>(a) < std::get<1>(b);
            };
            if ((int)cd.size() > TOP) {
                std::nth_element(cd.begin(), cd.begin() + TOP, cd.end(), cmp);
                std::sort(cd.begin(), cd.begin() + TOP, cmp);
                if (!chim) {
                    // Keep up to TOP additional nearest-length candidates after the top-vote TOP:
                    // only inspected if all top-vote candidates fail the 60% mutual-overlap check (e.g. a deep
                    // alternative-first-exon isoform whose shared tail votes go to a longer parent).
                    const int Li_cur = (int)R[i].s.size();
                    auto cmp_len = [&](const auto& a, const auto& b) {
                        int da = std::abs((int)R[std::get<1>(a)].s.size() - Li_cur);
                        int db = std::abs((int)R[std::get<1>(b)].s.size() - Li_cur);
                        if (da != db) return da < db;
                        return cmp(a, b);
                    };
                    const int extra = std::min<int>((int)cd.size() - TOP, TOP);
                    if ((int)cd.size() > TOP + extra) {
                        std::nth_element(cd.begin() + TOP, cd.begin() + TOP + extra, cd.end(), cmp_len);
                        cd.resize(TOP + extra);
                    }
                    std::sort(cd.begin() + TOP, cd.end(), cmp_len);
                } else {
                    cd.resize(TOP);
                }
            } else {
                std::sort(cd.begin(), cd.end(), cmp);
            }
            int linked = 0;
            bool saw_divergent_fork = false;
            const int Li = (int)R[i].s.size();
            vector<pair<int, int>> h;
            for (size_t ci = 0; ci < cd.size(); ++ci) {
                if ((int)ci == TOP && !chim && (linked > 0 || !saw_divergent_fork)) break;
                auto& c = cd[ci];
                uint32_t j = std::get<1>(c);
                uint8_t fl = std::get<2>(c);
                h.clear();
                const int Lj = (int)R[j].s.size();
                (void)Lj;
                for (size_t x = 0; x < sd[i].size(); ++x) {
                    auto& s = sd[i][x];
                    int u = 0;
                    for (const Ent *e =
                             std::lower_bound(rg[x].first, rg[x].second, j, [](const Ent& a, uint32_t v) { return a.rid < v; });
                         e < rg[x].second && e->rid == j && u < 8; ++e, ++u) {
                        bool op = (e->pr & 1) != s.rev;
                        if (op != (bool)fl) continue;
                        int tp = (int)(e->pr >> 1);
                        int qp = fl ? (Li - (int)s.pos - k) : (int)s.pos;
                        h.push_back({qp, tp});
                    }
                }
                int ns = 0, cq = 0, ct = 0, mi = 0, mb = 0;
                int qlo = 0, qhi = 0, tlo = 0, thi = 0;
                if (!pair_chain(h, k, ns, cq, ct, mi, mb, &qlo, &qhi, &tlo, &thi)) continue;
                if (ns < cmin || !pair_ok(i, j, mi, mb)) continue;
                if (ns < cq / (double)w * std::pow(1 - cf.eps, 2.0 * k) * std::pow(0.9, 0.5 * k)) continue;
                if (chim) {
                    // Record whether the partner molecule actually starts/ends near its own ends (true chimera arm vs splice fork).
                    const int term_tol = std::max(120, 2 * (int)(20 + 200 * cf.eps));
                    uint8_t i_starts = (qlo <= term_tol) ? 1 : 0;
                    uint8_t i_ends   = (Li - qhi <= term_tol) ? 1 : 0;
                    uint8_t j_starts = (tlo <= term_tol) ? 1 : 0;
                    uint8_t j_ends   = (Lj - thi <= term_tol) ? 1 : 0;
                    TI[tid].push_back({j, tlo, thi, i_starts, i_ends});
                    if (fl) TI[tid].push_back({(uint32_t)i, Li - qhi, Li - qlo, j_ends, j_starts});
                    else    TI[tid].push_back({(uint32_t)i, qlo, qhi, j_starts, j_ends});
                }
                if (linked >= 3) continue;
                // Anti-chimera bridging theorem: for any two-gene chimera C = A + B, min(ov(A,C), ov(B,C)) <= 0.5*|C|.
                // Requiring mutual overlap >= 60% of both reads (ct >= 0.60*Lj, cq >= 0.60*Li) blocks any single unsplit
                // two-molecule chimera from bridging two genes while chaining truncated reads via intermediate neighbors.
                const bool left_fork  = (std::min(qlo, tlo) > 120);
                const bool right_fork = (std::min(Li - qhi, Lj - thi) > 120);
                // Trigger the nearest-length fallback only when read i shares a genuine alignment with a longer
                // isoform j that diverges at an exon boundary (left_fork || right_fork), not for noisy fragments.
                const int fork_len = std::max(std::min(qlo, tlo), std::min(Li - qhi, Lj - thi));
                if (cq * 5 >= Li * 3 && ct * 5 < Lj * 3 && fork_len >= 180) saw_divergent_fork = true;
                if (cq * 5 < Li * 3 || ct * 5 < Lj * 3) continue;
                const int min_span_i = std::min(180, (Li * 3) / 4);
                const int min_span_j = std::min(180, (Lj * 3) / 4);
                if (cq < min_span_i || ct < min_span_j) continue;
                if (left_fork && right_fork && mb * 20 < 9 * std::min(Li, Lj)) continue;
                if ((left_fork || right_fork) && cq < 250) continue;
                out.push_back({(uint32_t)i, j, fl});
                ++linked;
                if (linked >= 3 && !chim) break;
            }
            if (!linked) ++nolink;
        }
    }
    if (chim) {
        vector<Itv> iv;
        for (auto& v : TI) iv.insert(iv.end(), v.begin(), v.end());
        *chim = find_chimeras(R, iv, (int)(20 + 200 * cf.eps));
        if (cf.verbose)
            fprintf(stderr, "[layout] overlaps=%zu chimeric molecules=%zu %.1fs\n", iv.size() / 2, chim->size(), tm.s());
        return {};
    }
    vector<Edge> ed;
    for (auto& v : TE) ed.insert(ed.end(), v.begin(), v.end());
    std::sort(ed.begin(), ed.end(), [](const Edge& a, const Edge& b) {
        if (a.i != b.i) return a.i < b.i;
        return a.j < b.j;
    });
    vector<uint32_t> up(N), sz(N, 1);
    vector<uint8_t> uf(N, 0);
    std::iota(up.begin(), up.end(), 0u);
    auto find = [&](uint32_t x) -> pair<uint32_t, uint8_t> {
        uint32_t r = x;
        uint8_t f = 0;
        while (up[r] != r) {
            f ^= uf[r];
            r = up[r];
        }
        uint32_t y = x;
        uint8_t fy = f;
        while (up[y] != r && y != r) {
            uint32_t nx = up[y];
            uint8_t o = uf[y];
            up[y] = r;
            uf[y] = fy;
            fy ^= o;
            y = nx;
        }
        return {r, f};
    };
    size_t conf = 0;
    for (auto& e : ed) {
        auto a = find(e.i), b = find(e.j);
        if (a.first == b.first) {
            if ((a.second ^ b.second) != e.flip) ++conf;
            continue;
        }
        uint32_t ra = a.first, rb = b.first;
        if (ra > rb) std::swap(ra, rb);
        up[rb] = ra;
        uf[rb] = a.second ^ b.second ^ e.flip;
        sz[ra] += sz[rb];
    }
    std::map<uint32_t, Locus> lm;
    for (uint32_t i = 0; i < N; ++i) {
        auto r = find(i);
        auto& l = lm[r.first];
        l.rid.push_back(i);
        l.flip.push_back(r.second);
    }
    vector<Locus> L;
    size_t single = 0;
    for (auto& x : lm) {
        if (x.second.rid.size() >= 2) L.push_back(std::move(x.second));
        else ++single;
    }
    std::stable_sort(L.begin(), L.end(), [](const Locus& a, const Locus& b) { return a.rid.size() > b.rid.size(); });
    if (cf.verbose)
        fprintf(stderr, "[layout] cmin=%d edges=%zu parity conflicts=%zu loci>=2: %zu singletons=%zu largest=%zu %.1fs\n", cmin,
                ed.size(), conf, L.size(), single, L.empty() ? 0 : L[0].rid.size(), tm.s());
    return L;
}

struct RP {
    uint32_t id;
    vector<pair<int, int>> x;
    int nm, ncol;
    int ql;
    int q0, q1;
    int8_t vt = 0, vo = 0;
};  // x: aligned blocks on the pseudo-genome
struct Pile {
    vector<std::array<float, 5>> c;
    vector<float> span;
    std::unordered_map<int, vector<pair<string, float>>> ins;
    void init(int n) {
        c.assign(n, {0, 0, 0, 0, 0});
        span.assign(n + 1, 0);
        ins.clear();
    }
    void add(const string& q, const Aln& a) {
        int qi = a.q0, ti = a.t0;
        bool prev = false;  // prev: previous column of S was aligned contiguously
        string pend;
        for (auto& o : a.c) {
            if (o.op == OM) {
                for (int z = 0; z < o.len; ++z) {
                    int b = b2i(q[qi + z]);
                    if (prev) {
                        span[ti + z] += 1;
                        if (!pend.empty()) { ins[ti + z].push_back({pend, 1.f}); }
                    }
                    pend.clear();
                    if (b >= 0) c[ti + z][b] += 1;
                    prev = true;
                }
                qi += o.len;
                ti += o.len;
            } else if (o.op == OD) {
                for (int z = 0; z < o.len; ++z) {
                    if (prev) {
                        span[ti + z] += 1;
                        if (!pend.empty()) ins[ti + z].push_back({pend, 1.f});
                    }
                    pend.clear();
                    c[ti + z][4] += 1;
                    prev = true;
                }
                ti += o.len;
            } else if (o.op == OI) {
                if (prev) pend += q.substr(qi, o.len);
                qi += o.len;
            } else if (o.op == ON) {
                ti += o.len;
                prev = false;
                pend.clear();
            } else {
                qi += o.len;
                prev = false;
                pend.clear();
            }
        }
    }
    // MAP consensus under sub/ins/del error rates
    string call(const string& S, double es, double ei, double ed, vector<int>* mp = nullptr) const {
        if (mp) mp->assign(S.size() + 1, 0);
        const double lb = std::log((1 - es - ed) / std::max(ei * 0.5, 1e-6)), ld = std::log((1 - ei) / std::max(ed, 1e-6));
        string o;
        o.reserve(S.size() + S.size() / 20);
        for (int p = 0; p < (int)S.size(); ++p) {
            auto it = ins.find(p);
            if (it != ins.end()) {
                float ni = 0;
                std::map<int, float> bl;
                for (auto& x : it->second) {
                    ni += x.second;
                    bl[(int)x.first.size()] += x.second;
                }
                float none = span[p] - ni;
                if (ni * lb > none * ld) {
                    int L = 0;
                    float w = -1;
                    for (auto& x : bl)
                        if (x.second > w) {
                            w = x.second;
                            L = x.first;
                        }
                    string z;
                    for (int y = 0; y < L; ++y) {
                        float cb[4] = {0, 0, 0, 0};
                        for (auto& x : it->second)
                            if ((int)x.first.size() == L) {
                                int b = b2i(x.first[y]);
                                if (b >= 0) cb[b] += x.second;
                            }
                        int bb = 0;
                        for (int b = 1; b < 4; ++b)
                            if (cb[b] > cb[bb]) bb = b;
                        z.push_back(I2B[bb]);
                    }
                    o += z;
                }
            }
            if (mp) (*mp)[p] = (int)o.size();
            const auto& x = c[p];
            int bb = 0;
            for (int b = 1; b < 4; ++b)
                if (x[b] > x[bb]) bb = b;
            float nb = x[0] + x[1] + x[2] + x[3];
            if (nb + x[4] <= 0) {
                o.push_back(S[p]);
                continue;
            }
            if (nb * lb >= x[4] * ld) {
                int sb = b2i(S[p]);
                if (sb >= 0 && x[sb] >= x[bb]) bb = sb;
                o.push_back(I2B[bb]);
            }
        }
        if (mp) (*mp)[S.size()] = (int)o.size();
        return o;
    }
};

struct LState {
    string S;
    vector<float> E;
    vector<RP> P;
    int64_t vt = 0, vo = 0;
    int li = 0;
};
// ---- error-calibrated Poisson floor for structural events (blocks, skips, open ends, paths) ----
// Strictly non-decreasing in event support n and non-increasing in locus depth N by elementary algebra:
// single-read events (n < 2) are never credible in multi-read loci, and deep noisy loci require support
// above the 4-sigma Poisson upper tail of sequencing-error noise (p_art = clamp(0.25 * eps^2, 0.002, 0.02)).
struct Growth {
    double eps_err = 0.05;
    double error_floor_n(double N) const {
        const double p_art = std::min(0.02, std::max(0.002, 0.25 * eps_err * eps_err));
        const double mu = std::max(0.0, N) * p_art;
        return (N < 10.0) ? 2.0 : std::max(3.0, mu + 4.0 * std::sqrt(mu) + 1.0);
    }
    double preal(double n, double N) const {
        if (n < 2.0) return (N < 2.0) ? 1.0 : 0.0;
        return (n >= error_floor_n(N)) ? 1.0 : 0.0;
    }
};

static void coverage(const LState& L, vector<int>& cov) {
    cov.assign(L.S.size() + 1, 0);
    for (auto& p : L.P)
        for (auto& x : p.x) {
            ++cov[x.first];
            --cov[x.second];
        }
    for (size_t i = 1; i < cov.size(); ++i) cov[i] += cov[i - 1];
}
struct Run {
    int a, b, n;
    double N;
};
static void delete_runs(LState& L, const vector<pair<int, int>>& del, int Dj) {
    if (del.empty()) return;
    const int SL = (int)L.S.size();
    const bool hasE = (int)L.E.size() == SL;
    vector<char> kill(SL + 1, 0);
    for (auto& d : del)
        for (int p = d.first; p < d.second; ++p) kill[p] = 1;
    vector<int> mp(SL + 1);
    string S;
    S.reserve(SL);
    vector<float> E;
    E.reserve(SL);
    for (int p = 0; p < SL; ++p) {
        mp[p] = (int)S.size();
        if (!kill[p]) {
            S.push_back(L.S[p]);
            if (hasE) E.push_back(L.E[p]);
        }
    }
    L.E.swap(E);
    mp[SL] = (int)S.size();
    vector<RP> P2;
    for (auto& p : L.P) {
        vector<pair<int, int>> x;
        for (auto& g : p.x) {
            int a = mp[g.first], b = mp[g.second];
            if (b <= a) continue;
            if (!x.empty() && a - x.back().second < Dj) x.back().second = b;
            else x.push_back({a, b});
        }
        p.x.swap(x);
        if (!p.x.empty()) P2.push_back(std::move(p));
    }
    L.P.swap(P2);
    L.S.swap(S);
}
struct JMap {
    std::unordered_map<int, int> md, ma;
};
static JMap jcenters(const LState& L, int tol) {
    JMap J;  // density-peak clustering of skip ends: every end climbs to the local mode of a triangular-kernel density
    for (int w = 0; w < 2; ++w) {
        std::map<int, int> c;
        for (auto& p : L.P)
            for (size_t i = 0; i + 1 < p.x.size(); ++i) ++c[w ? p.x[i + 1].first : p.x[i].second];
        vector<pair<int, int>> v(c.begin(), c.end());
        const int m = (int)v.size();
        vector<double> f(m, 0);
        for (int i = 0; i < m; ++i) {
            for (int j = i; j >= 0 && v[i].first - v[j].first <= tol; --j)
                f[i] += v[j].second * (1.0 - (double)(v[i].first - v[j].first) / (tol + 1));
            for (int j = i + 1; j < m && v[j].first - v[i].first <= tol; ++j)
                f[i] += v[j].second * (1.0 - (double)(v[j].first - v[i].first) / (tol + 1));
        }
        vector<int> up(m);
        for (int i = 0; i < m; ++i) {
            int b = i;
            for (int j = i - 1; j >= 0 && v[i].first - v[j].first <= tol; --j)
                if (f[j] > f[b]) b = j;
            for (int j = i + 1; j < m && v[j].first - v[i].first <= tol; ++j)
                if (f[j] > f[b]) b = j;
            up[i] = b;
        }
        auto& M = w ? J.ma : J.md;
        for (int i = 0; i < m; ++i) {
            int r = i;
            while (up[r] != r) r = up[r];
            M[v[i].first] = v[r].first;
        }
    }
    return J;
}
struct Atom {
    int a, b, inc, skp;
};  // interval of S between consecutive skip boundaries; reads that contain / jump over it
struct SkipEv {
    int d, a, n, thr;
};  // skip event; reads that take it / run straight through it
struct Struct {
    JMap J;
    vector<Atom> at;
    vector<SkipEv> ev;
};
static void structure(const LState& L, int tol, Struct& Z) {
    Z = Struct();
    Z.J = jcenters(L, tol);
    const int SL = (int)L.S.size();
    std::map<pair<int, int>, int> c;
    std::set<int> B;
    B.insert(0);
    B.insert(SL);
    for (auto& p : L.P)
        for (size_t i = 0; i + 1 < p.x.size(); ++i) {
            int d = Z.J.md[p.x[i].second], a = Z.J.ma[p.x[i + 1].first];
            if (a > d) {
                ++c[{d, a}];
                B.insert(d);
                B.insert(a);
            }
        }
    if (c.empty()) return;
    vector<int> bv(B.begin(), B.end());
    for (size_t i = 0; i + 1 < bv.size(); ++i) Z.at.push_back({bv[i], bv[i + 1], 0, 0});
    for (auto& x : c) Z.ev.push_back({x.first.first, x.first.second, x.second, 0});
    for (auto& p : L.P) {
        const int s = p.x.front().first, e = p.x.back().second;
        size_t k = (size_t)(std::upper_bound(bv.begin(), bv.end(), s) - bv.begin());
        if (k) --k;
        size_t g = 0;
        for (; k < Z.at.size() && Z.at[k].a < e; ++k) {
            Atom& t = Z.at[k];
            const int lo = std::max(s, t.a), hi = std::min(e, t.b);
            if ((hi - lo) * 2 < t.b - t.a) continue;
            while (g < p.x.size() && p.x[g].second <= t.a) ++g;
            int cv = 0;
            for (size_t h = g; h < p.x.size() && p.x[h].first < t.b; ++h)
                cv += std::min(t.b, p.x[h].second) - std::max(t.a, p.x[h].first);
            if (cv * 2 >= hi - lo) ++t.inc;
            else ++t.skp;
        }
        for (auto& x : p.x) {
            auto it = std::lower_bound(Z.ev.begin(), Z.ev.end(), x.first, [](const SkipEv& v, int q) { return v.d < q; });
            for (; it != Z.ev.end() && it->d < x.second; ++it)
                if (it->a <= x.second && it->d >= x.first) ++it->thr;
        }
    }
}
// weakly covered stretches at the outer ends of the pseudo-genome or next to nothing (private read ends)
static void end_runs(const LState& L, vector<Run>& out) {
    vector<int> cov;
    coverage(L, cov);
    const int SL = (int)L.S.size();
    vector<int> st(SL + 1, 0);
    out.clear();
    std::set<int> lb, rb;
    for (auto& p : L.P) {
        lb.insert(p.x.front().first);
        rb.insert(p.x.back().second);
    }
    // a run of constant low coverage that begins where a read starts, or ends where a read stops
    int p = 0;
    while (p < SL) {
        int c = cov[p], q = p;
        while (q < SL && cov[q] == c) ++q;
        if (c > 0) {
            double N = std::max(p ? cov[p - 1] : 0, q < SL ? cov[q] : 0);
            bool e = lb.count(p) || rb.count(q);
            if (e && N >= 2 * c) out.push_back({p, q, c, N});
        }
        p = q;
    }
}

struct Calib {
    QModel qm;
    Growth blk, skp, end;
    double es = 0, ei = 0, ed = 0;
    double t = 0.5;
};  // everything the sample teaches about its own noise
static inline bool credible(const Growth& r, int n, double N, double t) { return n > 0 && r.preal(n, N) >= t; }

// remove unsupported blocks, close unsupported skips, snap jittered skips to the credible event they belong to. returns number of
// changes
struct PruneStat {
    size_t blocks = 0, skips = 0, ends = 0;
};
static PruneStat prune(LState& L, const Cfg&, int D, const Calib& cal) {
    const Growth &ri = cal.blk, &rs = cal.skp, &re = cal.end;
    PruneStat ps;
    const int tol = std::max(2, D / 3);
    Struct Z;
    structure(L, tol, Z);
    vector<Run> rn;
    end_runs(L, rn);
    vector<pair<int, int>> del, keep;
    std::set<pair<int, int>> close;
    for (auto& t : Z.at)
        if (t.skp > 0 && t.inc < t.skp && !credible(ri, t.inc, t.inc + t.skp, cal.t)) {
            del.push_back({t.a, t.b});
            ++ps.blocks;
        }
    for (auto& v : Z.ev) {
        if (v.thr >= v.n && !credible(rs, v.n, v.n + v.thr, cal.t)) {
            close.insert({v.d, v.a});
            ++ps.skips;
        } else keep.push_back({v.d, v.a});
    }
    if (!Z.ev.empty())
        for (auto& p : L.P) {
            vector<pair<int, int>> x;
            for (auto& g : p.x) {
                if (x.empty()) {
                    x.push_back(g);
                    continue;
                }
                int d0 = x.back().second, a0 = g.first;
                pair<int, int> c{Z.J.md[d0], Z.J.ma[a0]};
                int bd = 1 << 30;
                pair<int, int> bk{-1, -1};
                auto it = std::lower_bound(keep.begin(), keep.end(), std::make_pair(d0 - D, 0));
                for (; it != keep.end() && it->first <= d0 + D; ++it) {
                    if (std::abs(it->second - a0) > D) continue;
                    int q = std::abs(it->first - d0) + std::abs(it->second - a0);
                    if (*it == c) q = -1;
                    if (q < bd) {
                        bd = q;
                        bk = *it;
                    }
                }
                if (bk.first < 0) {
                    if (close.count(c)) x.back().second = g.second;
                    else x.push_back(g);
                } else {
                    int nd = std::max(x.back().first + 1, bk.first), na = std::min(g.second - 1, bk.second);
                    if (na <= nd) {
                        x.back().second = g.second;
                        continue;
                    }
                    x.back().second = nd;
                    x.push_back({na, g.second});
                }
            }
            p.x.swap(x);
        }
    for (auto& r : rn)
        if (r.b - r.a >= D && !credible(re, r.n, r.N, cal.t)) {
            del.push_back({r.a, r.b});
            ++ps.ends;
        }
    delete_runs(L, del, D);
    return ps;
}

struct Builder {
    const vector<Read>& R;
    const Locus& L;
    const int li;
    const Cfg& cf;
    const double eps;
    const int D, DE;
    const Calib& cal;
    LState& O;
    std::array<double, 8>& st;
    int n;
    vector<string> rs, qs;
    vector<int> ord;
    vector<char> placed;
    PG pg;
    Ctx cx;
    double th;
    bool par = false;
    Builder(const vector<Read>& R_, const Locus& L_, int li_, const Cfg& cf_, double eps_, int D_, const Calib& c, LState& O_,
            std::array<double, 8>& st_)
        : R(R_), L(L_), li(li_), cf(cf_), eps(eps_), D(D_), DE(D_ + D_ / 2), cal(c), O(O_), st(st_) {
        n = (int)L.rid.size();
        rs.resize(n);
        qs.resize(n);
        for (int i = 0; i < n; ++i) {
            rs[i] = L.flip[i] ? revcomp(R[L.rid[i]].s) : R[L.rid[i]].s;
            qs[i] = R[L.rid[i]].q;
            if (L.flip[i]) std::reverse(qs[i].begin(), qs[i].end());
        }
        th = 0.25 +
             eps;  // half-way between two reads of one sequence (2 eps) and unrelated sequence under banded alignment (one half)
        placed.assign(n, 0);
        ord.resize(n);
        std::iota(ord.begin(), ord.end(), 0);
        // centrality order: reads whose k-mers recur most in the locus first
        std::unordered_map<uint64_t, int> kc;
        vector<vector<Seed>> sd(n);
        for (int i = 0; i < n; ++i) {
            get_seeds(rs[i], 13, 3, sd[i]);
            for (auto& x : sd[i]) ++kc[x.h];
        }
        vector<double> cen(n, 0);
        for (int i = 0; i < n; ++i)
            for (auto& x : sd[i]) cen[i] += std::log((double)std::min(kc[x.h], 50));
        std::stable_sort(ord.begin(), ord.end(), [&](int a, int b) { return cen[a] > cen[b]; });
    }
    int kfor(double sl) const {
        int k = (int)std::ceil(std::log(100.0 * std::max(sl, 1000.0)) / std::log(4.0 * (1.0 - eps)));
        return std::max(9, std::min(15, k));
    }
    void reindex() {
        pg.k = kfor((double)pg.S.size());
        pg.index();
    }
    struct Nov {
        int t;
        int kind;
        string s;
        int n;
    };  // kind: -1 left end, 0 internal, +1 right end
    bool similar(const string& a, const string& b) {
        const string& lo = a.size() >= b.size() ? a : b;
        const string& sh = a.size() >= b.size() ? b : a;
        PG q;
        q.S = lo;
        q.k = kfor((double)lo.size());
        q.index();
        Aln x;
        align_read(sh, q, D, th, cx, x);
        if (!x.ok) return false;
        int al = 0;
        for (auto& o : x.c)
            if (o.op == OM) al += o.len;
        return al * 5 >= (int)sh.size() * 3;
    }
    // align read i; returns false if it does not belong; novel segments are appended to `nov`
    template <class F>
    void batch(int lo, int hi, F&& f) {
        if (!par || hi - lo < 8) {
            for (int x = lo; x < hi; ++x) f(x, cx);
            return;
        }
#pragma omp parallel
        {
            Ctx c;
#pragma omp for schedule(dynamic, 4)
            for (int x = lo; x < hi; ++x) f(x, c);
        }
    }
    bool place(int i, Aln& a, vector<Nov>* nov) { return place(i, a, nov, cx); }
    bool place(int i, Aln& a, vector<Nov>* nov, Ctx& cx) {
        const string& q = rs[i];
        align_read(q, pg, D, th, cx, a);
        placed[i] = 0;
        if (!a.ok) return false;
        int al = 0;
        for (auto& o : a.c)
            if (o.op == OM) al += o.len;
        if (al * 2 < (int)q.size() && al < 200) return false;
        placed[i] = 1;
        if (!nov) return true;
        if (a.q0 >= DE) nov->push_back({a.t0, -1, q.substr(0, (size_t)a.q0), 1});
        int qi = a.q0, ti = a.t0;
        for (auto& o : a.c) {
            if (o.op == OV) nov->push_back({ti, 0, q.substr((size_t)qi, (size_t)o.len), 1});
            if (o.op == OM) {
                qi += o.len;
                ti += o.len;
            } else if (o.op == OI || o.op == OV) qi += o.len;
            else ti += o.len;
        }
        if ((int)q.size() - a.q1 >= DE) nov->push_back({a.t1, 1, q.substr((size_t)a.q1), 1});
        return true;
    }
    void add_cov(const Aln& a, vector<int>& df) const {
        int ti = a.t0, sg = ti;
        for (auto& o : a.c) {
            if (o.op == ON) {
                ++df[sg];
                --df[ti];
                ti += o.len;
                sg = ti;
            } else if (o.op == OM || o.op == OD) ti += o.len;
        }
        ++df[sg];
        --df[ti];
    }
    // insert segments (sorted by position); pending positions are shifted along
    void insert(vector<Nov>& ins, vector<Nov>& pend) {
        if (ins.empty()) return;
        std::stable_sort(ins.begin(), ins.end(), [](const Nov& a, const Nov& b) { return a.t < b.t; });
        string T;
        int c = 0;
        vector<pair<int, int>> sh;
        int acc = 0;
        for (auto& x : ins) {
            T.append(pg.S, (size_t)c, (size_t)(x.t - c));
            T += x.s;
            c = x.t;
            acc += (int)x.s.size();
            sh.push_back({x.t, acc});
        }
        T.append(pg.S, (size_t)c, string::npos);
        for (auto& p : pend) {
            int a = 0;
            for (auto& z : sh)
                if (z.first <= p.t) a = z.second;
            p.t += a;
        }
        pg.S.swap(T);
        reindex();
    }
    // majority consensus of the first `upto` reads (depth capped)
    void consensus(int upto, vector<Nov>* pend = nullptr) {
        Pile pl;
        pl.init((int)pg.S.size());
        vector<int> used(pg.S.size() + 1, 0);
        const int cap = cf.mlcap;
        vector<Aln> al(upto);
        batch(0, upto, [&](int x, Ctx& c) {
            int i = ord[x];
            if (placed[i] || !x) align_read(rs[i], pg, D, th, c, al[x]);
        });
        for (int x = 0; x < upto; ++x) {
            int i = ord[x];
            Aln& a = al[x];
            if (!a.ok) continue;
            int ti = a.t0;
            double u = 0, l = 0;
            for (auto& o : a.c) {
                if (o.op == OM || o.op == OD) {
                    for (int z = 0; z < o.len; z += 8) {
                        u += used[ti + z];
                        l += 1;
                    }
                    ti += o.len;
                } else if (o.op == ON) ti += o.len;
            }
            if (l > 0 && u / l > cap) continue;
            ti = a.t0;
            for (auto& o : a.c) {
                if (o.op == OM || o.op == OD) {
                    for (int z = 0; z < o.len; ++z) ++used[ti + z];
                    ti += o.len;
                } else if (o.op == ON) ti += o.len;
            }
            pl.add(rs[i], a);
        }
        vector<int> mp;
        pg.S = pl.call(pg.S, cal.es, cal.ei, cal.ed, &mp);
        if (pend)
            for (auto& z : *pend) z.t = mp[z.t];
        reindex();
    }
    void polish(QModel::Counts* qc, bool final) {
        MLPolish mp;
        mp.em = &cal.qm;
        mp.w = D;  // every gap shorter than a structural one fits the band
        vector<int> used(pg.S.size() + 1, 0);
        vector<Aln> al(n);
        batch(0, n, [&](int x, Ctx& c) {
            int i = ord[x];
            if (placed[i]) align_read(rs[i], pg, D, th, c, al[x]);
        });
        mp.par = par;
        for (int x = 0; x < n; ++x) {
            int i = ord[x];
            Aln& a = al[x];
            if (!a.ok) continue;
            int qi = a.q0, ti = a.t0, q00 = qi;
            MLSeg sg;
            auto open = [&]() {
                sg = MLSeg();
                sg.t0 = ti;
                q00 = qi;
                sg.q = rs[i].data() + qi;
                sg.qual = qs[i].empty() ? nullptr : qs[i].data() + qi;
                sg.ctr.assign(1, 0);
            };
            open();
            auto close = [&]() {
                sg.n = ti - sg.t0;
                sg.m = qi - q00;
                if (sg.n >= 20) {
                    double u = 0;
                    for (int p = sg.t0; p < ti; ++p) u += used[p];
                    if (u / sg.n < cf.mlcap) {
                        for (int p = sg.t0; p < ti; ++p) ++used[p];
                        sg.ctr[0] = 0;
                        sg.ctr.back() = sg.m;
                        mp.sg.push_back(sg);
                    }
                }
            };
            for (auto& o : a.c) {
                if (o.op == OM) {
                    for (int z = 0; z < o.len; ++z) {
                        ++qi;
                        ++ti;
                        sg.ctr.push_back(qi - q00);
                    }
                } else if (o.op == OI) {
                    qi += o.len;
                    sg.ctr.back() = qi - q00 - o.len / 2;
                } else if (o.op == OD) {
                    for (int z = 0; z < o.len; ++z) {
                        ++ti;
                        sg.ctr.push_back(qi - q00);
                    }
                } else {
                    close();
                    if (o.op == ON) ti += o.len;
                    else qi += o.len;
                    open();
                }
            }
            close();
        }
        mp.run(pg.S, cf.mlround);
        st[6] += mp.nedit;
        st[7] += mp.nround;
        if (qc) mp.count(pg.S, 8, *qc);
        if (final) mp.posterior_error(pg.S, O.E);
        reindex();
    }
    void align_final() {
        O.P.clear();
        int64_t nm = 0, nc = 0;
        vector<Aln> al(n);
        batch(0, n, [&](int i, Ctx& c) { align_read(rs[i], pg, D, th, c, al[i]); });
        for (int i = 0; i < n; ++i) {
            Aln& a = al[i];
            placed[i] = 0;
            if (!a.ok) continue;
            RP p;
            p.id = L.rid[i];
            int sgn = L.flip[i] ? -1 : 1;
            p.vt = static_cast<int8_t>(sgn * R[L.rid[i]].tail);
            p.vo = static_cast<int8_t>(sgn * (R[L.rid[i]].flip ? -1 : 1));
            p.nm = a.nm;
            p.ncol = a.ncol;
            p.ql = (int)rs[i].size();
            p.q0 = a.q0;
            p.q1 = a.q1;
            int ti = a.t0, seg = ti, al = 0;
            for (auto& o : a.c) {
                if (o.op == ON) {
                    if (ti > seg) p.x.push_back({seg, ti});
                    ti += o.len;
                    seg = ti;
                } else if (o.op == OM || o.op == OD) {
                    ti += o.len;
                    al += o.len;
                }
            }
            if (ti > seg) p.x.push_back({seg, ti});
            nm += a.nm;
            nc += a.ncol;
            if (al * 2 < p.ql || p.x.empty()) continue;
            placed[i] = 1;
            O.P.push_back(std::move(p));
        }
        O.S = pg.S;
        nmT = nm;
        ncT = nc;
    }
    int64_t nmT = 0, ncT = 0;
    // P(m | same sequence, mu expected consensus errors) against P(m | copies diverged by an unknown 0..25%)
    static bool same_sequence(int m, double mu, int col) {
        mu = std::max(mu, 0.01);
        const double l0 = m * std::log(mu) - mu - std::lgamma(m + 1.0);
        const double Y = 0.25 * col;
        double s = 0;
        const int G = 200;
        for (int g = 0; g < G; ++g) {
            double y = mu + (g + 0.5) / G * Y;
            s += std::exp(m * std::log(y) - y - std::lgamma(m + 1.0));
        }
        return l0 >= std::log(s / G + 1e-300);
    }
    // two near-identical stretches of S that no molecule carries together are one exon laid out twice: keep the better covered
    // copy
    int dedup() {
        const string& S = pg.S;
        const int SL = (int)S.size();
        if (SL < 2 * DE) return 0;
        vector<int> cov;
        coverage(O, cov);
        const int k = std::max(11, pg.k);
        PG q;
        q.S = S;
        q.k = k;
        q.index();
        vector<pair<int, int>> hit;
        uint64_t mk = (1ULL << (2 * k)) - 1, f = 0;
        int v = 0;
        for (int i = 0; i < SL; ++i) {
            int b = b2i(S[i]);
            if (b < 0) {
                v = 0;
                f = 0;
                continue;
            }
            f = ((f << 2) | b) & mk;
            if (++v < k) continue;
            int p = i - k + 1;
            int t = q.nxt[p], c = 0;
            while (t >= 0 && c < 8) {
                hit.push_back({t - p, p});
                t = q.nxt[t];
                ++c;
            }
        }
        if (hit.empty()) return 0;
        std::sort(hit.begin(), hit.end());
        struct Seg {
            int a, b, la;
            int n;
        };
        vector<Seg> sg;  // group hits on nearly equal diagonals
        vector<char> used(hit.size(), 0);
        const int dw = std::max(3, D / 3);
        for (size_t i = 0; i < hit.size(); ++i) {
            if (used[i]) continue;
            int lo = hit[i].second, hi = lo + k, dg = hit[i].first, cnt = 1, dl = dg;
            used[i] = 1;
            bool grow = true;
            while (grow) {
                grow = false;
                for (size_t j = i + 1; j < hit.size() && hit[j].first <= dg + dw; ++j) {
                    if (used[j]) continue;
                    int p = hit[j].second;
                    if (p >= lo - 60 && p <= hi + 60) {
                        used[j] = 1;
                        lo = std::min(lo, p);
                        hi = std::max(hi, p + k);
                        ++cnt;
                        dl = hit[j].first;
                        grow = true;
                    }
                }
            }
            (void)dl;
            if (hi - lo >= DE && dg >= (hi - lo) / 2) sg.push_back({lo, lo + dg, hi - lo, cnt});
        }
        if (sg.empty()) return 0;
        std::sort(sg.begin(), sg.end(), [](const Seg& x, const Seg& y) {
            if (x.la != y.la) return x.la > y.la;
            if (x.a != y.a) return x.a < y.a;
            return x.b < y.b;
        });
        vector<pair<int, int>> del;
        vector<char> dead(SL, 0);
        int nd = 0;
        for (auto& g : sg) {
            int lb = std::min(g.la, SL - g.b);
            if (lb < DE) continue;
            bool sk = false;
            for (int p = g.a; p < g.a + g.la && !sk; p += 5)
                if (dead[p]) sk = true;
            for (int p = g.b; p < g.b + lb && !sk; p += 5)
                if (dead[p]) sk = true;
            if (sk) continue;
            int band = std::max(12, lb / 10);
            cx.d1.ext(S.data(), g.a, g.la, S.data(), g.b, std::min(SL - g.b, g.la + band), 1, band, 80);
            int bi = 0, bs = 0;
            for (int r = 1; r < cx.d1.rows; ++r)
                if (cx.d1.ri[r] > bs) {
                    bs = cx.d1.ri[r];
                    bi = r;
                }
            if (bi < DE) continue;
            int bj = cx.d1.rj[bi];
            cx.r1.clear();
            cx.d1.tb(bi, bj, cx.r1);
            int mt = 0, col = 0;
            {
                int i = bi, j = bj;
                for (auto& o : cx.r1) {
                    if (o.op == OM) {
                        for (int z = 0; z < o.len; ++z) {
                            --i;
                            --j;
                            mt += S[g.a + i] == S[g.b + j];
                        }
                        col += o.len;
                    } else {
                        col += o.len;
                        if (o.op == OI) i -= o.len;
                        else j -= o.len;
                    }
                }
            }
            double id = (double)mt / std::max(1, col);
            double ca = 0, cb = 0;
            for (int p = g.a; p < g.a + bi; ++p) ca += cov[p];
            for (int p = g.b; p < g.b + bj; ++p) cb += cov[p];
            ca /= bi;
            cb /= bj;
            double mu = 0;
            for (int p = g.a; p < g.a + bi; ++p) mu += O.E[p];
            for (int p = g.b; p < g.b + bj; ++p) mu += O.E[p];
            if (!same_sequence(col - mt, mu, col) ||
                2 * std::log((double)SL) - std::log(2.0) - mt * std::log(4.0) > std::log(0.01))
                continue;
            (void)id;
            int both = 0, na = 0, nb = 0;
            for (auto& p : O.P) {
                int ia = 0, ib = 0;
                for (auto& x : p.x) {
                    ia += std::max(0, std::min(x.second, g.a + bi) - std::max(x.first, g.a));
                    ib += std::max(0, std::min(x.second, g.b + bj) - std::max(x.first, g.b));
                }
                bool A = ia * 2 >= bi, B = ib * 2 >= bj;
                both += A && B;
                na += A;
                nb += B;
            }
            if (both >= 3 && 8 * both >= std::max(na, nb)) continue;
            // dropping a copy must leave every molecule that used it colinear with the other one: it may not use anything laid
            // out between the two
            const int ma_ = g.a + bi / 2, mb_ = g.b + bj / 2;
            auto blocked = [&](bool dropb) {
                for (auto& p : O.P) {
                    int u = 0;
                    const int lo = dropb ? g.b : g.a, hi = dropb ? g.b + bj : g.a + bi;
                    for (auto& x : p.x) u += std::max(0, std::min(x.second, hi) - std::max(x.first, lo));
                    if (u * 2 < hi - lo) continue;
                    int w = 0;
                    for (auto& x : p.x) w += std::max(0, std::min(x.second, g.b) - std::max(x.first, g.a + bi));
                    if (w >= D) return true;
                }
                return false;
            };
            (void)ma_;
            (void)mb_;
            bool dropb = ca >= cb;
            if (blocked(dropb)) {
                dropb = !dropb;
                if (blocked(dropb)) continue;
            }
            pair<int, int> z = dropb ? std::make_pair(g.b, g.b + bj) : std::make_pair(g.a, g.a + bi);
            for (int p = z.first; p < z.second; ++p) dead[p] = 1;
            ++nd;
        }
        if (!nd) return 0;
        string T;
        for (int p = 0; p < SL; ++p)
            if (!dead[p]) T.push_back(S[p]);
        pg.S.swap(T);
        reindex();
        return nd;
    }
    void run(QModel::Counts* qc) {
        Aln a;
        pg.S = rs[ord[0]];
        reindex();
        placed[ord[0]] = 1;
        int a1 = 0, a2 = 0;
        vector<Nov> pend;
        vector<int> df(pg.S.size() + 1, 0);
        // progressive doubling: a segment enters the pseudo-genome once two molecules agree on it; a molecule that fits nowhere
        // founds a new component at the end
        for (int m = 1; m < n;) {
            int e = std::min(n, m * 2);
            vector<Nov> nov;
            vector<int> cv;
            vector<int> todo;
            for (int x = m; x < e; ++x) todo.push_back(x);
            vector<vector<Nov>> nv(e - m);
            vector<Aln> al(e - m);
            while (!todo.empty()) {
                batch(0, (int)todo.size(), [&](int z, Ctx& c) {
                    int x = todo[z];
                    Aln b;
                    nv[x - m].clear();
                    al[x - m] = Aln();
                    if (place(ord[x], b, &nv[x - m], c)) al[x - m] = std::move(b);
                });
                vector<int> left;
                for (int x : todo)
                    if (!al[x - m].ok) left.push_back(x);
                if (left.empty()) break;
                // Batch unplaced components once > 12 components form (prevents O(M^2) reindex blowup on giant repeat blobs!)
                int take = (ncomp >= 12) ? std::min<int>((int)left.size(), std::max(4, (int)left.size() / 4)) : 1;
                for (int ti = 0; ti < take; ++ti) {
                    int x0 = left[ti];
                    pg.S += rs[ord[x0]];
                    placed[ord[x0]] = 1;
                    ++ncomp;
                }
                reindex();
                left.erase(left.begin(), left.begin() + take);
                todo.swap(left);
            }
            cv.assign(pg.S.size() + 1, 0);
            for (int x = 0; x < e - m; ++x) {
                if (al[x].ok) add_cov(al[x], cv);
                for (auto& z : nv[x]) nov.push_back(std::move(z));
            }
            for (size_t p = 1; p < cv.size(); ++p) cv[p] += cv[p - 1];
            {
                const int bsz = std::max(1, D);
                std::unordered_map<uint64_t, vector<int>> pidx;
                std::unordered_map<uint64_t, vector<int>> pshort;
                auto sketch8 = [](const string& s, vector<uint32_t>& out) {
                    out.clear();
                    const int sl = (int)s.size();
                    if (sl < 8) return;
                    const int npos = sl - 7;
                    const int step = std::max(1, npos / 16);
                    for (int pos = 0; pos < npos && (int)out.size() < 16; pos += step) {
                        uint32_t km = 0;
                        bool ok = true;
                        for (int j = 0; j < 8; ++j) {
                            int b = b2i(s[pos + j]);
                            if (b < 0) { ok = false; break; }
                            km = (km << 2) | (uint32_t)b;
                        }
                        if (ok) out.push_back(km);
                    }
                };
                vector<uint32_t> sk;
                sk.reserve(16);
                auto index_pend = [&](int pi) {
                    const auto& p = pend[pi];
                    uint64_t bk = ((uint64_t)(p.kind & 3) << 40) | ((uint64_t)(uint32_t)(p.t / bsz) << 16);
                    if (p.s.size() < 20) {
                        auto& v = pshort[bk];
                        if (v.size() < 32) v.push_back(pi);
                    } else {
                        sketch8(p.s, sk);
                        for (uint32_t km : sk) {
                            auto& v = pidx[bk | (uint64_t)km];
                            if (v.size() < 32) v.push_back(pi);
                        }
                    }
                };
                for (int pi = 0; pi < (int)pend.size(); ++pi) index_pend(pi);
                vector<pair<int, int>> cands;
                std::unordered_map<int, int> chits;
                for (auto& z : nov) {
                    bool hit = false;
                    int b0 = z.t / bsz;
                    chits.clear();
                    if (z.s.size() < 20) {
                        for (int db = -1; db <= 1; ++db) {
                            uint64_t bk = ((uint64_t)(z.kind & 3) << 40) | ((uint64_t)(uint32_t)(b0 + db) << 16);
                            auto it = pshort.find(bk);
                            if (it != pshort.end()) {
                                for (int pi : it->second) ++chits[pi];
                            }
                        }
                    } else {
                        sketch8(z.s, sk);
                        for (int db = -1; db <= 1; ++db) {
                            uint64_t bk = ((uint64_t)(z.kind & 3) << 40) | ((uint64_t)(uint32_t)(b0 + db) << 16);
                            for (uint32_t km : sk) {
                                auto it = pidx.find(bk | (uint64_t)km);
                                if (it != pidx.end()) {
                                    for (int pi : it->second) ++chits[pi];
                                }
                            }
                        }
                    }
                    cands.clear();
                    cands.reserve(chits.size());
                    for (auto& kv : chits) cands.push_back({kv.second, kv.first});
                    std::sort(cands.begin(), cands.end(), [](const pair<int, int>& a, const pair<int, int>& b) {
                        if (a.first != b.first) return a.first > b.first;
                        return a.second < b.second;
                    });
                    const int max_chk = std::min<int>((int)cands.size(), 8);
                    for (int ci = 0; ci < max_chk; ++ci) {
                        auto& p = pend[cands[ci].second];
                        if (p.kind == z.kind && std::abs(p.t - z.t) <= D && similar(p.s, z.s)) {
                            if (z.s.size() > p.s.size()) {
                                p.s = z.s;
                                p.t = z.t;
                                index_pend(cands[ci].second);
                            }
                            ++p.n;
                            hit = true;
                            break;
                        }
                    }
                    if (!hit) {
                        int ni = (int)pend.size();
                        pend.push_back(z);
                        index_pend(ni);
                    }
                }
            }
            vector<Nov> ins, rest;
            for (auto& p : pend) {
                double N =
                    std::max(p.t > 0 ? cv[p.t - 1] : 0, p.t < (int)cv.size() ? cv[p.t] : 0) * (double)e / std::max(1, e - m);
                if (p.n >= 2 && credible(cal.blk, p.n, N, cal.t)) ins.push_back(p);
                else rest.push_back(p);
            }
            pend.swap(rest);
            a1 += (int)ins.size();
            insert(ins, pend);
            consensus(e, &pend);
            m = e;
        }
        // one-off segments are judged last, against the finished consensus
        {
            vector<int> cv(pg.S.size() + 1, 0);
            vector<char> has(n, 0);
            {
                vector<Aln> al(n);
                batch(0, n, [&](int x, Ctx& c) {
                    vector<Nov> z;
                    Aln b;
                    if (place(ord[x], b, &z, c)) al[x] = std::move(b);
                    has[x] = !z.empty() || !al[x].ok;
                });
                for (int x = 0; x < n; ++x)
                    if (al[x].ok) add_cov(al[x], cv);
            }
            for (size_t p = 1; p < cv.size(); ++p) cv[p] += cv[p - 1];
            vector<int> cvm = cv;
            for (int x = 0; x < n; ++x) {
                if (!has[x]) continue;
                vector<Nov> nov, none;
                if (!place(ord[x], a, &nov) || nov.empty()) continue;
                vector<Nov> ins;
                for (auto& z : nov) {
                    double N = std::max(z.t > 0 ? cvm[z.t - 1] : 0, z.t < (int)cvm.size() ? cvm[z.t] : 0);
                    if (credible(cal.blk, 1, std::max(1.0, N), cal.t)) ins.push_back(z);
                }
                if (ins.empty()) continue;
                a2 += (int)ins.size();
                std::stable_sort(ins.begin(), ins.end(), [](const Nov& p, const Nov& q) { return p.t < q.t; });
                vector<int> c2;
                int c = 0;
                for (auto& z : ins) {
                    c2.insert(c2.end(), cvm.begin() + c, cvm.begin() + z.t);
                    c2.insert(c2.end(), z.s.size(), 1);
                    c = z.t;
                }
                c2.insert(c2.end(), cvm.begin() + c, cvm.end());
                insert(ins, none);
                cvm.swap(c2);
            }
        }
        for (int z = 0; z < 3; ++z) {
            string s0 = pg.S;
            consensus(n);
            if (pg.S == s0) break;
        }
        polish(qc, true);
        if (qc) {
            align_final();
            return;
        }
        for (int r = 0; r < cf.rounds; ++r) {
            align_final();
            const size_t s0 = pg.S.size();
            PruneStat ps = prune(O, cf, D, cal);
            pg.S = O.S;
            bool ch = pg.S.size() != s0;
            if (ch) {
                reindex();
                align_final();
            }
            int nd = dedup();
            ndup += nd;
            if (!ch && !nd) break;
            polish(nullptr, true);
            (void)ps;
        }
        align_final();
        if (O.E.size() != O.S.size()) O.E.assign(O.S.size(), (float)eps);
        int un = 0;
        for (int i = 0; i < n; ++i)
            if (!placed[i]) ++un;
        st[0] += a1;
        st[1] += a2;
        st[2] += un;
        st[3] += pg.S.size();
        st[4] += nmT;
        st[5] += ncT;
        for (int i = 0; i < n; ++i) {
            int sgn = L.flip[i] ? -1 : 1;
            O.vt += sgn * R[L.rid[i]].tail;
            O.vo += sgn * (R[L.rid[i]].flip ? -1 : 1);
        }
    }
    int ndup = 0, ncomp = 0;
};

// ---- molecules with the same chain of long skips form a path; fragments of a longer path are absorbed by it
struct Path {
    vector<pair<int, int>> k;
    int s = 0, e = 0;
    vector<int> r;
    int nabs = 0;
    int into = -1;
    int nobs = 0;
    bool merged_into_r = false;
};
static void group_paths(const LState& L, int D, const Calib& cal, vector<Path>& g) {
    const int tol = std::max(2, D / 3), DE = D + D / 2;
    auto& P = L.P;
    const int n = (int)P.size();
    g.clear();
    if (!n) return;
    JMap J = jcenters(L, tol);
    auto& md = J.md;
    auto& ma = J.ma;
    std::map<vector<pair<int, int>>, vector<int>> gm;
    for (int i = 0; i < n; ++i) {
        vector<pair<int, int>> k;
        for (size_t z = 0; z + 1 < P[i].x.size(); ++z) k.push_back({md[P[i].x[z].second], ma[P[i].x[z + 1].first]});
        gm[k].push_back(i);
    }
    auto Ps = [&](int i) { return P[i].x.front().first; };
    auto Pe = [&](int i) { return P[i].x.back().second; };
    const int end_tol = std::max(80, 5 * D);
    for (auto& x : gm) {
        // Cluster reads within EVERY splice-chain class (both unspliced and spliced) by compatible (5', 3') endpoints
        // so overlapping convergent/readthrough transcripts and sharp contained alt-TSS/alt-polyA isoforms remain distinct
        // until tested against smooth flanking degradation below.
        auto v = x.second;
        std::sort(v.begin(), v.end(), [&](int a, int b) {
            int la = Pe(a) - Ps(a), lb = Pe(b) - Ps(b);
            if (la != lb) return la > lb;
            if (Ps(a) != Ps(b)) return Ps(a) < Ps(b);
            return a < b;
        });
        vector<pair<int, int>> rep;
        vector<Path> loc_u;
        for (int i : v) {
            int s_i = Ps(i), e_i = Pe(i);
            int hit = -1;
            int bdist = 1 << 30;
            for (size_t u = 0; u < loc_u.size(); ++u) {
                int ds = std::abs(s_i - rep[u].first), de = std::abs(e_i - rep[u].second);
                if (ds <= end_tol && de <= end_tol && ds + de < bdist) {
                    bdist = ds + de;
                    hit = (int)u;
                }
            }
            if (hit >= 0) {
                loc_u[hit].s = std::min(loc_u[hit].s, s_i);
                loc_u[hit].e = std::max(loc_u[hit].e, e_i);
                loc_u[hit].r.push_back(i);
            } else {
                Path z;
                z.k = x.first;
                z.s = s_i;
                z.e = e_i;
                z.r = {i};
                loc_u.push_back(std::move(z));
                rep.push_back({s_i, e_i});
            }
        }
        for (auto& z : loc_u) g.push_back(std::move(z));
    }
    const int ng = (int)g.size();
    vector<int> go(ng);
    std::iota(go.begin(), go.end(), 0);
    auto plen = [&](const Path& x) {
        int l = x.e - x.s;
        for (auto& j : x.k) l -= j.second - j.first;
        return l;
    };
    vector<int> gl(ng);
    for (int i = 0; i < ng; ++i) gl[i] = plen(g[i]);
    std::sort(go.begin(), go.end(), [&](int a, int b) {
        if (g[a].k.size() != g[b].k.size()) return g[a].k.size() < g[b].k.size();
        if (gl[a] != gl[b]) return gl[a] < gl[b];
        return a < b;
    });
    std::map<pair<int, int>, vector<pair<int, int>>> byj;
    for (int i = 0; i < ng; ++i)
        for (size_t x = 0; x < g[i].k.size(); ++x) byj[g[i].k[x]].push_back({i, (int)x});
    const int sl = DE;
    auto size = [&](int i) { return (int)g[i].r.size() + g[i].nabs; };
    vector<int> med_s(ng, 0), med_e(ng, 0);
    std::map<vector<pair<int, int>>, vector<pair<int, int>>> chain_ends;
    std::map<vector<pair<int, int>>, vector<int>> same_chain_idx;
    for (int i = 0; i < ng; ++i) {
        same_chain_idx[g[i].k].push_back(i);
        auto& ce = chain_ends[g[i].k];
        if (!g[i].r.empty()) {
            vector<int> vs, ve;
            vs.reserve(g[i].r.size());
            ve.reserve(g[i].r.size());
            for (int ri : g[i].r) {
                vs.push_back(Ps(ri));
                ve.push_back(Pe(ri));
                ce.push_back({Ps(ri), Pe(ri)});
            }
            std::nth_element(vs.begin(), vs.begin() + vs.size() / 2, vs.end());
            std::nth_element(ve.begin(), ve.begin() + ve.size() / 2, ve.end());
            med_s[i] = vs[vs.size() / 2];
            med_e[i] = ve[ve.size() / 2];
        } else {
            med_s[i] = g[i].s;
            med_e[i] = g[i].e;
        }
    }
    const int delta_pk = std::max(25, 2 * D);
    auto binom_g2_upper = [](int k, int n_tot, double p0) -> double {
        if (k <= 0 || n_tot <= 0 || p0 <= 0.0 || p0 >= 1.0) return 0.0;
        double ph = (double)k / (double)n_tot;
        if (ph <= p0) return 0.0;
        double llr = (double)k * std::log(ph / p0);
        if (k < n_tot) llr += (double)(n_tot - k) * std::log((1.0 - ph) / (1.0 - p0));
        return 2.0 * llr;
    };
    auto is_sharp_internal_bdy = [&](const vector<pair<int, int>>& pool_ends, int B, int dom_lo, int dom_hi, int gi_idx, bool is_5p, int z_lo, int z_hi, int n_tests) -> bool {
        if (B < dom_lo + 3 * delta_pk || B > dom_hi - 3 * delta_pk) return false;
        const int own_n = (int)g[gi_idx].r.size();
        if (own_n < 3) return false;
        int own_in = 0;
        for (int ri : g[gi_idx].r) {
            int pos = is_5p ? Ps(ri) : Pe(ri);
            if (std::abs(pos - B) <= delta_pk) ++own_in;
        }
        if (own_in * 10 < own_n * 7) return false;
        const int fl_lo = std::max(dom_lo + delta_pk, B - 5 * delta_pk);
        const int fl_hi = B - delta_pk;
        const int fr_lo = B + delta_pk;
        const int fr_hi = std::min(dom_hi - delta_pk, B + 5 * delta_pk);
        const int w_pk = 2 * delta_pk;
        const int w_l = std::max(0, fl_hi - fl_lo);
        const int w_r = std::max(0, fr_hi - fr_lo);
        if (w_l + w_r < 2 * delta_pk) return false;
        int kp = 0, kl = 0, kr = 0;
        for (const auto& ep : pool_ends) {
            if (ep.first < z_lo || ep.second > z_hi) continue;
            int pos = is_5p ? ep.first : ep.second;
            if (pos >= B - delta_pk && pos <= B + delta_pk) ++kp;
            else if (pos >= fl_lo && pos < fl_hi) ++kl;
            else if (pos > fr_lo && pos <= fr_hi) ++kr;
        }
        if (kp < 3) return false;
        const double p_all = (double)w_pk / (double)(w_pk + w_l + w_r);
        const double thr = 2.0 * (std::log((double)std::max(1, n_tests) / 0.01) + 3.0);
        if (binom_g2_upper(kp, kp + kl + kr, p_all) < thr) return false;
        const int k_up = is_5p ? kl : kr;
        const int w_up = is_5p ? w_l : w_r;
        if (w_up >= delta_pk) {
            const double p_up = (double)w_pk / (double)(w_pk + w_up);
            if (binom_g2_upper(kp, kp + k_up, p_up) < thr) return false;
        }
        return true;
    };
    for (int gi : go) {
        Path& x = g[gi];
        int best = -1;
        auto better = [&](int h) {
            if (best < 0) return true;
            if (size(h) != size(best)) return size(h) > size(best);
            return gl[h] > gl[best];
        };
        // Step 1: Test same-chain containment (works uniformly for both unspliced and spliced paths).
        // If x exhibits a statistically sharp internal 5'/3' boundary against any longer same-chain parent,
        // mark sharp_alt = true so neither that parent nor any unrelated spliced isoform in the gene absorbs x.
        const auto& sc_list = same_chain_idx[x.k];
        const auto& pool_ends = chain_ends[x.k];
        const int n_sc_bins = std::max(1, (int)sc_list.size());
        bool sharp_alt = false;
        for (int h : sc_list) {
            if (h == gi || g[h].into >= 0) continue;
            const Path& z = g[h];
            if (z.r.size() < 2 && x.r.size() >= 2) continue;
            const bool contained = ((z.e - z.s) > (x.e - x.s) && x.s >= z.s - end_tol && x.e <= z.e + end_tol);
            // Only contained paths may be absorbed; non-contained staggered isoforms stay distinct.
            if (!contained) continue;
            const bool int_5p = (med_s[gi] > med_s[h] + end_tol);
            const bool int_3p = (med_e[gi] < med_e[h] - end_tol);
            bool keep_distinct = false;
            if (int_5p || int_3p) {
                keep_distinct = (!int_5p || is_sharp_internal_bdy(pool_ends, med_s[gi], med_s[h], med_e[h], gi, true, z.s - end_tol, z.e + end_tol, n_sc_bins))
                             && (!int_3p || is_sharp_internal_bdy(pool_ends, med_e[gi], med_s[h], med_e[h], gi, false, z.s - end_tol, z.e + end_tol, n_sc_bins));
            }
            if (keep_distinct) {
                sharp_alt = true;
            } else {
                if (better(h)) best = h;
            }
        }
        if (sharp_alt) best = -1;
        // Step 2: Cross-chain absorption (only when x is NOT a proven sharp alternative start/end isoform).
        if (!sharp_alt) {
            if (!x.k.empty()) {
                auto it = byj.find(x.k[0]);
                for (auto& y : it->second) {
                    int h = y.first;
                    if (h == gi || g[h].into >= 0) continue;
                    Path& z = g[h];
                    if (z.k.size() <= x.k.size()) continue;
                    // Credible-join guard: a 1-read chimera/extension can NEVER absorb and erase a multi-read true isoform!
                    if (z.r.size() < 2 && x.r.size() >= 2) continue;
                    if (z.r.size() < x.r.size() && !credible(cal.skp, (int)z.r.size(), (double)(z.r.size() + x.r.size()), cal.t)) continue;
                    int p = y.second;
                    if (p + x.k.size() > z.k.size()) continue;
                    if (!std::equal(x.k.begin(), x.k.end(), z.k.begin() + p)) continue;
                    if (p > 0 && x.s < z.k[p - 1].second - sl) continue;
                    if (p + x.k.size() < z.k.size() && x.e > z.k[p + x.k.size()].first + sl) continue;
                    if (better(h)) best = h;
                }
            } else {
                for (int h = 0; h < ng; ++h) {
                    if (h == gi || g[h].into >= 0 || g[h].k.empty()) continue;
                    Path& z = g[h];
                    if (z.r.size() < 2 && x.r.size() >= 2) continue;
                    for (size_t p = 0; p <= z.k.size(); ++p) {
                        int es_ = p ? z.k[p - 1].second : z.s, ee = p < z.k.size() ? z.k[p].first : z.e;
                        int lo = p ? es_ - sl : -1000000000, hi = p < z.k.size() ? ee + sl : 1000000000;
                        if (x.s >= lo && x.e <= hi && std::min(x.e, ee) - std::max(x.s, es_) >= (x.e - x.s) / 2) {
                            if (better(h)) best = h;
                            break;
                        }
                    }
                }
            }
        }
        if (best >= 0) {
            Path& z = g[best];
            x.into = best;
            if (z.k == x.k && !x.k.empty()) {
                // Non-sharp contained same-chain spliced bins belong to the same isoform: merge reads into z.r so polishing keeps full depth.
                z.r.insert(z.r.end(), x.r.begin(), x.r.end());
                x.merged_into_r = true;
                z.nabs += x.nabs;
                z.s = std::min(z.s, x.s);
                z.e = std::max(z.e, x.e);
            } else if (z.k == x.k) {
                z.nabs += size(gi);
                z.s = std::min(z.s, x.s);
                z.e = std::max(z.e, x.e);
            } else {
                z.nabs += size(gi);
                if (!x.k.empty() ? x.k[0] == z.k[0] : x.e <= z.k[0].first + sl) z.s = std::min(z.s, x.s);
                if (!x.k.empty() ? x.k.back() == z.k.back() : x.s >= z.k.back().second - sl) z.e = std::max(z.e, x.e);
            }
        }
    }
    // molecules that run across the whole stretch in which the path makes its choices
    for (auto& x : g)
        if (x.into < 0) {
            int lo = x.k.empty() ? x.s + (x.e - x.s) / 4 : x.k.front().first,
                hi = x.k.empty() ? x.e - (x.e - x.s) / 4 : x.k.back().second;
            int nb = 0;
            for (int r = 0; r < n; ++r)
                if (Ps(r) <= lo && Pe(r) >= hi) ++nb;
            x.nobs = std::max(nb, (int)x.r.size());
        }
}
static void call_locus(LState& L, int D, const Calib& cal, vector<Iso>& out) {
    auto& P = L.P;
    const int n = (int)P.size();
    if (!n) return;
    vector<int> cov;
    coverage(L, cov);
    const string& S = L.S;
    const int li = L.li;
    vector<Path> g;
    group_paths(L, D, cal, g);
    const int ng = (int)g.size();
    for (int i = 0; i < ng; ++i) {
        if (g[i].into >= 0) continue;
        Path& x = g[i];
        const int n_own_i = (int)x.r.size();
        const int n_sup_i = n_own_i + x.nabs;
        if (n_own_i < 2 || n_sup_i < 2) continue;
        const int n_ev_i = x.k.empty() ? n_sup_i : n_own_i;
        const int n_obs_i = std::max(x.nobs, n_sup_i);
        if (n_obs_i > 2 * n_ev_i) {
            const Growth& rg = x.k.empty() ? cal.blk : cal.skp;
            if (!credible(rg, n_ev_i, (double)n_obs_i, cal.t)) continue;
        }
        Iso o;
        o.locus = li;
        o.gid = i;
        string s;
        int c = x.s;
        double dep = 0, er = 0;
        int priv = 0, len = 0;
        auto addseg = [&](int a, int b) {
            if (b <= a) return;
            s.append(S, (size_t)a, (size_t)(b - a));
            for (int p = a; p < b; ++p) {
                dep += cov[p];
                er += L.E[p];
                if (cov[p] <= 1) ++priv;
                ++len;
            }
        };
        for (auto& j : x.k) {
            addseg(c, j.first);
            c = std::max(c, j.second);
        }
        addseg(c, x.e);
        if ((int)s.size() < 100) continue;
        o.seq = std::move(s);
        o.n_own = (int)x.r.size();
        o.n_abs = x.nabs;
        o.njunc = (int)x.k.size();
        int64_t p_vt = 0, p_vo = 0;
        for (int ri : x.r) {
            p_vt += L.P[ri].vt;
            p_vo += L.P[ri].vo;
        }
        for (int j = 0; j < ng; ++j) {
            if (g[j].merged_into_r) continue;
            int rt = g[j].into;
            while (rt >= 0 && g[rt].into >= 0) rt = g[rt].into;
            if (rt == i) {
                for (int ri : g[j].r) {
                    p_vt += L.P[ri].vt;
                    p_vo += L.P[ri].vo;
                }
            }
        }
        o.vt = p_vt;
        o.vo = p_vo;
        o.depth = dep / std::max(1, len);
        o.priv = (double)priv / std::max(1, len);
        o.err = er / std::max(1, len);
        o.nobs = x.nobs;
        {
            const int dpk = std::max(25, 2 * D);
            vector<int> vs, ve;
            vs.reserve(x.r.size());
            ve.reserve(x.r.size());
            for (int ri : x.r) {
                vs.push_back(P[ri].x.front().first);
                ve.push_back(P[ri].x.back().second);
            }
            if (!vs.empty()) {
                std::nth_element(vs.begin(), vs.begin() + vs.size() / 2, vs.end());
                std::nth_element(ve.begin(), ve.begin() + ve.size() / 2, ve.end());
                int ms = vs[vs.size() / 2], me = ve[ve.size() / 2];
                int hs = 0, he = 0;
                for (int ri : x.r) {
                    if (std::abs(P[ri].x.front().first - ms) <= dpk) ++hs;
                    if (std::abs(P[ri].x.back().second - me) <= dpk) ++he;
                }
                o.sharp_5p = (hs * 10 >= (int)x.r.size() * 7);
                o.sharp_3p = (he * 10 >= (int)x.r.size() * 7);
            }
        }
        out.push_back(std::move(o));
    }
    // Collapse within-locus near-identical jitter duplicates (length diff < D, >= 90% 11-mer containment)
    if (out.size() > 1) {
        std::stable_sort(out.begin(), out.end(), [](const Iso& a, const Iso& b) {
            int sa = a.n_own + a.n_abs, sb = b.n_own + b.n_abs;
            if (sa != sb) return sa > sb;
            if (a.seq.size() != b.seq.size()) return a.seq.size() > b.seq.size();
            return a.seq < b.seq;
        });
        const int dup_tol = std::max(1, D - 1);
        vector<Iso> kept;
        kept.reserve(out.size());
        for (auto& cand : out) {
            bool is_dup = false;
            const int cl = (int)cand.seq.size();
            for (auto& prev : kept) {
                const int pl = (int)prev.seq.size();
                if (std::abs(cl - pl) > dup_tol) continue;
                if (cl < 40 || pl < 40) continue;
                // Fast 11-mer Jaccard / containment check on the two polished sequences
                std::unordered_set<uint32_t> km;
                km.reserve((size_t)pl);
                uint32_t f = 0; int v = 0;
                const uint32_t mk = (1u << 22) - 1u;
                for (int p = 0; p < pl; ++p) {
                    int b = b2i(prev.seq[p]);
                    if (b < 0) { v = 0; f = 0; continue; }
                    f = ((f << 2) | (uint32_t)b) & mk;
                    if (++v >= 11) km.insert(f);
                }
                int hit = 0, tot = 0, cur_miss = 0, max_miss = 0;
                f = 0; v = 0;
                for (int p = 0; p < cl; ++p) {
                    int b = b2i(cand.seq[p]);
                    if (b < 0) { v = 0; f = 0; cur_miss = 0; continue; }
                    f = ((f << 2) | (uint32_t)b) & mk;
                    if (++v >= 11) {
                        ++tot;
                        if (km.count(f)) { ++hit; cur_miss = 0; }
                        else { if (++cur_miss > max_miss) max_miss = cur_miss; }
                    }
                }
                // Refuse collapsing two isoforms that differ by a contiguous unmatched internal exon bubble (>= max(35, D + 15) k-mers).
                if (tot > 0 && hit * 100 >= tot * 90 && max_miss < std::max(35, D + 15)) {
                    prev.n_abs += cand.n_own + cand.n_abs;
                    prev.vt += cand.vt;
                    prev.vo += cand.vo;
                    is_dup = true;
                    break;
                }
            }
            if (!is_dup) kept.push_back(std::move(cand));
        }
        out.swap(kept);
    }
}

// ---- pilot: the read error rate and the indel run-length tail are measured on overlapping read pairs of the sample itself
struct Pilot {
    double eps = 0.01;
    double run3 = 0, ext = 0.5;
    double meanL = 1000;
    int npairs = 0;
    int D = 12;
    int Dsub = 0, Dindel = 0;
};
static Pilot pilot_error(const vector<Read>& R, int threads, bool stranded = false) {
    (void)threads;
    Pilot P;
    const size_t N = R.size();
    if (N < 2) return P;
    double G = 0;
    for (auto& r : R) G += r.s.size();
    P.meanL = G / N;
    const size_t M = std::min<size_t>(N, 20000);
    vector<uint32_t> id(M);
    for (size_t i = 0; i < M; ++i) id[i] = (uint32_t)(i * N / M);
    double g = 0;
    for (auto i : id) g += R[i].s.size();
    const int k = std::min(31, std::max(9, ((int)std::ceil(std::log(std::max(16.0, 2 * g)) / std::log(4.0))) | 1));
    struct E {
        uint64_t h;
        uint32_t r;
        uint32_t p;
    };
    vector<vector<Seed>> sd(M);
#pragma omp parallel for schedule(dynamic, 64) num_threads(threads)
    for (size_t i = 0; i < M; ++i) get_seeds(R[id[i]].s, k, 3, sd[i]);
    vector<E> v;
    for (size_t i = 0; i < M; ++i)
        for (auto& x : sd[i]) v.push_back({x.h, (uint32_t)i, (x.pos << 1) | x.rev});
    std::sort(v.begin(), v.end(), [](const E& a, const E& b) {
        if (a.h != b.h) return a.h < b.h;
        if (a.r != b.r) return a.r < b.r;
        return a.p < b.p;
    });
    // partner with most shared seeds among the first few longer reads carrying each seed
    std::unordered_map<uint64_t, int> cnt;
    for (size_t x = 0; x < v.size();) {
        size_t y = x;
        while (y < v.size() && v[y].h == v[x].h) ++y;
        const size_t m = std::min<size_t>(y - x, 6);
        for (size_t a = 0; a < m; ++a)
            for (size_t b = a + 1; b < m; ++b) {
                const E &ea = v[x + a], &eb = v[x + b];
                if (ea.r != eb.r && (!stranded || (((ea.p ^ eb.p) & 1) == 0))) ++cnt[((uint64_t)eb.r << 33) | ((uint64_t)ea.r << 1) | ((ea.p ^ eb.p) & 1)];
            }
        x = y;
    }
    std::unordered_map<uint32_t, pair<int, uint64_t>> best;
    for (auto& c : cnt) {
        if (c.second < 4) continue;
        uint32_t q = (uint32_t)(c.first >> 33);
        auto& b = best[q];
        if (c.second > b.first || (c.second == b.first && c.first < b.second)) b = {c.second, c.first};
    }
    vector<pair<uint32_t, uint64_t>> pr;
    for (auto& b : best) pr.push_back({b.first, b.second.second});
    std::sort(pr.begin(), pr.end());
    const size_t np = std::min<size_t>(pr.size(), 4000);
    vector<double> dv(np, -1);
    vector<std::array<int, 64>> rl(np);
    vector<double> cols(np, 0);
#pragma omp parallel num_threads(threads)
    {
        Ctx cx;
#pragma omp for schedule(dynamic, 16)
        for (size_t z = 0; z < np; ++z) {
            const uint64_t key = pr[z * pr.size() / np].second;
            const Read &q = R[id[(uint32_t)(key >> 33)]], &t = R[id[(uint32_t)((key >> 1) & 0xFFFFFFFFu)]];
            string qs = (key & 1) ? revcomp(q.s) : q.s;
            PG pg;
            pg.S = t.s;
            pg.k = 11;
            pg.index();
            Aln a;
            align_read(qs, pg, 64, 0.40, cx, a);
            rl[z].fill(0);
            if (!a.ok || a.ncol < 200) continue;
            int nm = 0, col = 0, qi = a.q0, ti = a.t0;
            for (size_t o = 0; o < a.c.size(); ++o) {
                auto& c = a.c[o];
                if (c.op == OM) {
                    for (int y = 0; y < c.len; ++y) nm += qs[qi + y] != t.s[ti + y];
                    col += c.len;
                    qi += c.len;
                    ti += c.len;
                } else if (c.op == OI || c.op == OD) {
                    ++rl[z][std::min(63, c.len)];
                    nm += c.len;
                    col += c.len;
                    if (c.op == OI) qi += c.len;
                    else ti += c.len;
                } else if (c.op == ON) ti += c.len;
                else qi += c.len;
            }
            // Reject chance homopolymer / low-complexity alignments whose identity does not clearly exceed base-composition chance!
            int qc4[4] = {0, 0, 0, 0}, tc4[4] = {0, 0, 0, 0};
            for (char ch : qs) { int b = b2i(ch); if (b >= 0) ++qc4[b]; }
            for (char ch : t.s) { int b = b2i(ch); if (b >= 0) ++tc4[b]; }
            double p_ch = 0.0, qtot = std::max(1.0, (double)qs.size()), ttot = std::max(1.0, (double)t.s.size());
            for (int b = 0; b < 4; ++b) p_ch += (qc4[b] / qtot) * (tc4[b] / ttot);
            double div_z = (double)nm / std::max(1, col);
            if (1.0 - div_z < p_ch + 0.18 || div_z > 0.30) continue;
            dv[z] = div_z;
            cols[z] = col;
        }
    }
    vector<double> d;
    for (double x : dv)
        if (x >= 0) d.push_back(x);
    P.npairs = (int)d.size();
    if (d.size() < 4) return P;
    std::sort(d.begin(), d.end());
    double med = d[d.size() / 2];
    const size_t keep = (size_t)std::ceil(d.size() * 0.9);
    double dd = std::min(0.45, med);
    P.eps = std::max(1e-4, 0.5 * (1 - std::sqrt(std::max(0.0, 1 - 2 * dd))));
    // geometric tail of indel run lengths (runs of 3..10 bases) within pairs of typical divergence
    double c3 = 0, s3 = 0, tot = 0;
    std::array<double, 64> H{};
    for (size_t z = 0; z < np; ++z)
        if (dv[z] >= 0 && dv[z] <= d[keep - 1]) {
            tot += cols[z];
            for (int l = 1; l < 64; ++l) H[l] += rl[z][l];
        }
    for (int l = 3; l <= 10; ++l) {
        c3 += H[l];
        s3 += H[l] * (l - 3);
    }
    double n3 = 0;
    for (int l = 3; l < 64; ++l) n3 += H[l];
    P.run3 = n3 / std::max(1.0, tot) / 2;  // per read
    double lo = 0.05, hi = 0.95;
    for (int it = 0; it < 60; ++it) {
        double e = (lo + hi) / 2, m = 0, z = 0;
        for (int j = 0; j < 8; ++j) {
            double p = std::pow(e, j);
            m += j * p;
            z += p;
        }
        if (m / z < s3 / std::max(1.0, c3)) lo = e;
        else hi = e;
    }
    P.ext = (lo + hi) / 2;
    P.D = (int)std::ceil(3 + std::max(0.0, std::log(std::max(1e-12, P.run3 * P.meanL / 0.01))) / (-std::log(P.ext)));
    {
        const double th = 0.25 + P.eps;
        int d = 4;
        for (; d < 200; ++d) {
            int need = (int)std::floor(th * d) + 1;
            double pt = 0;
            for (int j = need; j <= d; ++j)
                pt += std::exp(std::lgamma(d + 1.0) - std::lgamma(j + 1.0) - std::lgamma(d - j + 1.0) + j * std::log(P.eps) +
                               (d - j) * std::log1p(-P.eps));
            if (pt * P.meanL / d <= 0.01) break;
        }
        P.Dsub = d;
        P.Dindel = P.D;
        P.D = std::max(P.D, d);
    }

    return P;
}
static vector<Iso> run_layout(vector<Read>& R, Cfg cf, int* out_k = nullptr) {
#ifdef _OPENMP
    struct OmpThreadGuard {
        int prev;
        explicit OmpThreadGuard(int nt) : prev(omp_get_max_threads()) {
            if (nt > 0) omp_set_num_threads(nt);
        }
        ~OmpThreadGuard() { omp_set_num_threads(prev); }
    } omp_guard(cf.threads);
#endif
    Timer tm;
    const size_t N = R.size();
    auto canon = [](Read& r) {
        string rc = revcomp(r.s);
        if (rc < r.s) {
            r.s.swap(rc);
            std::reverse(r.q.begin(), r.q.end());
            r.flip ^= 1;
            r.tail = -r.tail;
        }
    };
    auto order = [&]() {
        R.erase(std::remove_if(R.begin(), R.end(), [](const Read& r) { return r.s.size() < 100; }), R.end());
        std::sort(R.begin(), R.end(), [](const Read& a, const Read& b) {
            if (a.s.size() != b.s.size()) return a.s.size() > b.s.size();
            if (a.s != b.s) return a.s < b.s;
            if (a.q != b.q) return a.q < b.q;
            if (a.tail != b.tail) return a.tail < b.tail;
            return a.flip < b.flip;
        });
    };
#pragma omp parallel for schedule(dynamic, 256)
    for (size_t i = 0; i < N; ++i) {
        Read& r = R[i];
        for (char& c : r.s) {
            int b = b2i(c);
            c = b >= 0 ? I2B[b] : 'N';
        }
        int ta = tail_len(r.s, 'A', true);
        int tt = cf.stranded ? 0 : tail_len(r.s, 'T', false);
        if (ta + tt + 50 > (int)r.s.size()) {
            r.s.clear();
            continue;
        }
        if (r.q.size() != r.s.size()) r.q.clear();
        if (ta) {
            r.s.resize(r.s.size() - ta);
            if (!r.q.empty()) r.q.resize(r.s.size());
        }
        if (tt) {
            r.s.erase(0, tt);
            if (!r.q.empty()) r.q.erase(0, tt);
        }
        r.tail = cf.stranded ? (ta > 0 ? 1 : 0) : ((ta > tt) ? 1 : (tt > ta ? -1 : 0));
        if (!cf.stranded) canon(r);
    }
    order();
    Pilot pi = pilot_error(R, cf.threads, cf.stranded);
    double G = 0;
    for (auto& r : R) G += r.s.size();
    double eps =
        cf.eps > 0 ? cf.eps : pi.eps;  // seeds: shortest length that is unique in the sample, longer while >= 74% of seeds
                                       // survive two reads' errors; density so that a 200-base overlap still shares ~8 seeds
    int k =
        cf.k ? cf.k
             : (std::max((int)std::ceil(std::log(std::max(16.0, 2 * G)) / std::log(4.0)),
                         std::min(31, (int)(0.15 / std::max(eps, 1e-3)))) | 1);
    k = std::min(31, std::max(11, k | 1));
    int w_raw = cf.w ? cf.w : std::max(3, ((int)(25 * std::pow(1.0 - eps, 2.0 * k)) - 1) | 1);
    // Guarantee sm = k - w + 1 >= 6 ALWAYS (prevents negative-shift UB & sh[-2] underflow at eps in [0.009, 0.036] and on nulls!)
    int w_max = std::max(1, k - 5);
    if ((w_max & 1) == 0 && w_max > 1) --w_max;
    int w = std::min(w_raw, w_max);
    if (w > 1 && (w & 1) == 0) --w;
    if (out_k) *out_k = k;
    int D = cf.D > 0 ? cf.D : pi.D;
    cf.eps = eps;
    if (cf.verbose)
        fprintf(stderr, "[layout] reads=%zu bases=%.1fM k=%d w=%d eps=%.4f D=%d %.1fs\n", R.size(), G / 1e6, k, w, eps, D,
                tm.s());
    if (cf.chim)
        for (int it = 0; it < 2; ++it) {
            vector<ChimSplit> ch;
            cluster_reads(R, cf, k, w, &ch);
            if (ch.empty()) break;
            for (auto& c : ch) {
                Read b;
                {
                    Read& r = R[c.r];
                    b.name = r.name + "/2";
                    b.s = r.s.substr((size_t)c.r_beg);
                    if (!r.q.empty()) {
                        b.q = r.q.substr((size_t)c.r_beg);
                        r.q.resize((size_t)c.l_end);
                    }
                    b.tail = r.tail > 0 ? r.tail : 0;
                    b.flip = r.flip;
                    r.name += "/1";
                    r.s.resize((size_t)c.l_end);
                    r.tail = r.tail < 0 ? r.tail : 0;
                    // Trim any newly exposed internal poly(A)/poly(T) linker left at the freshly cut ends.
                    int ta_l = tail_len(r.s, 'A', true);
                    if (ta_l > 0 && ta_l + 50 <= (int)r.s.size()) {
                        r.s.resize(r.s.size() - ta_l);
                        if (!r.q.empty()) r.q.resize(r.s.size());
                    }
                    int tt_r = tail_len(b.s, 'T', false);
                    if (tt_r > 0 && tt_r + 50 <= (int)b.s.size()) {
                        b.s.erase(0, (size_t)tt_r);
                        if (!b.q.empty()) b.q.erase(0, (size_t)tt_r);
                    }
                    if (!cf.stranded) canon(r);
                }
                if (!cf.stranded) canon(b);
                R.push_back(std::move(b));
            }
            order();
        }
    auto L = cluster_reads(R, cf, k, w);
    vector<LState> S(L.size());
    std::array<double, 8> st{};
    // the sample's own deep loci teach the base-error and structural-noise rates
    Calib cal;
    cal.blk.eps_err = cal.skp.eps_err = cal.end.eps_err = cf.eps;
    cal.es = std::max(eps * 0.33, 1e-4);
    cal.ei = std::max(eps * 0.2, 1e-4);
    cal.ed = std::max(eps * 0.5, 1e-4);
    cal.qm.uniform(cal.es, cal.ei, cal.ed);
    {
        vector<size_t> pick;
        for (size_t i = 0; i < L.size(); ++i)
            if (L[i].rid.size() >= 2) pick.push_back(i);
        const size_t np = std::min<size_t>(pick.size(), 1200);
        QModel::Counts C;
#pragma omp parallel
        {
            QModel::Counts c;
            std::array<double, 8> s{};
#pragma omp for schedule(dynamic, 1)
            for (size_t z = 0; z < np; ++z) {
                size_t i = pick[(size_t)((double)(z)*z / ((double)np * np) * pick.size())];
                if (z && i == pick[(size_t)((double)(z - 1) * (z - 1) / ((double)np * np) * pick.size())]) continue;
                if (L[i].rid.size() <= 1000) {
                    LState tmp_cal;
                    Builder(R, L[i], (int)i, cf, eps, D, cal, tmp_cal, s).run(&c);
                } else {
                    // Deterministic evenly-strided 1000-read sample for giant calibration loci (>1000 reads)
                    Locus sub;
                    sub.rid.reserve(1000);
                    sub.flip.reserve(1000);
                    const size_t nr = L[i].rid.size();
                    for (size_t ksub = 0; ksub < 1000; ++ksub) {
                        size_t idx = (ksub * nr) / 1000;
                        sub.rid.push_back(L[i].rid[idx]);
                        sub.flip.push_back(L[i].flip[idx]);
                    }
                    LState tmp_cal;
                    Builder(R, sub, (int)i, cf, eps, D, cal, tmp_cal, s).run(&c);
                }
            }
#pragma omp critical
            C.add(c);
        }
        cal.qm.fit(C, cal.es, cal.ei, cal.ed);
        if (cf.verbose)
            fprintf(stderr, "[layout] calibrated on %zu loci: sub=%.4f ins=%.4f del=%.4f  %.1fs\n", np, cal.es, cal.ei, cal.ed,
                    tm.s());
    }
    long ndup = 0;
    size_t ngiant = 0;
    while (ngiant < L.size() && cf.threads > 1 && L[ngiant].rid.size() * (size_t)cf.threads > R.size()) ++ngiant;
    for (size_t i = 0; i < ngiant; ++i) {
        Builder b(R, L[i], (int)i, cf, eps, D, cal, S[i], st);
        S[i].li = (int)i;
        b.par = true;
        b.run(nullptr);
        ndup += b.ndup;
    }
#pragma omp parallel reduction(+ : ndup)
    {
        std::array<double, 8> s{};
#pragma omp for schedule(dynamic, 1)
        for (size_t i = ngiant; i < L.size(); ++i) {
            Builder b(R, L[i], (int)i, cf, eps, D, cal, S[i], s);
            S[i].li = (int)i;
            b.run(nullptr);
            ndup += b.ndup;
        }
#pragma omp critical
        for (int z = 0; z < 8; ++z) st[z] += s[z];
    }
    if (cf.verbose)
        fprintf(stderr,
                "[layout] segments %0.f recurrent + %.0f single, duplicates merged %ld, unplaced %.0f, pseudo-genome %.1f Mb, "
                "divergence %.4f, edits %.0f  %.1fs\n",
                st[0], st[1], ndup, st[2], st[3] / 1e6, st[4] / std::max(1.0, st[5]), st[6], tm.s());
    {
        size_t c1 = 0, c2 = 0, c3 = 0;
#pragma omp parallel for schedule(dynamic, 16) reduction(+ : c1, c2, c3)
        for (size_t i = 0; i < S.size(); ++i) {
            if (S[i].S.empty()) continue;
            for (int r = 0; r < 4; ++r) {
                auto p = prune(S[i], cf, D, cal);
                c1 += p.blocks;
                c2 += p.skips;
                c3 += p.ends;
                if (p.blocks + p.skips + p.ends == 0) break;
            }
        }
        if (cf.verbose) fprintf(stderr, "[layout] final pruning: blocks %zu skips %zu ends %zu\n", c1, c2, c3);
    }
    vector<vector<Iso>> O(S.size());
#pragma omp parallel for schedule(dynamic, 4)
    for (size_t i = 0; i < S.size(); ++i)
        if (!S[i].S.empty()) call_locus(S[i], D, cal, O[i]);
    vector<Iso> r;
    for (auto& v : O)
        for (auto& x : v) {
            r.push_back(std::move(x));
        }
    // Cross-locus post-polish consolidation (exact 13-mer chaining over polished contigs):
    //   1) Collapse near-identical contigs split across loci by mutual-overlap bounds;
    //   2) Absorb unsharp truncated degradation cohorts into their full-length parent (preserving sharp alt-TSS/nested genes);
    //   3) Remove residual fused chimeric contigs whose disjoint left & right halves match two higher-support kept contigs.
    if (r.size() > 1) {
        std::stable_sort(r.begin(), r.end(), [](const Iso& a, const Iso& b) {
            int sa = a.n_own + a.n_abs, sb = b.n_own + b.n_abs;
            if (sa != sb) return sa > sb;
            if (a.seq.size() != b.seq.size()) return a.seq.size() > b.seq.size();
            return a.seq < b.seq;
        });
        constexpr int KD = 13;
        constexpr uint32_t KMK = (1u << (2 * KD)) - 1u;
        constexpr int STEP = 4;
        std::unordered_map<uint32_t, vector<uint32_t>> idx;
        idx.reserve(r.size() * 64);
        vector<Iso> kept;
        kept.reserve(r.size());
        auto extract_km = [&](const string& s, vector<pair<uint32_t, int>>& out_k, int step = 0) {
            if (step <= 0) step = STEP;
            out_k.clear();
            uint32_t f = 0; int v = 0;
            for (int p = 0; p < (int)s.size(); ++p) {
                int b = b2i(s[p]);
                if (b < 0) { v = 0; f = 0; continue; }
                f = ((f << 2) | (uint32_t)b) & KMK;
                if (++v >= KD) {
                    int pos = p - KD + 1;
                    if (step == 1 || (pos % step) == 0) out_k.push_back({f, pos});
                }
            }
        };
        auto index_kept = [&](uint32_t kid, const string& s) {
            vector<pair<uint32_t, int>> fwd;
            extract_km(s, fwd);
            for (auto& kv : fwd) {
                auto& lst = idx[kv.first];
                if (lst.size() < 64) lst.push_back((kid << 1) | 0u);
            }
            if (!cf.stranded) {
                string rs = revcomp(s);
                vector<pair<uint32_t, int>> rev;
                extract_km(rs, rev);
                for (auto& kv : rev) {
                    auto& lst = idx[kv.first];
                    if (lst.size() < 64) lst.push_back((kid << 1) | 1u);
                }
            }
        };
        auto chain_contigs = [&](const string& q, const string& t, int& qlo, int& qhi, int& tlo, int& thi, int& qcov, int& mbase, int& max_indel_diff, int& max_miss_run) -> bool {
            const int ql = (int)q.size(), tl = (int)t.size();
            std::unordered_map<uint32_t, int> tpos;
            tpos.reserve((size_t)tl);
            uint32_t f = 0; int v = 0;
            for (int p = 0; p < tl; ++p) {
                int b = b2i(t[p]);
                if (b < 0) { v = 0; f = 0; continue; }
                f = ((f << 2) | (uint32_t)b) & KMK;
                if (++v >= KD) {
                    auto it = tpos.find(f);
                    if (it == tpos.end()) tpos.emplace(f, p - KD + 1);
                    else it->second = -1;
                }
            }
            vector<pair<int, int>> hits;
            f = 0; v = 0;
            for (int p = 0; p < ql; ++p) {
                int b = b2i(q[p]);
                if (b < 0) { v = 0; f = 0; continue; }
                f = ((f << 2) | (uint32_t)b) & KMK;
                if (++v >= KD) {
                    int qp = p - KD + 1;
                    if ((qp % 2) != 0) continue;
                    auto it = tpos.find(f);
                    if (it != tpos.end() && it->second >= 0) hits.push_back({qp, it->second});
                }
            }
            if (hits.size() < 5) return false;
            int ns = 0, cq = 0, ct = 0, mi = 0, mb = 0;
            if (!pair_chain(hits, KD, ns, cq, ct, mi, mb, &qlo, &qhi, &tlo, &thi)) return false;
            qcov = cq;
            mbase = mb;
            max_indel_diff = std::abs((qhi - qlo) - (thi - tlo));
            int cur_m = 0, max_m = 0;
            f = 0; v = 0;
            for (int p = std::max(0, qlo); p < std::min(ql, qhi); ++p) {
                int b = b2i(q[p]);
                if (b < 0) { v = 0; f = 0; cur_m = 0; continue; }
                f = ((f << 2) | (uint32_t)b) & KMK;
                if (++v >= KD) {
                    if (tpos.find(f) != tpos.end()) cur_m = 0;
                    else if (++cur_m > max_m) max_m = cur_m;
                }
            }
            max_miss_run = max_m;
            return (ns >= 5 && cq >= 80);
        };
        const int dup_tol = std::max(1, D - 1);
        vector<pair<uint32_t, int>> qkm;
        std::unordered_map<uint32_t, int> votes;
        for (auto& cand : r) {
            const int ql = (int)cand.seq.size();
            const int c_sup = cand.n_own + cand.n_abs;
            extract_km(cand.seq, qkm, 1);
            votes.clear();
            for (auto& kv : qkm) {
                auto it = idx.find(kv.first);
                if (it == idx.end()) continue;
                for (uint32_t tag : it->second) ++votes[tag];
            }
            vector<pair<int, uint32_t>> cands;
            cands.reserve(votes.size());
            for (auto& kv : votes) if (kv.second >= 4) cands.push_back({kv.second, kv.first});
            std::sort(cands.begin(), cands.end(), [](const auto& a, const auto& b) {
                if (a.first != b.first) return a.first > b.first;
                return a.second < b.second;
            });
            if (cands.size() > 16) cands.resize(16);
            bool drop = false;
            struct Arm { int qlo, qhi, p_sup; uint32_t kid; };
            vector<Arm> arms;
            for (auto& vc : cands) {
                uint32_t kid = vc.second >> 1;
                bool rev = (vc.second & 1u) != 0;
                const Iso& par = kept[kid];
                const int pl = (int)par.seq.size();
                const int p_sup = par.n_own + par.n_abs;
                string tseq = rev ? revcomp(par.seq) : par.seq;
                int qlo = 0, qhi = 0, tlo = 0, thi = 0, qcov = 0, mb = 0, idiff = 0, max_miss = 0;
                if (!chain_contigs(cand.seq, tseq, qlo, qhi, tlo, thi, qcov, mb, idiff, max_miss)) continue;
                // Require contiguous ungapped match with no swapped-exon bubble before collapsing!
                const int qspan = std::max(1, qhi - qlo);
                const bool ungapped = (idiff <= dup_tol && mb * 100 >= qspan * 70 && max_miss < std::max(35, D + 15));
                // (a) Cross-locus near-identical duplicate collapse (length diff < D, ungapped >= 85% span)
                if (ungapped && std::abs(ql - pl) <= dup_tol && qcov * 100 >= ql * 85 && (thi - tlo) * 100 >= pl * 85) {
                    kept[kid].n_abs += c_sup;
                    kept[kid].vt += rev ? -cand.vt : cand.vt;
                    kept[kid].vo += rev ? -cand.vo : cand.vo;
                    drop = true;
                    break;
                }
                // Collect disjoint cross-gene arm alignments for low-frequency residual chimeric-contig detection
                // (< 10% of each parent gene preserves biological tandem repeats like UBB/UBC and convergent 3'-UTR readthroughs).
                if (ql >= 350 && qcov >= 120 && qcov * 100 < ql * 82 && p_sup >= 10 * c_sup) {
                    arms.push_back({qlo, qhi, p_sup, kid});
                }
            }
            if (!drop && arms.size() >= 2) {
                for (size_t a = 0; a < arms.size() && !drop; ++a) {
                    for (size_t b = a + 1; b < arms.size(); ++b) {
                        if (arms[a].kid == arms[b].kid) continue;
                        const Arm* L_arm = &arms[a];
                        const Arm* R_arm = &arms[b];
                        if (L_arm->qlo > R_arm->qlo) std::swap(L_arm, R_arm);
                        int ov = L_arm->qhi - R_arm->qlo;
                        int span_l = L_arm->qhi - L_arm->qlo;
                        int span_r = R_arm->qhi - R_arm->qlo;
                        int tot_cov = std::max(0, span_l + span_r - std::max(0, ov));
                        if (ov <= 200 && L_arm->qlo <= 150 && (ql - R_arm->qhi) <= 150 && tot_cov * 100 >= ql * 75) {
                            drop = true;
                            break;
                        }
                    }
                }
            }
            if (!drop) {
                uint32_t kid = (uint32_t)kept.size();
                index_kept(kid, cand.seq);
                kept.push_back(std::move(cand));
            }
        }
        // Pass 2 (length descending over surviving non-chimeric contigs): absorb ungapped contained fragments
        // into longer parents (preserving sharp-end alt-TSS >= 0.25x parent and sharp interior promoters).
        if (kept.size() > 1) {
            std::stable_sort(kept.begin(), kept.end(), [](const Iso& a, const Iso& b) {
                if (a.seq.size() != b.seq.size()) return a.seq.size() > b.seq.size();
                int sa = a.n_own + a.n_abs, sb = b.n_own + b.n_abs;
                if (sa != sb) return sa > sb;
                return a.seq < b.seq;
            });
            idx.clear();
            vector<Iso> kept2;
            kept2.reserve(kept.size());
            auto index_kept2 = [&](uint32_t kid, const string& s) {
                vector<pair<uint32_t, int>> km;
                extract_km(s, km);
                std::unordered_set<uint32_t> seen;
                seen.reserve(km.size() * 2 + 8);
                for (auto& kv : km)
                    if (seen.insert(kv.first).second) idx[kv.first].push_back(kid << 1);
                if (!cf.stranded) {
                    string rc = revcomp(s);
                    extract_km(rc, km);
                    seen.clear();
                    for (auto& kv : km)
                        if (seen.insert(kv.first).second) idx[kv.first].push_back((kid << 1) | 1u);
                }
            };
            for (auto& cand : kept) {
                const int ql = (int)cand.seq.size();
                const int c_sup = cand.n_own + cand.n_abs;
                extract_km(cand.seq, qkm, 1);
                votes.clear();
                for (auto& kv : qkm) {
                    auto it = idx.find(kv.first);
                    if (it == idx.end()) continue;
                    for (uint32_t tag : it->second) ++votes[tag];
                }
                vector<pair<int, uint32_t>> cands;
                cands.reserve(votes.size());
                for (auto& kv : votes) if (kv.second >= 4) cands.push_back({kv.second, kv.first});
                std::sort(cands.begin(), cands.end(), [](const auto& a, const auto& b) {
                    if (a.first != b.first) return a.first > b.first;
                    return a.second < b.second;
                });
                if (cands.size() > 16) cands.resize(16);
                bool drop = false;
                for (auto& vc : cands) {
                    uint32_t kid = vc.second >> 1;
                    bool rev = (vc.second & 1u) != 0;
                    const Iso& par = kept2[kid];
                    const int pl = (int)par.seq.size();
                    const int p_sup = par.n_own + par.n_abs;
                    if (pl <= ql + dup_tol) continue;
                    string tseq = rev ? revcomp(par.seq) : par.seq;
                    int qlo = 0, qhi = 0, tlo = 0, thi = 0, qcov = 0, mb = 0, idiff = 0, max_miss = 0;
                    if (!chain_contigs(cand.seq, tseq, qlo, qhi, tlo, thi, qcov, mb, idiff, max_miss)) continue;
                    const int qspan = std::max(1, qhi - qlo);
                    const bool ungapped = (idiff <= dup_tol && mb * 100 >= qspan * 70 && max_miss < std::max(35, D + 15));
                    if (ungapped && qcov * 100 >= ql * 85 && qlo <= 100 && (ql - qhi) <= 100) {
                        bool shares_end = (tlo <= 120 || (pl - thi) <= 120);
                        bool is_sharp_iso = (cand.sharp_5p && cand.sharp_3p);
                        if ((shares_end && (!is_sharp_iso || c_sup * 4 < p_sup)) ||
                            (!is_sharp_iso && c_sup * 4 < p_sup)) {
                            kept2[kid].n_abs += c_sup;
                            kept2[kid].vt += rev ? -cand.vt : cand.vt;
                            kept2[kid].vo += rev ? -cand.vo : cand.vo;
                            drop = true;
                            break;
                        }
                    }
                }
                if (!drop) {
                    uint32_t kid = (uint32_t)kept2.size();
                    index_kept2(kid, cand.seq);
                    kept2.push_back(std::move(cand));
                }
            }
            kept.swap(kept2);
        }
        r.swap(kept);
    }
    if (cf.verbose) fprintf(stderr, "[layout] done %.1fs\n", tm.s());
    return r;
}
}  // namespace wl
