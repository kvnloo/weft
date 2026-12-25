
// maximum a-posteriori consensus: hill-climb S over single-base edits; every edit is scored with forward/backward pair-HMM
// matrices of all covering read segments, with base-quality specific match / substitution / insertion / deletion
// log-probabilities calibrated on the sample's own deep loci
#pragma once
#include "weft_lr_aligner.hpp"
#if (defined(__GNUC__) || defined(__clang__)) && defined(__x86_64__)
#include <immintrin.h>
#endif
namespace wl {
struct QModel {
    std::array<float, 64> lm, lx, li, ld;
    void uniform(double ps, double pi, double pd) {
        for (int q = 0; q < 64; ++q) {
            lm[q] = (float)std::log(std::max(0.5, 1 - ps - pi));
            lx[q] = (float)std::log(ps / 3);
            li[q] = (float)std::log(pi / 4);
            ld[q] = (float)std::log(pd);
        }
    }
    struct Counts {
        std::array<double, 64> m{}, x{}, i{}, d{}, p{};
        void add(const Counts& o) {
            for (int q = 0; q < 64; ++q) {
                m[q] += o.m[q];
                x[q] += o.x[q];
                i[q] += o.i[q];
                d[q] += o.d[q];
                p[q] += o.p[q];
            }
        }
    };
    // shrink every quality bin towards the sample-wide rates with one pseudo-observation per expected error
    void fit(const Counts& c, double& es, double& ei, double& ed) {
        double M = 0, X = 0, I = 0, Dd = 0, P = 0;
        for (int q = 0; q < 64; ++q) {
            M += c.m[q];
            X += c.x[q];
            I += c.i[q];
            Dd += c.d[q];
            P += c.p[q];
        }
        double T = M + X + I;
        if (T < 1e4) return;
        es = std::max(X / T, 1e-5);
        ei = std::max(I / T, 1e-5);
        ed = std::max(Dd / std::max(1.0, P), 1e-5);
        const double K = 200;
        for (int q = 0; q < 64; ++q) {
            double t = c.m[q] + c.x[q] + c.i[q] + K;
            double px = (c.x[q] + K * es) / t, pi = (c.i[q] + K * ei) / t;
            double pd = (c.d[q] + K * ed) / (c.p[q] + K);
            lm[q] = (float)std::log(std::max(0.05, 1 - px - pi));
            lx[q] = (float)std::log(px / 3);
            li[q] = (float)std::log(pi / 4);
            ld[q] = (float)std::log(pd);
        }
    }
};

struct MLSeg {
    const char* q;
    const char* qual;
    int m;
    int t0, n;
    vector<int> ctr;
    struct Wave { size_t start; int lo, length; };
    vector<Wave> waves;
    size_t span = 0;
    vector<float> F, B, sc, bases;
    float base = 0;
    bool dirty = true;
    bool reverse_ready = false;
    const float *M, *X, *I, *Dl, *letters;
};

// Use only the team already processing loci. Assign every team-th item
// to the same task: length and centrality are ordered, so contiguous
// chunks concentrate expensive alignments on a single worker. Keep at
// least a team-width of records per task to amortize scheduling. Finish
// all tasks before an ordered reduction or template update.
template<class Work>
static void stripes(int n, Work&& fn) {
#ifdef _OPENMP
    int team = omp_get_num_threads();
    if (team > 1 && n / team >= team) {
#pragma omp taskgroup
        {
            for (int z = 1; z < team; ++z) {
#pragma omp task shared(fn) firstprivate(z,team)
                fn(z, team);
            }
            fn(0, team);
        }
        return;
    }
#else
    (void)n;
#endif
    fn(0, 1);
}

struct MLPolish {
    int w = 12;
    const QModel* em = nullptr;
    vector<MLSeg> sg;
    long nedit = 0, nround = 0;
    static constexpr float NEG = -1e9f;
    static constexpr float PB = 1.3862944f;  // PB: prior cost of one template base (uniform sequence prior, ln 4)
    void prepare(MLSeg& s) {
        const int m = s.m;
        // One vector of padding at either end for partially active wavefronts.
        const size_t pitch = (size_t)m + 17;
        s.sc.resize(5 * pitch);
        float* M = s.sc.data() + 8;
        float* X = M + pitch;
        float* I = X + pitch;
        float* D = I + pitch;
        float* letters = D + pitch;
        auto Q = [&](int i) { return s.qual ? std::max(0, std::min(63, (int)s.qual[i] - 33)) : 20; };
        for (int i = 0; i < m; ++i) {
            int q = Q(i);
            letters[i] = s.q[i];
            M[i] = em->lm[q];
            X[i] = em->lx[q];
            I[i] = em->li[q];
        }
        for (int i = 0; i <= m; ++i) {
            int q = std::min(i > 0 ? Q(i - 1) : 63, i < m ? Q(i) : 63);
            D[i] = em->ld[q];
        }
        s.M = M;
        s.X = X;
        s.I = I;
        s.Dl = D;
        s.letters = letters;
    }
    // On diagonal d=i+j the valid query indices form one interval: both
    // endpoints of the band in column j are nondecreasing with j. Each moves
    // by at most one query index between consecutive diagonals. One shared
    // NEG cell between rows therefore covers all outside predecessors.
    void shape(MLSeg& s, const string& S) {
        const int last = s.m + s.n;
        s.waves.resize((size_t)last + 1);
        s.bases.resize((size_t)s.n + 17);
        for (int j = 0; j < s.n; ++j) s.bases[s.n + 7 - j] = S[s.t0 + j];
        int a = 0, b = 0;
        size_t cells = 0;
        for (int d = 0; d <= last; ++d) {
            if (a <= s.n && a + std::min(s.m, s.ctr[a] + w) < d) ++a;
            if (b <= s.n && b + std::max(0, s.ctr[b] - w) <= d) ++b;
            s.waves[d] = {cells + 1, d - b + 1, b - a};
            cells += (size_t)(b - a) + 1;
        }
        s.span = cells;
    }
    template <bool Back>
    static inline size_t offset(const MLSeg& s, const MLSeg::Wave& h) {
        return Back ? s.span - h.start - h.length + 1 : h.start;
    }
    // i and j are known to lie in the band. Backward rows are stored in
    // traversal order too, so a vector tail never changes a finished cell.
    template <bool Back>
    static inline float value(const MLSeg& s, int i, int j) {
        const auto& h = s.waves[i + j];
        return (Back ? s.B : s.F)[offset<Back>(s, h) + (i - h.lo)];
    }
    template <bool Back>
    static inline float cell(const MLSeg& s, int i, int j) {
        if ((unsigned)i > (unsigned)s.m) return NEG;
        const auto& h = s.waves[i + j];
        return (unsigned)(i - h.lo) < (unsigned)h.length ? value<Back>(s, i, j) : NEG;
    }
    struct Scalar {
        static inline void row(float* out, const float* prev, const float* diag,
                               const float* Q, const float* T, const float* M, const float* X,
                               const float* I, const float* D, int count, int step) {
            for (int x = 0; x < count; ++x) {
                float best = diag[x] + (Q[x] == T[x] ? M[x] : X[x]);
                best = std::max(best, prev[x] + D[x]);
                out[x] = std::max(best, prev[x - step] + I[x]);
            }
        }
    };
#if (defined(__GNUC__) || defined(__clang__)) && defined(__x86_64__)
    struct Eight {
        __attribute__((target("avx2")))
        static void row(float* out, const float* prev, const float* diag,
                        const float* Q, const float* T, const float* M, const float* X,
                        const float* I, const float* D, int count, int step) {
            // Unused lanes write into unvisited space; the following sentinel
            // is explicitly restored after each row. Inputs are padded by 8.
            for (int x = 0; x < count; x += 8) {
                const auto eq = _mm256_cmp_ps(_mm256_loadu_ps(Q + x), _mm256_loadu_ps(T + x), _CMP_EQ_OQ);
                const auto cost = _mm256_blendv_ps(_mm256_loadu_ps(X + x), _mm256_loadu_ps(M + x), eq);
                const auto m = _mm256_add_ps(_mm256_loadu_ps(diag + x), cost);
                const auto d = _mm256_add_ps(_mm256_loadu_ps(prev + x), _mm256_loadu_ps(D + x));
                const auto i = _mm256_add_ps(_mm256_loadu_ps(prev + x - step), _mm256_loadu_ps(I + x));
                _mm256_storeu_ps(out + x, _mm256_max_ps(_mm256_max_ps(m, d), i));
            }
        }
    };
#endif
    template <bool Back, class Kernel>
    void sweep(MLSeg& s, float* dst) {
        constexpr int step = Back ? -1 : 1;
        const int last = s.n + s.m;
        int d = Back ? last : 0;
        dst[0] = NEG;
        if (s.waves[d].length) dst[1] = 0;
        dst[1 + s.waves[d].length] = NEG;
        float border[9];
        std::fill_n(border, 9, NEG);
        for (int t = 1; t <= last; ++t) {
            d += step;
            const auto& h = s.waves[d];
            float* out = dst + offset<Back>(s, h);
            if (h.length) {
                const auto& p = s.waves[d - step];
                const float* prev = dst + offset<Back>(s, p) + (h.lo - p.lo);
                const float* diag = border;
                if (t > 1) {
                    const auto& a = s.waves[d - 2 * step];
                    diag = dst + offset<Back>(s, a) + (h.lo - a.lo - step);
                }
                const int q = h.lo - int(!Back);
                const float* T = s.bases.data() + 8 + (s.n - d + h.lo - int(Back));
                Kernel::row(out, prev, diag, s.letters + q, T, s.M + q, s.X + q,
                            s.I + q, s.Dl + h.lo, h.length, step);
            }
            out[h.length] = NEG;
        }
    }
    template <bool Back>
    void matrix(MLSeg& s, const string& S) {
        if (!Back) shape(s, S);
        auto& v = Back ? s.B : s.F;
        // A small change to a band must not double every resident matrix.
        if (v.capacity() < s.span + 9) v.reserve(s.span + 9);
        v.resize(s.span + 9);
#if (defined(__GNUC__) || defined(__clang__)) && defined(__x86_64__)
        if (__builtin_cpu_supports("avx2")) return sweep<Back, Eight>(s, v.data());
#endif
        sweep<Back, Scalar>(s, v.data());
    }
    void compute(MLSeg& s, const string& S) {
        if (!s.dirty) return;
        matrix<false>(s, S);
        s.base = cell<false>(s, s.m, s.n);
        s.dirty = false;
        s.reverse_ready = false;
    }
    void scores(MLSeg& s, const string& S) {
        compute(s, S);
        if (!s.reverse_ready && s.base > NEG / 2) {
            matrix<true>(s, S);
            s.reverse_ready = true;
        }
    }
    // traceback: refresh the band centre; cb(kind,pos,base,read offset): 0 substitution 1 deletion 2 insertion 3 match
    template <class CB>
    void trace(MLSeg& s, const string& S, CB&& cb) {
        const int W = 2 * w + 1;
        const char* T = S.data() + s.t0;
        vector<int> nc(s.n + 1, 0);
        int j = s.n, i = s.m;
        nc[j] = i;
        const float eps = 2e-3f;
        while (j > 0 || i > 0) {
            int r = i - (s.ctr[j] - w);
            float v = (r >= 0 && r < W) ? value<false>(s, i, j) : NEG;
            if (v <= NEG / 2) break;
            if (j > 0) {
                int pr = i - (s.ctr[j - 1] - w);
                if (i > 0 && pr - 1 >= 0 && pr - 1 < W) {
                    bool eq = s.q[i - 1] == T[j - 1];
                    if (value<false>(s, i - 1, j - 1) + (eq ? s.M[i - 1] : s.X[i - 1]) >= v - eps) {
                        cb(eq ? 3 : 0, s.t0 + j - 1, s.q[i - 1], i - 1);
                        --j;
                        --i;
                        nc[j] = i;
                        continue;
                    }
                }
                if (pr >= 0 && pr < W && value<false>(s, i, j - 1) + s.Dl[i] >= v - eps) {
                    cb(1, s.t0 + j - 1, '-', i);
                    --j;
                    nc[j] = i;
                    continue;
                }
            }
            if (i > 0 && r > 0) {
                cb(2, s.t0 + j, s.q[i - 1], i - 1);
                --i;
                if (j <= s.n) nc[j] = i;
                continue;
            }
            break;
        }
        if (s.ctr != nc) {
            s.ctr.swap(nc);
            s.dirty = true;
        }
    }
    // gain of an edit for one segment. kind 0 substitute T[p]->x, 1 delete T[p], 2 insert x before T[p]
    float gain(MLSeg& s, int kind, int p, char x) {
        const int j = p - s.t0;
        if (j < 0 || j >= s.n || (kind == 2 && j == 0)) return 0;
        const int next = j + int(kind != 2);
        const int lo = std::max(0, s.ctr[j] - w), hi = std::min(s.m, s.ctr[j] + w);
        const int a = s.ctr[next] - w, b = s.ctr[next] + w;
        float best = NEG;
        for (int i = lo; i <= hi; ++i) {
            float f = value<false>(s, i, j);
            if (kind == 1) {
                if (a <= i && i <= b) best = std::max(best, f + value<true>(s, i, next));
            } else if (f > NEG / 2) {
                if (a <= i && i <= b) best = std::max(best, f + s.Dl[i] + value<true>(s, i, next));
                if (i < s.m && a <= i + 1 && i + 1 <= b) {
                    const float cost = s.q[i] == x ? s.M[i] : s.X[i];
                    best = std::max(best, f + cost + value<true>(s, i + 1, next));
                }
            }
        }
        return best - s.base;
    }
    void count(const string& S, int mincov, QModel::Counts& c) {
        const int n = (int)S.size();
        vector<int> cov(n + 1, 0);
        for (auto& s : sg) {
            ++cov[s.t0];
            --cov[s.t0 + s.n];
        }
        for (int p = 1; p <= n; ++p) cov[p] += cov[p - 1];
        for (auto& s : sg) {
            compute(s, S);
            if (s.base <= NEG / 2) continue;
            auto Q = [&](int i) { return s.qual ? std::max(0, std::min(63, (int)s.qual[i] - 33)) : 20; };
            trace(s, S, [&](int k, int p, char x, int i) {
                if (p <= 0 || p >= n - 1 || cov[p] < mincov)
                    return;  // indels are counted only where they are unambiguous: no equal neighbour (inserted bases: half of
                             // random insertions differ from both flanks)
                if (S[p] == S[p - 1] || (k != 2 && S[p] == S[p + 1])) return;
                if (k == 2) {
                    if (x != S[p] && x != S[p - 1]) c.i[Q(i)] += 2;
                    return;
                }
                if (k == 3) ++c.m[Q(i)];
                else if (k == 0) ++c.x[Q(i)];
                int fq = std::min(i > 0 ? Q(i - 1) : 63, i < s.m ? Q(i) : 63);
                if (k == 1) {
                    ++c.d[fq];
                    ++c.p[fq];
                } else if (k != 2) ++c.p[fq];
            });
            s.dirty = true;
        }
    }
    // Error probabilities are used only to compare near-duplicate exons.
    // Keep computations in pre-pruning coordinates and in original read order.
    vector<vector<int>> bins;
    vector<float> errors;
    float posterior(const string& S, int p) {
        if (errors.empty()) {
            errors.assign(S.size(), -1.f);
            bins.resize(S.size() / 256 + 1);
            for (size_t z = 0; z < sg.size(); ++z)
                for (int b = sg[z].t0 / 256; b <= (sg[z].t0 + sg[z].n) / 256; ++b)
                    bins[b].push_back((int)z);
        }
        if (errors[p] >= 0) return errors[p];
        vector<MLSeg*> c;
        for (int z : bins[p / 256]) {
            MLSeg& s = sg[z];
            if (p >= s.t0 && p < s.t0 + s.n) {
                scores(s, S);
                if (s.base > NEG / 2) c.push_back(&s);
            }
        }
        if (c.empty()) return errors[p] = 1.f;
        double odds = 0;
        for (int k = 0; k < 9; ++k) {
            char x = k == 0 ? 0 : I2B[(k - 1) & 3];
            if (k >= 1 && k <= 4 && S[p] == x) continue;
            if (k >= 5 && p > 0 && S[p - 1] == x) continue;
            if (k == 0 && p > 0 && S[p - 1] == S[p]) continue;
            double g = k == 0 ? PB : (k >= 5 ? -PB : 0);
            for (auto* s : c) {
                g += gain(*s, k == 0 ? 1 : (k < 5 ? 0 : 2), p, x);
                if (g < -18) break;
            }
            if (g > -18) odds += std::exp(std::min(g, 5.0));
        }
        return errors[p] = (float)(odds / (1 + odds));
    }
    struct Edit {
        int kind, p;
        char x;
        double g;
    };
    void run(string& S, int maxround) {
        for (auto& s : sg) prepare(s);
        for (int round = 0; round < maxround; ++round) {
            const int n = (int)S.size();
            if (!n) break;  // No segment can contribute a gain without a template column.
            // One coordinate has at most five substitutions, a deletion
            // and five insertions. ACGNT is the same order as the tuple key.
            static constexpr char alphabet[] = "ACGNT";
            vector<std::array<int, 11>> cand(n + 1);
            vector<int> cov(n + 1, 0);
            const int ns = (int)sg.size();
            stripes(ns, [&](int lane, int step) {
                for (int64_t z = lane; z < ns; z += step) if (sg[z].dirty) compute(sg[z], S);
            });
            for (auto& s : sg) {
                ++cov[s.t0];
                --cov[s.t0 + s.n];
            }
            for (int p = 1; p <= n; ++p) cov[p] += cov[p - 1];
            for (auto& s : sg)
                if (s.base > NEG / 2)
                    trace(s, S, [&](int k, int p, char x, int) {
                        if (k == 3) return;  // canonical left-most representative inside a homopolymer
                        if (k == 1) {
                            while (p > 0 && S[p - 1] == S[p]) --p;
                        } else if (k == 2) {
                            while (p > 0 && S[p - 1] == x) --p;
                        }
                        int a = b2i(x);
                        int letter = a < 0 ? 3 : a + (a == 3);
                        ++cand[p][k == 1 ? 5 : letter + (k == 2 ? 6 : 0)];
                    });
            vector<Edit> ca;
            for (int p = 0; p <= n; ++p) {
                const int cv = cov[std::min(p, n - 1)];
                for (int a = p == n ? 6 : 0; a < 11; ++a) {
                    if (!cand[p][a] || cand[p][a] * 5 < cv) continue;
                    const int k = a < 5 ? 0 : a == 5 ? 1 : 2;
                    ca.push_back({k, p, k == 1 ? '-' : alphabet[a - (a > 5 ? 6 : 0)],
                                  k == 1 ? PB : k == 2 ? -PB : 0});
                }
            }
            if (ca.empty()) break;
            // Work in segment order, retaining one backward matrix per
            // worker rather than one per read. The forward band is still
            // needed for traceback. Candidate ranges are contiguous; sum
            // each edit's contributions in the original segment order.
            struct Part { size_t begin; vector<float> delta; };
            vector<Part> partial(ns);
            stripes(ns, [&](int lane, int step) {
                vector<float> scratch;
                for (int64_t z = lane; z < ns; z += step) {
                    auto& s = sg[z];
                    auto it = std::lower_bound(ca.begin(), ca.end(), s.t0,
                                               [](const Edit& e, int p) { return e.p < p; });
                    if (it == ca.end() || it->p > s.t0 + s.n) continue;
                    auto& part = partial[z];
                    part.begin = it - ca.begin();
                    s.B.swap(scratch);
                    s.reverse_ready = false;
                    scores(s, S);
                    if (s.base > NEG / 2) {
                        for (; it != ca.end() && it->p <= s.t0 + s.n; ++it)
                            part.delta.push_back(gain(s, it->kind, it->p, it->x));
                    }
                    s.B.swap(scratch);
                    s.reverse_ready = false;
                }
            });
            for (auto& part : partial)
                for (size_t i = 0; i < part.delta.size(); ++i) ca[part.begin + i].g += part.delta[i];
            vector<Edit> ed;
            for (auto& e : ca)
                if (e.g > 1e-2) ed.push_back(e);
            if (ed.empty()) break;
            std::sort(ed.begin(), ed.end(), [](const Edit& a, const Edit& b) {
                if (a.g != b.g) return a.g > b.g;
                if (a.p != b.p) return a.p < b.p;
                if (a.kind != b.kind) return a.kind < b.kind;
                return a.x < b.x;
            });
            std::map<int, Edit> acc;
            for (auto& e : ed) {
                auto it = acc.lower_bound(e.p - 9);
                if (it != acc.end() && it->first <= e.p + 9) continue;
                acc[e.p] = e;
            }
            string T;
            T.reserve(S.size() + acc.size());
            int c = 0;
            vector<int> mp(n + 1);
            int shift = 0;
            auto it = acc.begin();
            for (int p = 0; p <= n; ++p) {
                if (it != acc.end() && it->first == p) {
                    if (it->second.kind == 2) ++shift;
                    mp[p] = p + shift;
                    if (it->second.kind == 1) --shift;
                    ++it;
                } else mp[p] = p + shift;
            }
            for (auto& a : acc) {
                const Edit& e = a.second;
                T.append(S, (size_t)c, (size_t)(e.p - c));
                c = e.p;
                if (e.kind == 0) {
                    T.push_back(e.x);
                    c = e.p + 1;
                } else if (e.kind == 1) c = e.p + 1;
                else T.push_back(e.x);
            }
            T.append(S, (size_t)c, string::npos);
            for (auto& s : sg) {
                int a = s.t0, b = s.t0 + s.n;
                auto i1 = acc.lower_bound(a), i2 = acc.lower_bound(b);
                int na = mp[a];
                if (i1 == i2) {
                    s.t0 = na;
                    continue;
                }
                vector<int> nc;
                nc.reserve(s.n + 4);
                auto q = i1;
                for (int p = a; p < b; ++p) {
                    if (q != i2 && q->first == p) {
                        if (q->second.kind == 2) {
                            if (p > a) nc.push_back(s.ctr[p - a]);
                            nc.push_back(s.ctr[p - a]);
                        } else if (q->second.kind == 0) nc.push_back(s.ctr[p - a]);
                        ++q;
                    } else nc.push_back(s.ctr[p - a]);
                }
                nc.push_back(s.ctr[b - a]);
                s.t0 = na;
                s.n = (int)nc.size() - 1;
                s.ctr.swap(nc);
                s.dirty = true;
            }
            S.swap(T);
            nedit += (long)acc.size();
            ++nround;
        }
    }
};
}  // namespace wl
