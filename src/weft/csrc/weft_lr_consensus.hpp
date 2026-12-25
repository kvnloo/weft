
// maximum a-posteriori consensus: hill-climb S over single-base edits; every edit is scored with forward/backward pair-HMM
// matrices of all covering read segments, with base-quality specific match / substitution / insertion / deletion
// log-probabilities calibrated on the sample's own deep loci
#pragma once
#include "weft_lr_aligner.hpp"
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
    vector<float> F, B, sc;
    float base = 0;
    bool dirty = true;
    const float *M, *X, *I, *Dl;
};

struct MLPolish {
    int w = 12;
    bool par = false;
    const QModel* em = nullptr;
    vector<MLSeg> sg;
    long nedit = 0, nround = 0;
    static constexpr float NEG = -1e9f;
    static constexpr float PB = 1.3862944f;  // PB: prior cost of one template base (uniform sequence prior, ln 4)
    inline float* Fc(MLSeg& s, int j) { return &s.F[(size_t)j * (2 * w + 1)]; }
    inline float* Bc(MLSeg& s, int j) { return &s.B[(size_t)j * (2 * w + 1)]; }
    void prepare(MLSeg& s) {
        const int m = s.m;
        s.sc.resize((size_t)4 * m + 4);
        float* M = s.sc.data();
        float* X = M + m;
        float* I = X + m;
        float* D = I + m;
        auto Q = [&](int i) { return s.qual ? std::max(0, std::min(63, (int)s.qual[i] - 33)) : 20; };
        for (int i = 0; i < m; ++i) {
            int q = Q(i);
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
    }
    void compute(MLSeg& s, const string& S) {
        const int W = 2 * w + 1;
        s.F.resize((size_t)(s.n + 1) * W);
        s.B.resize((size_t)(s.n + 1) * W);
        std::fill(s.F.begin(), s.F.end(), NEG);
        std::fill(s.B.begin(), s.B.end(), NEG);
        const char* T = S.data() + s.t0;
        const float *M = s.M, *X = s.X, *I = s.I, *Dl = s.Dl;
        {
            float* f = Fc(s, 0);
            int o = s.ctr[0] - w;
            for (int r = 0; r < W; ++r) {
                int i = o + r;
                if (i < 0 || i > s.m) continue;
                f[r] = (i == 0) ? 0.f : (r > 0 && f[r - 1] > NEG ? f[r - 1] + I[i - 1] : NEG);
            }
        }
        for (int j = 1; j <= s.n; ++j) {
            float* f = Fc(s, j);
            const float* p = Fc(s, j - 1);
            int o = s.ctr[j] - w, sh = s.ctr[j] - s.ctr[j - 1];
            const char tb = T[j - 1];
            int r0 = std::max(0, -o), r1 = std::min(W - 1, s.m - o);
            for (int r = r0; r <= r1; ++r) {
                int i = o + r, pr = r + sh;
                float v = NEG;
                if (i > 0 && pr - 1 >= 0 && pr - 1 < W) v = p[pr - 1] + (s.q[i - 1] == tb ? M[i - 1] : X[i - 1]);
                if (pr >= 0 && pr < W) {
                    float x = p[pr] + Dl[i];
                    if (x > v) v = x;
                }
                if (r > 0 && i > 0) {
                    float x = f[r - 1] + I[i - 1];
                    if (x > v) v = x;
                }
                f[r] = v;
            }
        }
        {
            float* b = Bc(s, s.n);
            int o = s.ctr[s.n] - w;
            for (int r = W - 1; r >= 0; --r) {
                int i = o + r;
                if (i < 0 || i > s.m) continue;
                b[r] = (i == s.m) ? 0.f : (r + 1 < W && b[r + 1] > NEG ? b[r + 1] + I[i] : NEG);
            }
        }
        for (int j = s.n - 1; j >= 0; --j) {
            float* b = Bc(s, j);
            const float* p = Bc(s, j + 1);
            int o = s.ctr[j] - w, sh = s.ctr[j + 1] - s.ctr[j];
            const char tb = T[j];
            int r0 = std::max(0, -o), r1 = std::min(W - 1, s.m - o);
            for (int r = r1; r >= r0; --r) {
                int i = o + r, pr = r - sh;
                float v = NEG;
                if (i < s.m && pr + 1 >= 0 && pr + 1 < W) v = p[pr + 1] + (s.q[i] == tb ? M[i] : X[i]);
                if (pr >= 0 && pr < W) {
                    float x = p[pr] + Dl[i];
                    if (x > v) v = x;
                }
                if (r + 1 < W && i < s.m) {
                    float x = b[r + 1] + I[i];
                    if (x > v) v = x;
                }
                b[r] = v;
            }
        }
        int r = s.m - (s.ctr[s.n] - w);
        s.base = (r >= 0 && r < W) ? Fc(s, s.n)[r] : NEG;
        s.dirty = false;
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
            float v = (r >= 0 && r < W) ? Fc(s, j)[r] : NEG;
            if (v <= NEG / 2) break;
            if (j > 0) {
                int pr = i - (s.ctr[j - 1] - w);
                const float* p = Fc(s, j - 1);
                if (i > 0 && pr - 1 >= 0 && pr - 1 < W) {
                    bool eq = s.q[i - 1] == T[j - 1];
                    if (p[pr - 1] + (eq ? s.M[i - 1] : s.X[i - 1]) >= v - eps) {
                        cb(eq ? 3 : 0, s.t0 + j - 1, s.q[i - 1], i - 1);
                        --j;
                        --i;
                        nc[j] = i;
                        continue;
                    }
                }
                if (pr >= 0 && pr < W && p[pr] + s.Dl[i] >= v - eps) {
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
        s.ctr = nc;
    }
    // gain of an edit for one segment. kind 0 substitute T[p]->x, 1 delete T[p], 2 insert x before T[p]
    float gain(MLSeg& s, int kind, int p, char x) {
        const int W = 2 * w + 1;
        int j = p - s.t0;
        float best = NEG;
        const float* f = Fc(s, std::max(0, std::min(j, s.n)));
        int o = s.ctr[std::max(0, std::min(j, s.n))] - w;
        const float *M = s.M, *X = s.X, *Dl = s.Dl;
        if (kind == 1) {
            if (j < 0 || j >= s.n) return 0;
            const float* b = Bc(s, j + 1);
            int sh = s.ctr[j + 1] - s.ctr[j];
            for (int r = std::max(0, sh); r < std::min(W, W + sh); ++r) {
                float v = f[r] + b[r - sh];
                if (v > best) best = v;
            }
        } else if (kind == 0) {
            if (j < 0 || j >= s.n) return 0;
            const float* b = Bc(s, j + 1);
            int sh = s.ctr[j + 1] - s.ctr[j];
            for (int r = 0; r < W; ++r) {
                int i = o + r;
                if (i < 0 || i > s.m || f[r] <= NEG / 2) continue;
                int q = r - sh;
                if (q >= 0 && q < W) {
                    float v = f[r] + Dl[i] + b[q];
                    if (v > best) best = v;
                }
                if (i < s.m && q + 1 >= 0 && q + 1 < W) {
                    float v = f[r] + (s.q[i] == x ? M[i] : X[i]) + b[q + 1];
                    if (v > best) best = v;
                }
            }
        } else {
            if (j <= 0 || j >= s.n) return 0;
            const float* b = Bc(s, j);
            for (int r = 0; r < W; ++r) {
                int i = o + r;
                if (i < 0 || i > s.m || f[r] <= NEG / 2) continue;
                float v = f[r] + Dl[i] + b[r];
                if (v > best) best = v;
                if (i < s.m && r + 1 < W) {
                    v = f[r] + (s.q[i] == x ? M[i] : X[i]) + b[r + 1];
                    if (v > best) best = v;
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
    // posterior error probability of every consensus base: competing single-base edits weighted by their likelihood ratio
    void posterior_error(const string& S, vector<float>& err) {
        const int n = (int)S.size();
        err.assign(n, 1.f);
        vector<vector<int>> bin(n / 256 + 1);
        for (size_t z = 0; z < sg.size(); ++z) {
            if (sg[z].dirty) compute(sg[z], S);
            for (int b = sg[z].t0 / 256; b <= (sg[z].t0 + sg[z].n) / 256 && b < (int)bin.size(); ++b) bin[b].push_back((int)z);
        }
        static const char AL[5] = "ACGT";
#pragma omp parallel for schedule(dynamic, 64) if (par)
        for (int p = 0; p < n; ++p) {
            vector<MLSeg*> c;
            for (int z : bin[p / 256]) {
                MLSeg& s = sg[z];
                if (s.base > NEG / 2 && p >= s.t0 && p < s.t0 + s.n) c.push_back(&s);
            }
            if (c.empty()) continue;
            double odds = 0;
            for (int k = 0; k < 9; ++k) {
                char x = k == 0 ? 0 : AL[(k - 1) & 3];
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
            err[p] = (float)(odds / (1 + odds));
        }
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
            std::map<std::tuple<int, int, char>, int> cand;
            vector<int> cov(n + 1, 0);
            const int ns = (int)sg.size();
#pragma omp parallel for schedule(dynamic, 8) if (par)
            for (int z = 0; z < ns; ++z)
                if (sg[z].dirty) compute(sg[z], S);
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
                        ++cand[{p, k, x}];
                    });
#pragma omp parallel for schedule(dynamic, 8) if (par)
            for (int z = 0; z < ns; ++z) compute(sg[z], S);  // band centres moved
            vector<vector<int>> bin(n / 256 + 1);
            for (size_t z = 0; z < sg.size(); ++z)
                for (int b = sg[z].t0 / 256; b <= (sg[z].t0 + sg[z].n) / 256 && b < (int)bin.size(); ++b)
                    bin[b].push_back((int)z);
            vector<Edit> ca;
            for (auto& c : cand) {
                int p = std::get<0>(c.first), k = std::get<1>(c.first);
                if (p >= n && k != 2) continue;
                int cv = cov[std::min(p, n - 1)];
                if (c.second * 5 < cv) continue;
                ca.push_back({k, p, std::get<2>(c.first), 0});
            }
#pragma omp parallel for schedule(dynamic, 32) if (par)
            for (int y = 0; y < (int)ca.size(); ++y) {
                Edit& e = ca[y];
                double g = e.kind == 1 ? PB : (e.kind == 2 ? -PB : 0);
                for (int z : bin[std::min(e.p, n - 1) / 256]) {
                    MLSeg& s = sg[z];
                    if (s.base <= NEG / 2) continue;
                    if (e.p < s.t0 || e.p > s.t0 + s.n) continue;
                    g += gain(s, e.kind, e.p, e.x);
                }
                e.g = g;
            }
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
