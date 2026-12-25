
// aligner.hpp: seeds, k-mer index of the pseudo-genome, spliced read alignment
#pragma once
#include <algorithm>
#include <array>
#include <atomic>
#include <chrono>
#include <cmath>
#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <map>
#include <numeric>
#include <set>
#include <string>
#include <unordered_map>
#include <vector>
#ifdef _OPENMP
#include <omp.h>
#else
static inline int omp_get_thread_num() { return 0; }
static inline int omp_get_max_threads() { return 1; }
static inline void omp_set_num_threads(int) {}
#endif
namespace wl {
using std::pair;
using std::string;
using std::vector;

static inline int b2i(char c) {
    switch (c) {
        case 'A':
        case 'a':
            return 0;
        case 'C':
        case 'c':
            return 1;
        case 'G':
        case 'g':
            return 2;
        case 'T':
        case 't':
        case 'U':
        case 'u':
            return 3;
    }
    return -1;
}
static const char I2B[5] = "ACGT";
static inline string revcomp(const string& s) {
    string r(s.size(), 'N');
    for (size_t i = 0; i < s.size(); ++i) {
        int b = b2i(s[s.size() - 1 - i]);
        r[i] = b >= 0 ? I2B[3 - b] : 'N';
    }
    return r;
}
static inline uint64_t mix(uint64_t x) {
    x += 0x9e3779b97f4a7c15ULL;
    x = (x ^ (x >> 30)) * 0xbf58476d1ce4e5b9ULL;
    x = (x ^ (x >> 27)) * 0x94d049bb133111ebULL;
    return x ^ (x >> 31);
}

struct Read {
    string s;
    string q;
    string name;
    int8_t tail = 0;
    int8_t flip = 0;
};

struct Timer {
    std::chrono::steady_clock::time_point t0 = std::chrono::steady_clock::now();
    double s() { return std::chrono::duration<double>(std::chrono::steady_clock::now() - t0).count(); }
};

// ---------------------------------------------------------------- seeds (open syncmers, reverse-complement symmetric)
struct Seed {
    uint64_t h;
    uint32_t pos;
    uint8_t rev;
};
static void get_seeds(const string& s, int k, int w, vector<Seed>& out) {
    out.clear();
    const int n = (int)s.size();
    if (k < 7 || k > 31 || w < 1 || n < k) return;
    const int w_eff = std::min(w, std::max(1, k - 5));
    const int sm = k - w_eff + 1;
    if (sm < 5 || sm > 31) return;
    const uint64_t mk = (k < 32) ? ((1ULL << (2 * k)) - 1ULL) : ~0ULL;
    const uint64_t ms = (sm < 32) ? ((1ULL << (2 * sm)) - 1ULL) : ~0ULL;
    uint64_t f = 0, r = 0, fs = 0, rs = 0;
    int valid = 0;
    vector<uint64_t> sh(n, ~0ULL);
    for (int i = 0; i < n; ++i) {
        int b = b2i(s[i]);
        if (b < 0) {
            valid = 0;
            f = r = fs = rs = 0;
            continue;
        }
        f = ((f << 2) | (uint64_t)b) & mk;
        r = (r >> 2) | ((uint64_t)(3 - b) << (2 * (k - 1)));
        fs = ((fs << 2) | (uint64_t)b) & ms;
        rs = (rs >> 2) | ((uint64_t)(3 - b) << (2 * (sm - 1)));
        ++valid;
        if (valid >= sm) sh[i] = mix(std::min(fs, rs));
        if (valid < k) continue;
        if (w_eff > 1) {  // s-mers end at i-w_eff+1..i ; middle one must be the minimum
            int j0 = i - w_eff + 1;
            if (j0 < 0) continue;
            uint64_t mid = sh[i - (w_eff - 1) / 2];
            bool ok = true;
            for (int j = j0; j <= i; ++j)
                if (sh[j] < mid) {
                    ok = false;
                    break;
                }
            if (!ok) continue;
        }
        // Low-complexity & homopolymer filter:
        // Reject seeds with < 5 distinct dinucleotides, max single-base fraction > 0.70, or homopolymer run >= 6.
        uint16_t dn = 0;
        int bc[4] = {0, 0, 0, 0};
        int cur_run = 0, max_run = 0, prev_b = -1;
        uint64_t x = f;
        for (int j = 0; j < k; ++j) {
            int cb = (int)(x & 3ULL);
            ++bc[cb];
            if (cb == prev_b) { if (++cur_run > max_run) max_run = cur_run; }
            else { cur_run = 1; if (cur_run > max_run) max_run = cur_run; prev_b = cb; }
            prev_b = cb;
            if (j + 1 < k) dn |= (uint16_t)(1u << (x & 15ULL));
            x >>= 2;
        }
        if (__builtin_popcount(dn) < 5) continue;
        int max_bc = std::max(std::max(bc[0], bc[1]), std::max(bc[2], bc[3]));
        if (max_run >= 6 || max_bc * 10 > k * 7) continue;
        // Period 2..6 tandem-repeat filter (rejects pure short-tandem-repeat seeds such as CAG/TTAGGG up to 1 base error).
        bool periodic = false;
        for (int p = 2; p <= 6 && p < k; ++p) {
            if (k - p < 6) break;
            uint64_t diff = (f ^ (f >> (2 * p))) & ((1ULL << (2 * (k - p))) - 1ULL);
            uint64_t neq = (diff | (diff >> 1)) & 0x5555555555555555ULL;
            if (__builtin_popcountll(neq) <= 1) { periodic = true; break; }
        }
        if (periodic) continue;
        uint8_t rv = r < f;
        out.push_back({mix(rv ? r : f), (uint32_t)(i - k + 1), rv});
    }
}

// ---------------------------------------------------------------- poly(A) handling
// maximal-scoring suffix under a tail model; returns tail length
static int tail_len(const string& s, char A, bool at_end) {
    const int n = (int)s.size();
    double sc = 0, best = 0;
    int bl = 0;
    for (int i = 0; i < n; ++i) {
        char c = at_end ? s[n - 1 - i] : s[i];
        sc += (c == A) ? 1.2 : -2.5;
        if (sc > best) {
            best = sc;
            bl = i + 1;
        }
        if (sc < best - 15) break;
    }
    return best >= 9.0 ? bl : 0;
}

// ---------------------------------------------------------------- banded DP kernels
enum Op : uint8_t {
    OM = 0,
    OI = 1,
    OD = 2,
    ON = 3,
    OV = 4
};  // aligned column, read-extra, ref-extra, long skip of S, novel read segment
struct Cig {
    uint8_t op;
    int len;
};
static inline void push(vector<Cig>& c, uint8_t op, int len) {
    if (len <= 0) return;
    if (!c.empty() && c.back().op == op) c.back().len += len;
    else c.push_back({op, len});
}

struct DP {
    static constexpr int MA = 2, MM = -3, GP = -3, NEG = -1000000000;
    int m = 0, n = 0, W = 0, lo = 0;
    vector<int> sc;
    vector<uint8_t> bt;
    // Extension DP anchored at (0,0). dir=+1: q[q0+i], t[t0+j]; dir=-1: q[q0-1-i], t[t0-1-j].
    // band: j-i in [lo, lo+W). X-drop by rows. ri[i]=best score in row i, rj argument
    vector<int> ri, rj;
    vector<int> cj_s, cj_i;
    int rows = 0;
    inline int at(int i, int j) const {
        int d = j - i - lo;
        return (d < 0 || d >= W) ? NEG : sc[(size_t)i * W + d];
    }
    void ext(const char* q, int q0, int m_, const char* t, int t0, int n_, int dir, int band, int xdrop, bool cols = false) {
        m = m_;
        n = n_;
        lo = -band;
        W = 2 * band + 1;
        sc.assign((size_t)(m + 1) * W, NEG);
        bt.assign((size_t)(m + 1) * W, 0);
        ri.assign(m + 1, NEG);
        rj.assign(m + 1, -1);
        if (cols) {
            cj_s.assign(n + 1, NEG);
            cj_i.assign(n + 1, -1);
        }
        rows = 0;
        int best = 0;
        for (int i = 0; i <= m; ++i) {
            int* R = &sc[(size_t)i * W];
            uint8_t* B = &bt[(size_t)i * W];
            const int* P = i ? &sc[(size_t)(i - 1) * W] : nullptr;
            int rb = NEG, rbj = -1;
            for (int d = std::max(0, -(i + lo)); d < W; ++d) {
                int j = i + lo + d;
                if (j > n) break;
                int v = NEG;
                uint8_t b = 0;
                if (i == 0 && j == 0) {
                    v = 0;
                    b = 0;
                } else {
                    if (i > 0 && j > 0 && P[d] > NEG / 2) {
                        char a = dir > 0 ? q[q0 + i - 1] : q[q0 - i], c = dir > 0 ? t[t0 + j - 1] : t[t0 - j];
                        int x = P[d] + (a == c ? MA : MM);
                        if (x > v) {
                            v = x;
                            b = 1;
                        }
                    }
                    if (j > 0 && d > 0 && R[d - 1] > NEG / 2) {
                        int x = R[d - 1] + GP;
                        if (x > v) {
                            v = x;
                            b = 3;
                        }
                    }
                    if (i > 0 && d + 1 < W && P[d + 1] > NEG / 2) {
                        int x = P[d + 1] + GP;
                        if (x > v) {
                            v = x;
                            b = 2;
                        }
                    }
                }
                R[d] = v;
                B[d] = b;
                if (v > rb) {
                    rb = v;
                    rbj = j;
                }
                if (cols && v > cj_s[j]) {
                    cj_s[j] = v;
                    cj_i[j] = i;
                }
            }
            ri[i] = rb;
            rj[i] = rbj;
            rows = i + 1;
            if (rb > best) best = rb;
            if (xdrop > 0 && rb < best - xdrop) break;
        }
    }
    // traceback from (i,j) to (0,0); appended in forward order of the walk (caller reverses when dir>0)
    void tb(int i, int j, vector<Cig>& rev) const {
        while (i > 0 || j > 0) {
            int d = j - i - lo;
            uint8_t b = bt[(size_t)i * W + d];
            if (b == 1) {
                push(rev, OM, 1);
                --i;
                --j;
            } else if (b == 2) {
                push(rev, OI, 1);
                --i;
            } else if (b == 3) {
                push(rev, OD, 1);
                --j;
            } else break;
        }
    }
};
static inline void append_rev(vector<Cig>& c, const vector<Cig>& r) {
    for (size_t i = r.size(); i-- > 0;) push(c, r[i].op, r[i].len);
}
static inline void append_fwd(vector<Cig>& c, const vector<Cig>& r) {
    for (auto& x : r) push(c, x.op, x.len);
}

// ---------------------------------------------------------------- pseudo-genome with k-mer index
struct PG {
    string S;
    int k = 11;
    vector<int32_t> nxt;
    vector<uint64_t> key;
    vector<int32_t> head;
    uint64_t mask = 0;
    void index() {
        const int n = (int)S.size();
        size_t cap = 16;
        while (cap < (size_t)n * 2) cap <<= 1;
        mask = cap - 1;
        key.assign(cap, ~0ULL);
        head.assign(cap, -1);
        nxt.assign(n, -1);
        uint64_t mk = (1ULL << (2 * k)) - 1, f = 0;
        int v = 0;
        vector<int32_t> tail(cap, -1);
        for (int i = 0; i < n; ++i) {
            int b = b2i(S[i]);
            if (b < 0) {
                v = 0;
                f = 0;
                continue;
            }
            f = ((f << 2) | b) & mk;
            if (++v < k) continue;
            int p = i - k + 1;
            size_t s = mix(f) & mask;
            while (key[s] != ~0ULL && key[s] != f) s = (s + 1) & mask;
            if (key[s] == ~0ULL) {
                key[s] = f;
                head[s] = tail[s] = p;
            } else {
                nxt[tail[s]] = p;
                tail[s] = p;
            }
        }
    }
    int find(uint64_t f) const {
        if (key.empty()) return -1;
        size_t s = mix(f) & mask;
        while (key[s] != ~0ULL) {
            if (key[s] == f) return head[s];
            s = (s + 1) & mask;
        }
        return -1;
    }
};

// move every gap (and long skip) to its left-most equivalent position so that all reads vote on the same columns
static void left_normalise(const char* Q, const char* T, int q0, int t0, vector<Cig>& c) {
    vector<Cig> o;
    o.reserve(c.size() + 8);
    int qi = q0, ti = t0;
    for (size_t x = 0; x < c.size(); ++x) {
        const Cig g = c[x];
        if (g.len <= 0) continue;
        if (g.op == OM) {
            push(o, OM, g.len);
            qi += g.len;
            ti += g.len;
            continue;
        }
        const bool onT = (g.op == OD || g.op == ON);
        const char* Z = onT ? T : Q;
        const int zi = onT ? ti : qi;
        int sh = 0;
        while (!o.empty() && o.back().op == OM && Z[zi - 1 - sh] == Z[zi + g.len - 1 - sh]) {
            ++sh;
            if (--o.back().len == 0) {
                o.pop_back();
                break;
            }
        }
        push(o, g.op, g.len);
        push(o, OM, sh);
        if (onT) ti += g.len;
        else qi += g.len;
    }
    c.swap(o);
}
struct Anc {
    int q, t, len;
};
struct Aln {
    vector<Cig> c;
    int q0 = 0, q1 = 0, t0 = 0, t1 = 0;
    double score = 0;
    bool ok = false;
    int nm = 0, ncol = 0;
};

struct Ctx {
    DP d1, d2;
    vector<Anc> a;
    vector<pair<int64_t, int>> raw;
    vector<double> f;
    vector<int> pv;
    vector<Cig> r1, r2;
};

static inline double gapcost(int g) {
    if (g <= 0) return 0;
    double lin = 0.5 * g;
    double lg = 10.0 + std::log2((double)g);
    return lin < lg ? lin : lg;
}

// D = minimum length of a structural (non-sequencing-error) gap. th = max tolerated error fraction in an aligned gap block
static void align_read(const string& q, const PG& pg, int D, double th, Ctx& cx, Aln& out, int stride = 1) {
    out = Aln();
    const string& S = pg.S;
    const int k = pg.k, n = (int)q.size();
    if (n < k || (int)S.size() < k) return;
    auto& raw = cx.raw;
    raw.clear();
    uint64_t mk = (1ULL << (2 * k)) - 1, f = 0;
    int v = 0;
    for (int i = 0; i < n; ++i) {
        int b = b2i(q[i]);
        if (b < 0) {
            v = 0;
            f = 0;
            continue;
        }
        f = ((f << 2) | b) & mk;
        if (++v < k) continue;
        int p = i - k + 1;
        if (stride > 1 && p % stride) continue;
        int t = pg.find(f);
        int c = 0;
        while (t >= 0 && c < 24) {
            raw.push_back({(int64_t)(t - p), p});
            t = pg.nxt[t];
            ++c;
        }
    }
    if (raw.empty()) return;
    std::sort(raw.begin(), raw.end());
    auto& A = cx.a;
    A.clear();
    for (auto& x : raw) {
        int dg = (int)x.first, p = x.second;
        if (!A.empty() && A.back().t - A.back().q == dg && p <= A.back().q + A.back().len) A.back().len = p + k - A.back().q;
        else A.push_back({p, p + dg, k});
    }
    std::sort(A.begin(), A.end(), [](const Anc& a, const Anc& b) {
        if (a.t != b.t) return a.t < b.t;
        return a.q < b.q;
    });
    const int na = (int)A.size();
    cx.f.assign(na, 0);
    cx.pv.assign(na, -1);
    int bi = -1;
    double bs = 0;
    const int LB = std::min(na, 300);
    for (int i = 0; i < na; ++i) {
        double bst = A[i].len;
        int bp = -1;
        const Anc& x = A[i];
        for (int j = i - 1; j >= 0 && j >= i - LB; --j) {
            const Anc& y = A[j];
            if (y.q >= x.q || y.t >= x.t) continue;
            int qe = y.q + y.len, te = y.t + y.len;
            int ov = std::max(0, std::max(qe - x.q, te - x.t));
            int gain = x.len - ov;
            if (gain <= 0) continue;
            int g = std::abs((x.t - y.t) - (x.q - y.q));
            double s = cx.f[j] + gain - gapcost(g);
            if (s > bst) {
                bst = s;
                bp = j;
            }
        }
        cx.f[i] = bst;
        cx.pv[i] = bp;
        if (bst > bs) {
            bs = bst;
            bi = i;
        }
    }
    vector<Anc> ch;
    for (int i = bi; i >= 0; i = cx.pv[i]) ch.push_back(A[i]);
    std::reverse(ch.begin(), ch.end());
    // resolve overlaps
    vector<Anc> c2;
    for (auto x : ch) {
        if (!c2.empty()) {
            Anc& y = c2.back();
            int ov = std::max(0, std::max(y.q + y.len - x.q, y.t + y.len - x.t));
            if (ov >= x.len) continue;
            x.q += ov;
            x.t += ov;
            x.len -= ov;
        }
        c2.push_back(x);
    }
    // back anchors off from structural gaps so that the breakpoint is decided by the DP, not by chance k-mer matches
    for (size_t i = 0; i + 1 < c2.size(); ++i) {
        int dq = c2[i + 1].q - (c2[i].q + c2[i].len), dt = c2[i + 1].t - (c2[i].t + c2[i].len);
        if (std::abs(dq - dt) >= D || (dq >= D && dt >= D)) {
            int b1 = std::min(8, c2[i].len / 2), b2 = std::min(8, c2[i + 1].len / 2);
            c2[i].len -= b1;
            c2[i + 1].q += b2;
            c2[i + 1].t += b2;
            c2[i + 1].len -= b2;
        }
    }
    out.score = bs;
    const char* Q = q.data();
    const char* T = S.data();
    vector<Cig> L;  // left end
    {
        int ql = c2[0].q, tl = c2[0].t;
        int i = 0, j = 0;
        if (ql > 0 && tl > 0) {
            int m = std::min(ql, 1500), band = std::min(150, 20 + m / 5), nn = std::min(tl, m + band);
            cx.d1.ext(Q, ql, m, T, tl, nn, -1, band, 60);
            int b = 0;
            for (int r = 1; r < cx.d1.rows; ++r)
                if (cx.d1.ri[r] > b) {
                    b = cx.d1.ri[r];
                    i = r;
                    j = cx.d1.rj[r];
                }
            cx.r1.clear();
            if (i > 0 || j > 0) cx.d1.tb(i, j, cx.r1);
            append_fwd(L, cx.r1);
        }
        out.q0 = ql - i;
        out.t0 = tl - j;
    }
    out.c = L;
    push(out.c, OM, c2[0].len);
    for (size_t x = 0; x + 1 < c2.size(); ++x) {
        int q0 = c2[x].q + c2[x].len, t0 = c2[x].t + c2[x].len, q1 = c2[x + 1].q, t1 = c2[x + 1].t, dq = q1 - q0, dt = t1 - t0;
        if (dq == 0 && dt == 0) {
            push(out.c, OM, c2[x + 1].len);
            continue;
        }
        if (dq == 0) {
            push(out.c, dt >= D ? ON : OD, dt);
            push(out.c, OM, c2[x + 1].len);
            continue;
        }
        if (dt == 0) {
            push(out.c, dq >= D ? OV : OI, dq);
            push(out.c, OM, c2[x + 1].len);
            continue;
        }
        int df = dt - dq;
        if (std::abs(df) < D && std::max(dq, dt) <= 4000) {
            int mx = std::max(dq, dt), band = std::min({mx, 400, std::abs(df) + 12 + mx / 6});
            cx.d1.ext(Q, q0, dq, T, t0, dt, 1, band, 0);
            cx.r1.clear();
            cx.d1.tb(dq, dt, cx.r1);
            int bad = 0;
            {
                int i = dq, j = dt;
                for (auto& o : cx.r1) {
                    if (o.op == OM) {
                        for (int z = 0; z < o.len; ++z) {
                            --i;
                            --j;
                            if (Q[q0 + i] != T[t0 + j]) ++bad;
                        }
                    } else {
                        bad += o.len;
                        if (o.op == OI) i -= o.len;
                        else j -= o.len;
                    }
                }
            }
            if (!(dq >= D && dt >= D && bad > th * mx)) {
                append_rev(out.c, cx.r1);
                push(out.c, OM, c2[x + 1].len);
                continue;
            }
        }
        // structural gap: extend from both sides and choose the breakpoint
        int cap = 1200;
        int m = std::min(dq, cap), nn = std::min(dt, cap);
        int band = std::min(120, 16 + std::min(m, nn) / 5);
        bool cols = dq > dt;
        cx.d1.ext(Q, q0, m, T, t0, std::min(dt, m + band), 1, band, 60, cols);
        cx.d2.ext(Q, q1, m, T, t1, std::min(dt, m + band), -1, band, 60, cols);
        int i1 = 0, j1 = 0, i2 = 0, j2 = 0;
        bool done = false;
        // Under DP (MA=+2, MM=-3, GP=-3), error fraction <= th corresponds to score >= (2 - 5*th) * L.
        // Requiring both split flanks and their sum to meet this homologous score rejects unrelated
        // swapped/mutually-exclusive exons so they fall through to exact ON + OV separation below.
        const double min_rate = std::max(0.15, 2.0 - 5.0 * th);
        auto split_ok = [&](int a, int l1, int b, int l2) -> bool {
            if (l1 >= 8 && a < (int)std::floor(min_rate * l1) - 8) return false;
            if (l2 >= 8 && b < (int)std::floor(min_rate * l2) - 8) return false;
            const int ltot = l1 + l2;
            if (ltot >= 12 && (a + b) < (int)std::floor(min_rate * ltot) - 10) return false;
            return (a + b) >= -16;
        };
        if (!cols && dq < D && dq <= cap) {  // S has extra sequence: split only short non-structural read gap
            int best = DP::NEG, bi1 = -1;
            for (int i = 0; i <= dq; ++i) {
                if (i >= cx.d1.rows || dq - i >= cx.d2.rows) continue;
                int a = cx.d1.ri[i], b = cx.d2.ri[dq - i];
                if (a <= DP::NEG / 2 || b <= DP::NEG / 2) continue;
                int rj1 = cx.d1.rj[i], rj2 = cx.d2.rj[dq - i];
                if (rj1 + rj2 > dt) continue;
                if (!split_ok(a, std::max(i, rj1), b, std::max(dq - i, rj2))) continue;
                if (a + b > best) {
                    best = a + b;
                    bi1 = i;
                }
            }
            if (bi1 >= 0) {
                i1 = bi1;
                j1 = cx.d1.rj[i1];
                i2 = dq - i1;
                j2 = cx.d2.rj[i2];
                done = true;
            }
        } else if (cols && dt < D && dt <= cap) {  // read has extra sequence: split only short non-structural S gap
            int best = DP::NEG, bj = -1;
            int n1 = (int)cx.d1.cj_s.size() - 1, n2 = (int)cx.d2.cj_s.size() - 1;
            for (int j = 0; j <= dt; ++j) {
                if (j > n1 || dt - j > n2) continue;
                int a = cx.d1.cj_s[j], b = cx.d2.cj_s[dt - j];
                if (a <= DP::NEG / 2 || b <= DP::NEG / 2) continue;
                int ci1 = cx.d1.cj_i[j], ci2 = cx.d2.cj_i[dt - j];
                if (ci1 + ci2 > dq) continue;
                if (!split_ok(a, std::max(ci1, j), b, std::max(ci2, dt - j))) continue;
                if (a + b > best) {
                    best = a + b;
                    bj = j;
                }
            }
            if (bj >= 0) {
                j1 = bj;
                i1 = cx.d1.cj_i[j1];
                j2 = dt - j1;
                i2 = cx.d2.cj_i[j2];
                done = true;
            }
        }
        if (!done) {
            // Karlin-Altschul random-excursion threshold for DP (+2/-3/-3): lambda=0.65313 solves
            // 0.25*exp(2*lambda)+0.75*exp(-3*lambda)=1, giving S_sig = ceil(ln(1000)/lambda) = 11 (P <= 1e-3).
            // Within the <=8-nt backed-off anchor zone require homologous score rate >= min_rate; beyond it
            // also require score >= base8 + S_sig so random swapped-exon bases cannot bleed across boundaries.
            constexpr int KA_SIG = 11;
            int b = 0, base8 = 0;
            i1 = j1 = 0;
            for (int r = 1; r < cx.d1.rows; ++r) {
                int j = cx.d1.rj[r], sc = cx.d1.ri[r], l = std::max(r, j);
                if (sc <= 0 || sc < (int)std::floor(min_rate * l)) continue;
                if (l <= 8) {
                    if (sc > base8) base8 = sc;
                    if (sc > b) { b = sc; i1 = r; j1 = j; }
                } else if (sc >= base8 + KA_SIG && sc > b) {
                    b = sc; i1 = r; j1 = j;
                }
            }
            b = 0; base8 = 0;
            i2 = j2 = 0;
            for (int r = 1; r < cx.d2.rows; ++r) {
                int j = cx.d2.rj[r], sc = cx.d2.ri[r], l = std::max(r, j);
                if (r > dq - i1 || j > dt - j1) continue;
                if (sc <= 0 || sc < (int)std::floor(min_rate * l)) continue;
                if (l <= 8) {
                    if (sc > base8) base8 = sc;
                    if (sc > b) { b = sc; i2 = r; j2 = j; }
                } else if (sc >= base8 + KA_SIG && sc > b) {
                    b = sc; i2 = r; j2 = j;
                }
            }
        }
        cx.r1.clear();
        cx.d1.tb(i1, j1, cx.r1);
        append_rev(out.c, cx.r1);
        int lq = dq - i1 - i2, lt = dt - j1 - j2;
        if (lt > 0) push(out.c, lt >= D ? ON : OD, lt);
        if (lq > 0) push(out.c, lq >= D ? OV : OI, lq);
        cx.r2.clear();
        cx.d2.tb(i2, j2, cx.r2);
        append_fwd(out.c, cx.r2);
        push(out.c, OM, c2[x + 1].len);
    }
    {
        const Anc& e = c2.back();
        int qe = e.q + e.len, te = e.t + e.len, qr = n - qe, tr = (int)S.size() - te, i = 0, j = 0;
        if (qr > 0 && tr > 0) {
            int m = std::min(qr, 1500), band = std::min(150, 20 + m / 5), nn = std::min(tr, m + band);
            cx.d1.ext(Q, qe, m, T, te, nn, 1, band, 60);
            int b = 0;
            for (int r = 1; r < cx.d1.rows; ++r)
                if (cx.d1.ri[r] > b) {
                    b = cx.d1.ri[r];
                    i = r;
                    j = cx.d1.rj[r];
                }
            cx.r1.clear();
            if (i > 0 || j > 0) cx.d1.tb(i, j, cx.r1);
            append_rev(out.c, cx.r1);
        }
        out.q1 = qe + i;
        out.t1 = te + j;
    }
    left_normalise(Q, T, out.q0, out.t0, out.c);
    // identity
    int qi = out.q0, ti = out.t0;
    for (auto& o : out.c) {
        if (o.op == OM) {
            for (int z = 0; z < o.len; ++z) {
                if (Q[qi + z] != T[ti + z]) ++out.nm;
            }
            qi += o.len;
            ti += o.len;
            out.ncol += o.len;
        } else if (o.op == OI) {
            out.nm += o.len;
            out.ncol += o.len;
            qi += o.len;
        } else if (o.op == OD) {
            out.nm += o.len;
            out.ncol += o.len;
            ti += o.len;
        } else if (o.op == ON) ti += o.len;
        else qi += o.len;
    }
    out.ok = true;
}
}  // namespace wl
