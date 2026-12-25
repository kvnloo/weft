
// aligner.hpp: seeds, k-mer index of the pseudo-genome, spliced read alignment
#pragma once
#include <algorithm>
#include <array>
#include <bit>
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
#if (defined(__GNUC__) || defined(__clang__)) && defined(__x86_64__)
#include <immintrin.h>
#endif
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
    static constexpr auto code = []() {
        std::array<int8_t, 256> a{};
        a.fill(-1);
        a['A'] = a['a'] = 0;
        a['C'] = a['c'] = 1;
        a['G'] = a['g'] = 2;
        a['T'] = a['t'] = a['U'] = a['u'] = 3;
        return a;
    }();
    return code[(uint8_t)c];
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

// The clustering index needs only molecule length and orientation. Retain the
// exact sequence and quality for materialization at an active locus, not a
// second full uncompressed corpus alongside that index.
struct Read {
    string bases, qualities;
    size_t n = 0, source = 0;
    int8_t tail = 0, flip = 0;
    uint8_t low = 0, width = 0;
    bool plain = false;
    enum : uint8_t { mask = 9, missing = 10 };
    size_t size() const { return n; }

    void pack(const string& s, const string& q) {
        n = s.size();
        plain = s.find('N') != string::npos;
        if (plain) bases = s;
        else {
            // Most significant letter first: byte order preserves ASCII A<C<G<T.
            bases.resize((n + 3) / 4);
            size_t i = 0;
            for (; i + 4 <= n; i += 4)
                bases[i / 4] = (char)((b2i(s[i]) << 6) | (b2i(s[i+1]) << 4) |
                                      (b2i(s[i+2]) << 2) | b2i(s[i+3]));
            if (i < n) {
                unsigned v = 0;
                for (; i < n; ++i) v |= (unsigned)b2i(s[i]) << (6 - 2 * (i & 3));
                bases.back() = (char)v;
            }
        }
        qualities.clear();
        if (q.empty()) { width = missing; return; }
        std::array<size_t, 256> count{};
        for (unsigned char x : q) ++count[x];
        const unsigned mode = (unsigned)(std::max_element(count.begin(), count.end()) - count.begin());
        if (count[mode] == n) { low = (uint8_t)mode; width = 0; return; }
        low = 0;
        while (!count[low]) ++low;
        unsigned high = 255;
        while (!count[high]) --high;
        width = (uint8_t)std::bit_width(high - low);
        const size_t packed = (width * n + 7) / 8, mark = (n + 7) / 8;
        if (mark + n - count[mode] < packed) {
            width = mask;
            low = (uint8_t)mode;
            qualities.assign(mark + n - count[mode], 0);
            size_t next = mark;
            for (size_t i = 0; i < n; ++i) {
                if ((uint8_t)q[i] == low) continue;
                qualities[i >> 3] |= (char)(1u << (i & 7));
                qualities[next++] = q[i];
            }
        } else if (width == 8) qualities = q;
        else {
            qualities.resize(packed);
            unsigned used = 0, word = 0;
            size_t next = 0;
            for (unsigned char x : q) {
                word |= (unsigned)(x - low) << used;
                used += width;
                if (used >= 8) {
                    qualities[next++] = (char)word;
                    word >>= 8;
                    used -= 8;
                }
            }
            if (used) qualities[next] = (char)word;
        }
    }
    string seq() const {
        if (plain) return bases;
        static constexpr auto bytes = []() {
            std::array<std::array<char, 4>, 256> t{};
            for (int i = 0; i < 256; ++i)
                for (int j = 0; j < 4; ++j) t[i][j] = "ACGT"[(i >> (6 - 2 * j)) & 3];
            return t;
        }();
        string s(n, ' ');
        size_t i = 0;
        for (; i + 4 <= n; i += 4)
            std::memcpy(s.data() + i, bytes[(uint8_t)bases[i / 4]].data(), 4);
        if (i < n) std::memcpy(s.data() + i, bytes[(uint8_t)bases.back()].data(), n - i);
        return s;
    }
    string qual() const {
        if (width == missing) return {};
        if (width == 8) return qualities;
        string q(n, (char)low);
        if (width == mask) {
            size_t next = (n + 7) / 8;
            for (size_t i = 0; i < n; ++i)
                if ((uint8_t)qualities[i >> 3] & (1u << (i & 7))) q[i] = qualities[next++];
        } else if (width) {
            unsigned used = 0, word = 0;
            size_t next = 0;
            for (char& x : q) {
                if (used < width) {
                    word |= (unsigned)(uint8_t)qualities[next++] << used;
                    used += 8;
                }
                x = (char)(low + (word & ((1u << width) - 1)));
                word >>= width;
                used -= width;
            }
        }
        return q;
    }
    // Inputs are already normalized and tail-trimmed.
    void canonical(string& s, string& q, bool stranded) {
        if (!stranded) {
            string rc = revcomp(s);
            if (rc < s) {
                s.swap(rc);
                std::reverse(q.begin(), q.end());
                flip ^= 1;
                tail = -tail;
            }
        }
        pack(s, q);
    }
    static bool before(const Read& a, const Read& b) {
        if (a.n != b.n) return a.n > b.n;
        if (a.plain != b.plain) return a.seq() < b.seq();
        if (a.bases != b.bases) return a.bases < b.bases;
        if (a.width != b.width || a.low != b.low || a.qualities != b.qualities) return a.qual() < b.qual();
        if (a.tail != b.tail) return a.tail < b.tail;
        if (a.flip != b.flip) return a.flip < b.flip;
        return a.source < b.source;
    }
};

struct Timer {
    std::chrono::steady_clock::time_point t0 = std::chrono::steady_clock::now();
    double s() { return std::chrono::duration<double>(std::chrono::steady_clock::now() - t0).count(); }
};

// ---------------------------------------------------------------- seeds (open syncmers, reverse-complement symmetric)
// Packed A,C,G,T words occupy even/odd bit planes. These are exactly the
// per-base composition, homopolymer, dinucleotide and tandem tests, with
// no collision-prone fingerprint of the sequence being tested.
static inline bool complex_word(uint64_t f, int k, uint64_t mask) {
    constexpr uint64_t even = 0x5555555555555555ULL;
    const uint64_t pairs = mask & even;
    uint64_t diff = f ^ (f >> 2);
    uint64_t same = ~(diff | (diff >> 1)) & (pairs >> 2);
    uint64_t two = same & (same >> 2);
    if (two & (two >> 4) & (same >> 8)) return false;  // five equalities => run of six
    auto count = [](uint64_t x) {
        // x has one bit per two-bit letter. Sum into nibbles, bytes, then a word.
        constexpr uint64_t m = 0x3333333333333333ULL;
        x = (x & m) + ((x >> 2) & m);
        x = (x + (x >> 4)) & 0x0f0f0f0f0f0f0f0fULL;
        return (int)((x * 0x0101010101010101ULL) >> 56);
    };
    uint64_t a = f & pairs, b = (f >> 1) & pairs;
    int t = count(a & b), g = count(b) - t, c = count(a) - t;
    int mx = std::max(std::max(t, g), std::max(c, k - t - g - c));
    if (mx * 10 > k * 7) return false;
    // Each six-letter lookup covers five adjacent pairs. Overlap at the
    // final lookup is harmless because the aggregation is set union.
    static constexpr auto table = []() {
        std::array<uint16_t, 1 << 12> t{};
        for (int i = 0; i < (int)t.size(); ++i)
            for (int j = 0; j < 5; ++j) t[i] |= (uint16_t)(1u << ((i >> (j * 2)) & 15));
        return t;
    }();
    uint16_t dn = table[f >> (2 * (k - 6))];
    for (int j = 0; j < k - 6; j += 5) dn |= table[(f >> (2 * j)) & 4095];
    for (int j = 0; j < 4; ++j) dn &= (uint16_t)(dn - 1);
    if (!dn) return false;
    for (int p = 2; p <= 6 && k - p >= 6; ++p) {
        uint64_t d = f ^ (f >> (2 * p));
        uint64_t neq = (d | (d >> 1)) & (pairs >> (2 * p));
        if (!(neq & (neq - 1))) return false;
    }
    return true;
}

template<class Emit>
static void syncmers(const string& s, int k, int w, Emit emit) {
    const int n = (int)s.size();
    if (k < 7 || k > 31 || w < 1 || n < k) return;
    const int width = std::min(w, k - 5), sm = k - width + 1;
    const uint64_t mk = (1ULL << (2 * k)) - 1, ms = (1ULL << (2 * sm)) - 1;
    uint64_t f = 0, r = 0;
    int valid = 0;
    vector<uint64_t> sh(n);
    for (int i = 0; i < n; ++i) {
        int b = b2i(s[i]);
        if (b < 0) { f = r = valid = 0; continue; }
        f = ((f << 2) | (uint64_t)b) & mk;
        r = (r >> 2) | ((uint64_t)(3 - b) << (2 * (k - 1)));
        if (++valid >= sm) sh[i] = mix(std::min(f & ms, r >> (2 * (width - 1))));
        if (valid < k) continue;
        uint64_t mid = sh[i - (width - 1) / 2];
        int j = i - width + 1;
        for (; j <= i && sh[j] >= mid; ++j) {}
        if (j <= i || !complex_word(f, k, mk)) continue;
        emit(std::min(r, f), (uint32_t)(i - k + 1), (uint8_t)(r < f));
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

static inline void prepare_read(Read& r, string& s, string& q, bool stranded) {
    for (char& c : s) {
        int b = b2i(c);
        c = b >= 0 ? I2B[b] : 'N';
    }
    int ta = tail_len(s, 'A', true);
    int tt = stranded ? 0 : tail_len(s, 'T', false);
    if (ta + tt + 50 > (int)s.size()) return;
    if (q.size() != s.size()) q.clear();
    if (ta) {
        s.resize(s.size() - ta);
        if (!q.empty()) q.resize(s.size());
    }
    if (tt) {
        s.erase(0, tt);
        if (!q.empty()) q.erase(0, tt);
    }
    r.tail = stranded ? (ta > 0 ? 1 : 0) : ((ta > tt) ? 1 : (tt > ta ? -1 : 0));
    r.canonical(s, q, stranded);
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
#if (defined(__GNUC__) || defined(__clang__)) && defined(__x86_64__)
    vector<int16_t> scores;
    vector<char> target;
    // Z(i,j) = score(i,j) - GP*(i+j): both gaps have zero cost and
    // a diagonal earns MA-2*GP or MM-2*GP. All Z are nonnegative. Each
    // row is now a prefix maximum over independent diagonal/vertical
    // proposals. Traceback still prefers diagonal, horizontal, vertical.
    template<bool Fixed>
    __attribute__((target("avx2")))
    void scan(const char* q, int q0, const char* t, int t0, int dir, int band, int xdrop) {
        constexpr int V = 16;
        const int pitch = W + V;
        scores.resize(2 * (size_t)pitch);
        int16_t* P = scores.data();
        int16_t* R = P + pitch;
        std::fill_n(P, pitch, 0);
        target.resize(n + V);
        if (dir > 0) std::copy_n(t + t0, n, target.begin());
        else std::reverse_copy(t + t0 - n, t + t0, target.begin());
        std::fill_n(bt.data() + band, std::min(n, band) + 1, 3);
        bt[band] = 0;
        ri[0] = rj[0] = 0;
        const __m256i one = _mm256_set1_epi16(1);
        const __m256i two = _mm256_set1_epi16(2);
        const __m256i indices = _mm256_setr_epi16(0,1,2,3,4,5,6,7,8,9,10,11,12,13,14,15);
        const __m256i last = _mm256_set1_epi16(0x0f0e);
        const __m256i low = _mm256_set1_epi16(INT16_MIN);
        int best = 0;
        rows = 1;
        for (int i = 1; i <= m; ++i) {
            uint8_t* B = &bt[(size_t)i * W];
            const int left = std::max(0, band - i + 1), right = std::min(W - 1, n + band - i);
            int rb = NEG, rbj = -1;
            if (i <= band) {
                R[left - 1] = 0;
                B[left - 1] = 2;
                rb = i * GP;
                rbj = 0;
            }
            P[W] = 0;
            const __m256i a = _mm256_set1_epi16((uint8_t)(dir > 0 ? q[q0+i-1] : q[q0-i]));
            __m256i prior = _mm256_setzero_si256(), carry = prior, hi = low, pos = prior;
            for (int d = left; d <= right; d += V) {
                const int j = i - band + d;
                __m128i b = _mm_loadu_si128((const __m128i*)&target[j - 1]);
                __m256i eq = _mm256_cmpeq_epi16(a, _mm256_cvtepu8_epi16(b));
                __m256i gain = _mm256_blendv_epi8(_mm256_set1_epi16(MM-2*GP), _mm256_set1_epi16(MA-2*GP), eq);
                __m256i diag = _mm256_add_epi16(_mm256_loadu_si256((const __m256i*)(P+d)), gain);
                __m256i z = _mm256_max_epi16(_mm256_loadu_si256((const __m256i*)(P+d+1)), diag);
                z = _mm256_max_epi16(z, _mm256_slli_si256(z, 2));
                z = _mm256_max_epi16(z, _mm256_slli_si256(z, 4));
                z = _mm256_max_epi16(z, _mm256_slli_si256(z, 8));
                __m256i tails = _mm256_shuffle_epi8(z, last);
                z = _mm256_max_epi16(z, _mm256_max_epi16(carry, _mm256_permute2x128_si256(tails, tails, 0x08)));
                carry = _mm256_shuffle_epi8(_mm256_permute2x128_si256(z, z, 0x11), last);
                _mm256_storeu_si256((__m256i*)(R+d), z);
                __m256i hor = _mm256_alignr_epi8(z, _mm256_permute2x128_si256(prior, z, 0x21), 14);
                prior = z;
                __m256i code = _mm256_sub_epi16(two, _mm256_cmpeq_epi16(z, hor));
                code = _mm256_blendv_epi8(code, one, _mm256_cmpeq_epi16(z, diag));
                __m128i dir8 = _mm_packus_epi16(_mm256_castsi256_si128(code), _mm256_extracti128_si256(code,1));
                // The last store may spill into the next row's not-yet-used
                // padding. That row is computed afterwards; the allocation
                // includes a vector of padding after the final row.
                _mm_storeu_si128((__m128i*)(B+d), dir8);
                if constexpr (!Fixed) {
                    __m256i js = _mm256_add_epi16(indices, _mm256_set1_epi16(j));
                    __m256i pen = _mm256_mullo_epi16(_mm256_add_epi16(js, _mm256_set1_epi16(i)), _mm256_set1_epi16(GP));
                    __m256i v = _mm256_add_epi16(z, pen);
                    __m256i pad = _mm256_cmpgt_epi16(indices, _mm256_set1_epi16(right - d));
                    v = _mm256_blendv_epi8(v, low, pad);
                    pos = _mm256_blendv_epi8(pos, js, _mm256_cmpgt_epi16(v, hi));
                    hi = _mm256_max_epi16(v, hi);
                }
            }
            rows = i + 1;
            if constexpr (!Fixed) {
                if (left <= right) {
                    __m128i h = _mm_max_epi16(_mm256_castsi256_si128(hi), _mm256_extracti128_si256(hi,1));
                    // XOR maps descending signed values to ascending unsigned.
                    __m128i u = _mm_minpos_epu16(_mm_xor_si128(h, _mm_set1_epi16(0x7fff)));
                    int s = (int16_t)(_mm_extract_epi16(u,0) ^ 0x7fff);
                    if (s > rb) {
                        rb = s;
                        __m256i selected = _mm256_cmpeq_epi16(hi, _mm256_set1_epi16(rb));
                        pos = _mm256_blendv_epi8(_mm256_set1_epi16(-1),pos,selected);
                        __m128i j = _mm_min_epu16(_mm256_castsi256_si128(pos), _mm256_extracti128_si256(pos,1));
                        rbj = _mm_extract_epi16(_mm_minpos_epu16(j),0);
                    }
                }
                ri[i] = rb;
                rj[i] = rbj;
                best = std::max(best, rb);
                if (xdrop > 0 && rb < best - xdrop) break;
            }
            std::swap(P,R);
        }
    }
#endif
    // Only traceback uses old cells, and it needs their directions, not scores.
    template<bool Fixed = false>
    void ext(const char* q, int q0, int m_, const char* t, int t0, int n_, int dir, int band, int xdrop, bool cols = false) {
        m = m_;
        n = n_;
        lo = -band;
        W = 2 * band + 1;
        const size_t space = (size_t)(m + 1) * W + 16;
        if (bt.size() < space) bt.resize(space);
        ri.resize(m + 1);
        rj.resize(m + 1);
#if (defined(__GNUC__) || defined(__clang__)) && defined(__x86_64__)
        // Narrow integers only when both the largest attainable Z and
        // the gap-only score (including vector padding) fit exactly.
        if (!cols && n >= 16 && (int64_t)(MA-2*GP)*std::min(n,m) <= INT16_MAX &&
            -(int64_t)GP * ((int64_t)m+n+16) <= INT16_MAX && __builtin_cpu_supports("avx2")) {
            scan<Fixed>(q, q0, t, t0, dir, band, xdrop);
            return;
        }
#endif
        sc.resize(2 * (size_t)(W + 1));
        if (cols) {
            cj_s.assign(n + 1, NEG);
            cj_i.assign(n + 1, -1);
        }
        int* P = sc.data();
        int* R = P + W + 1;
        const int first_end = std::min(n, band);
        for (int j = 0; j <= first_end; ++j) {
            P[j + band] = GP * j;
            bt[j + band] = j ? 3 : 0;
            if (cols) { cj_s[j] = P[j + band]; cj_i[j] = 0; }
        }
        ri[0] = rj[0] = 0;
        rows = 1;
        int best = 0;
        for (int i = 1; i <= m; ++i) {
            uint8_t* B = &bt[(size_t)i * W];
            int left = std::max(0, band - i), right = std::min(W - 1, n + band - i);
            int rb = NEG, rbj = -1;
            if (i <= band) {
                R[left] = rb = i * GP;
                B[left++] = 2;
                rbj = 0;
            }
            // Within this interval the diagonal always exists; only at the
            // band edges can the horizontal or vertical predecessor be absent.
            P[W] = NEG;
            int prev = rb;
            char a = dir > 0 ? q[q0 + i - 1] : q[q0 - i];
            for (int d = left; d <= right; ++d) {
                const int j = i - band + d;
                const char c = dir > 0 ? t[t0 + j - 1] : t[t0 - j];
                const int diagonal = P[d] + (a == c ? MA : MM);
                const int horizontal = prev + GP, vertical = P[d + 1] + GP;
                int v = std::max(diagonal, std::max(horizontal, vertical));
                R[d] = prev = v;
                B[d] = v == diagonal ? 1 : (v == horizontal ? 3 : 2);
                if (v > rb) { rb = v; rbj = j; }
                if (cols && v > cj_s[j]) { cj_s[j] = v; cj_i[j] = i; }
            }
            ri[i] = rb;
            rj[i] = rbj;
            rows = i + 1;
            if (rb > best) best = rb;
            if (xdrop > 0 && rb < best - xdrop) break;
            std::swap(P, R);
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
                nxt[p] = -2;
            } else {
                nxt[tail[s]] = p;
                tail[s] = p;
            }
        }
        // A negative next still terminates a posting list. Values below -1
        // also encode -(r+1), where r consecutive words including this one
        // are all unique. The last occurrence of a repeated word stays -1.
        for (int i = n - 2; i >= 0; --i)
            if (nxt[i] == -2 && nxt[i+1] < -1) nxt[i] = nxt[i+1] - 1;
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
    vector<size_t> last;
    vector<double> f, prefix;
    vector<int> pv;
    vector<Cig> r1, r2;
};

static inline double gapcost(int g) {
    if (g <= 0) return 0;
    // min(g/2, 10 + log2(g)) crosses between 29 and 30 and stays logarithmic.
    if (g < 30) return 0.5 * g;
    return 10.0 + std::log2((double)g);
}

// D = minimum length of a structural (non-sequencing-error) gap. th = max tolerated error fraction in an aligned gap block
static void align_read(const string& q, const PG& pg, int D, double th, Ctx& cx, Aln& out, int stride = 1) {
    out = Aln();
    const string& S = pg.S;
    const int k = pg.k, n = (int)q.size();
    if (n < k || (int)S.size() < k) return;
    auto& A = cx.a;
    A.clear();
    // On a given diagonal hits arrive in increasing query order. Merge
    // their intervals immediately; only the resulting anchors need sorting.
    // Validate the index and the diagonal so a previous alignment's slots
    // can be left in place without clearing a template-length array.
    auto& last = cx.last;
    if (last.size() < q.size() + S.size()) last.resize(q.size() + S.size());
    auto hit = [&](int p, int t, int len) {
        size_t& x = last[(size_t)(n - p) + t];
        if (x < A.size() && A[x].t - A[x].q == t - p && p <= A[x].q + A[x].len)
            A[x].len = p + len - A[x].q;
        else {
            x = A.size();
            A.push_back({p, t, len});
        }
    };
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
        if (t < 0) continue;
        if (stride == 1 && pg.nxt[t] < -2) {
            // Every skipped word has exactly one hit and is on this
            // diagonal. At a mismatch or repetition resume the full scan.
            const int limit = std::min(n - i - 1, -pg.nxt[t] - 2);
            int z = 0;
            while (z < limit && q[i + z + 1] == S[t + k + z]) ++z;
            hit(p, t, k + z);
            for (int j = i + 1 + std::max(0, z-k); j <= i + z; ++j) f = (f << 2) | b2i(q[j]);
            f &= mk;
            i += z;
        } else {
            for (int c = 0; t >= 0 && c < 24; ++c, t = pg.nxt[t]) hit(p, t, k);
        }
    }
    if (A.empty()) return;
    std::sort(A.begin(), A.end(), [](const Anc& a, const Anc& b) {
        if (a.t != b.t) return a.t < b.t;
        return a.q < b.q;
    });
    const int na = (int)A.size();
    cx.f.resize(na);
    cx.prefix.resize(na);
    cx.pv.assign(na, -1);
    int bi = -1;
    double bs = 0;
    const int LB = std::min(na, 300);
    for (int i = 0; i < na; ++i) {
        double bst = A[i].len;
        int bp = -1;
        const Anc& x = A[i];
        for (int j = i - 1; j >= 0 && j >= i - LB; --j) {
            // Even a full-length extension with no gap cannot beat this score.
            // Predecessors are visited in decreasing order; ties never replace it.
            if (cx.prefix[j] + x.len <= bst) break;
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
        cx.prefix[i] = std::max(bs, bst);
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
            if (dq == dt) {
                int diff = 0;
                for (int z = 0; z < dq && diff < 2; ++z) diff += Q[q0 + z] != T[t0 + z];
                // Replacing one match by two gaps costs 8, a mismatch costs 5.
                if (diff <= 1 && !(dq >= D && diff > th * mx)) {
                    push(out.c, OM, dq + c2[x + 1].len);
                    continue;
                }
            }
            cx.d1.ext<true>(Q, q0, dq, T, t0, dt, 1, band, 0);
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
