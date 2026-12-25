// Exact, reusable sparse incidence table for oriented open syncmers.
#pragma once
#include "weft_lr_aligner.hpp"
#include <limits>
#include <memory>
#include <type_traits>

namespace wl {

// Split a bijective permutation of the canonical word into a radix bucket
// and a local key. The lower bits never stand in for the upper bits: for
// long words the remaining full suffix is compared before grouping.
struct SeedPlan {
    static constexpr int bits = 10, blocks = 1 << bits;
    struct Row {
        size_t start = 0;
        uint32_t count = 0, shared = 0;
    };
    vector<Row> rows;
    vector<std::array<size_t, blocks>> cursor;
    std::array<size_t, blocks> begin{}, end{};
    size_t slots = 0;
    int k, w, shift;
    uint64_t mask;
    uint64_t key(uint64_t word) const { return (word * 0x9e3779b97f4a7c15ULL) & mask; }
    // Contiguous stripes keep equal keys in read/position order independent
    // of scheduling. More stripes than workers amortize read length skew.
    template<class Seq>
    SeedPlan(size_t n, int threads, int k_, int w_, Seq seq)
        : rows(n), cursor(std::min(n, size_t(4) * threads)), k(k_), w(w_), shift(2*k - bits),
          mask((1ULL << (2*k)) - 1) {
#pragma omp parallel for schedule(dynamic, 1)
        for (size_t a = 0; a < cursor.size(); ++a) {
            auto& hist = cursor[a];
            hist.fill(0);
            size_t lo = a * n / cursor.size(), hi = (a + 1) * n / cursor.size();
            for (size_t i = lo; i < hi; ++i) {
                uint32_t nr = 0;
                syncmers(seq(i), k, w, [&](uint64_t word, uint32_t, uint8_t) {
                    ++hist[key(word) >> shift];
                    ++nr;
                });
                rows[i].count = nr;
            }
        }
        size_t pos = 0;
        for (auto& row : rows) { row.start = pos; pos += row.count; }
        for (int b = 0; b < blocks; ++b) {
            // Different radix workers must never update the same boundary word.
            slots = (slots + 63) & ~size_t(63);
            begin[b] = slots;
            for (auto& h : cursor) {
                size_t z = h[b];
                h[b] = slots;
                slots += z;
            }
            end[b] = slots;
        }
    }
    bool narrow() const {
        // A posting holds read index + strand. Two splitting passes at most
        // quadruple the number of reads; leave the all-ones value reserved.
        // Row ordinals and posting offsets also carry one strand bit.
        return slots <= UINT32_MAX / 2 && rows.size() <= UINT32_MAX / 8;
    }
};

// At rest: one group+position record per syncmer on the read side, one
// (read rank, orientation) word per occurrence on the posting side. A bit
// at the end of each posting list replaces an offset array the size of the
// vocabulary. One successor per word supports constant-time span lookup.
template<class Slot, class Pos = uint32_t>
struct SeedTable {
    static constexpr Slot absent = std::numeric_limits<Slot>::max();
    using Row = SeedPlan::Row;
    struct Hit {
        Slot group;
        uint32_t pr;
        bool operator<(const Hit& h) const {
            return group != h.group ? group < h.group : pr < h.pr;
        }
    };
    // Keep coordinates in their own stream: intersections usually need
    // only the group. The orientation travels with the ordinal while
    // sorting and with the group afterwards. Reserve both top codes for
    // private words so even their strand and position survive splitting.
    struct Hits {
        vector<Slot> key;
        vector<Pos> position;
        explicit Hits(size_t n) : key(n), position(n) {}
        size_t size() const { return key.size(); }
        Slot group(size_t i) const { return key[i] >> 1; }
        uint32_t pr(size_t i) const { return (uint32_t(position[i]) << 1) | (key[i] & 1); }
        Hit operator[](size_t i) const {
            Slot g = group(i);
            return {g == (absent >> 1) ? absent : g, pr(i)};
        }
        void set(size_t i, Hit h) {
            key[i] = (h.group << 1) | (h.pr & 1);
            position[i] = (Pos)(h.pr >> 1);
        }
    };
    vector<Row> rows;
    Hits hits;
    vector<Slot> post, successor;
    vector<uint64_t> ends;
    int k;
    size_t limit(Slot group) const {
        size_t b = group >> 6;
        uint64_t tail = ends[b] & (~uint64_t(0) << (group & 63));
        return tail ? (b << 6) + std::countr_zero(tail) + 1 : successor[b];
    }
    void sort_row(Row& row, vector<Hit>& buf) {
        buf.resize(row.count);
        for (size_t i = 0; i < row.count; ++i) buf[i] = hits[row.start + i];
        std::sort(buf.begin(), buf.end());
        for (size_t i = 0; i < row.count; ++i) hits.set(row.start + i, buf[i]);
        row.shared = row.count;
        while (row.shared && buf[row.shared - 1].group == absent) --row.shared;
    }
    template<class Seq>
    SeedTable(SeedPlan&& p, Seq seq) : rows(std::move(p.rows)),
          hits(rows.empty() ? 0 : rows.back().start + rows.back().count),
          post(p.slots, absent), ends((p.slots + 63) / 64), k(p.k) {
        const size_t n = rows.size();
        const bool wide = p.shift > 32;
        // A hit has no group until the sort. Use that field for the low
        // key and allocate a separate suffix only for long words.
        vector<uint32_t> high(wide ? hits.size() : 0);
#pragma omp parallel for schedule(dynamic, 1)
        for (size_t a = 0; a < p.cursor.size(); ++a) {
            auto& write = p.cursor[a];
            size_t lo = a * n / p.cursor.size(), hi = (a + 1) * n / p.cursor.size();
            for (size_t i = lo; i < hi; ++i) {
                size_t t = rows[i].start;
                syncmers(seq(i), k, p.w, [&](uint64_t word, uint32_t pos, uint8_t rev) {
                    const uint64_t h = p.key(word);
                    const size_t out = write[h >> p.shift]++;
                    if (wide) high[t] = (uint32_t)(h >> 32);
                    post[out] = ((Slot)t << 1) | rev;
                    hits.key[t] = (uint32_t)h;
                    hits.position[t++] = (Pos)pos;
                });
            }
        }
        vector<uint32_t> directory;
        {
            // Locate each hit's row by predecessor search in a short interval.
            directory.resize((hits.size() + 63) / 64 + 1, (uint32_t)n);
            size_t i = 0;
            for (size_t t = 0; t < hits.size(); t += 64) {
                while (i + 1 < n && rows[i + 1].start <= t) ++i;
                directory[t >> 6] = (uint32_t)i;
            }
        }
        auto rank = [&](size_t t) -> Slot {
            size_t i = directory[t >> 6];
            if (t < rows[i].start + rows[i].count) return (Slot)i;
            size_t j = std::min(n, (size_t)directory[(t >> 6) + 1] + 1);
            return (Slot)(std::upper_bound(rows.begin() + i, rows.begin() + j, t,
                       [](size_t x, const Row& y) { return x < y.start; }) - rows.begin() - 1);
        };
        struct Ticket { uint32_t key; Slot pos; };
#pragma omp parallel
        {
            vector<Ticket> tmp;
            vector<uint32_t> low;
#pragma omp for schedule(dynamic, 1)
            for (int b = 0; b < SeedPlan::blocks; ++b) {
                const size_t a = p.begin[b], stop = p.end[b];
                if (a == stop) continue;
                // Recycle the posting array as one of the two sort banks.
                tmp.resize(stop - a);
                low.resize(stop - a);
                for (size_t u = a; u < stop; ++u) low[u - a] = (uint32_t)hits.key[post[u] >> 1];
                for (int bit = 0; bit < std::min(32, p.shift); bit += 16) {
                    size_t x[256] = {}, y[256] = {};
                    for (size_t u = a; u < stop; ++u) {
                        ++x[(low[u - a] >> bit) & 255];
                        ++y[(low[u - a] >> (bit+8)) & 255];
                    }
                    size_t nx = 0, ny = a;
                    for (int j = 0; j < 256; ++j) {
                        size_t cx = x[j], cy = y[j];
                        x[j] = nx; nx += cx;
                        y[j] = ny; ny += cy;
                    }
                    for (size_t u = a; u < stop; ++u)
                        tmp[x[(low[u - a] >> bit) & 255]++] = {low[u - a], post[u]};
                    for (auto e : tmp) {
                        size_t pos = y[(e.key >> (bit+8)) & 255]++;
                        low[pos - a] = e.key;
                        post[pos] = e.pos;
                    }
                }
                size_t x = a;
                while (x < stop) {
                    size_t y = x + 1;
                    while (y < stop && low[y - a] == low[x - a]) ++y;
                    // Resolve any ties in the low word before retiring its high
                    // bits. The original ordinal breaks exact ties by position.
                    if (wide) {
                        for (size_t v = x + 1; v < y; ++v) {
                            if (high[post[v] >> 1] == high[post[x] >> 1]) continue;
                            std::sort(post.begin() + x, post.begin() + y, [&](Slot i, Slot j) {
                                Slot gi = high[i >> 1], gj = high[j >> 1];
                                return gi != gj ? gi < gj : i < j;
                            });
                            break;
                        }
                    }
                    while (x < y) {
                        size_t z = x + 1;
                        if (wide) {
                            while (z < y && high[post[z] >> 1] == high[post[x] >> 1]) ++z;
                        } else z = y;
                        if (z - x < 2) {
                            // Private words still contribute to the number of
                            // tests and survive here for fragment recounting.
                            hits.key[post[x] >> 1] = (absent - 1) | (post[x] & 1);
                            post[x] = absent;
                        } else {
                            for (size_t u = x; u < z; ++u) {
                                Slot t = post[u] >> 1, rev = post[u] & 1;
                                post[u] = (rank(t) << 1) | rev;
                                hits.key[t] = ((Slot)x << 1) | rev;
                            }
                            ends[(z - 1) >> 6] |= 1ULL << ((z - 1) & 63);
                        }
                        x = z;
                    }
                }
            }
        }
        vector<uint32_t>().swap(high);
        successor.resize(ends.size());
        Slot next = (Slot)post.size();
        for (size_t i = ends.size(); i-- > 0;) {
            successor[i] = next;
            if (ends[i]) next = (Slot)((i << 6) + std::countr_zero(ends[i]) + 1);
        }
#pragma omp parallel
        {
            vector<Hit> buf;
#pragma omp for schedule(dynamic, 256)
            for (size_t i = 0; i < rows.size(); ++i) sort_row(rows[i], buf);
        }
    }
    // A query position belongs to just one word. Its matching target
    // positions arrive consecutively and in increasing order, capped as
    // in match(). Enumerating the occupied query positions in bit order
    // therefore emits the entire chain input sorted and unique, without
    // sorting the hit pairs for each candidate. The buffer is per worker.
    static constexpr unsigned max_targets = 8;
    struct Ordered {
        struct Column { Pos t[max_targets]; unsigned n = 0; };
        vector<Column> by_pos;
        vector<uint64_t> bits;
        size_t blocks = 0;
        void reset(size_t length) {
            blocks = (length + 63) / 64;
            if (blocks > bits.size()) bits.resize(blocks);
            if (length > by_pos.size()) by_pos.resize(length);
        }
        void push_back(pair<int,int> p) {
            auto& c = by_pos[p.first];
            bits[p.first >> 6] |= 1ULL << (p.first & 63);
            c.t[c.n++] = (Pos)p.second;
        }
        void take(vector<pair<int,int>>& out) {
            out.clear();
            for (size_t b = 0; b < blocks; ++b) {
                for (uint64_t v = bits[b]; v; v &= v - 1) {
                    int q = (int)(64 * b + std::countr_zero(v));
                    auto& c = by_pos[q];
                    for (unsigned z = 0; z < c.n; ++z) out.emplace_back(q, c.t[z]);
                    c.n = 0;
                }
                bits[b] = 0;
            }
        }
    };
    // Emit an entire matching word, including any duplicates crossing a
    // vector boundary. Candidate selection sees the first orientation per
    // read, chaining the first eight occurrences in position order.
    template<class Output>
#if defined(__GNUC__) || defined(__clang__)
    [[gnu::always_inline]]
#endif
    void match(size_t& x, size_t& y, size_t ex, size_t ey, unsigned flip, int len,
               Output& h) const {
        const Slot u = hits.group(x);
        const size_t first = y;
        do { ++y; } while (y < ey && hits.group(y) == u);
        do {
            uint32_t pr = hits.pr(x++);
            int qp = flip ? len - int(pr >> 1) - k : int(pr >> 1);
            for (size_t t = first; t < std::min(y, first + max_targets); ++t) {
                uint32_t tp = hits.pr(t);
                if (((tp ^ pr) & 1) == flip) h.push_back({qp, (int)(tp >> 1)});
            }
        } while (x < ex && hits.group(x) == u);
    }
#if (defined(__GNUC__) || defined(__clang__)) && defined(__x86_64__)
    template<class Output>
    __attribute__((target("avx2")))
    void intersect(size_t& x, size_t& y, size_t ex, size_t ey, unsigned flip, int len,
                   Output& h) const {
        while (x + 8 <= ex && y + 8 <= ey) {
            // Runs of equal words need no cross-comparison.
            if (hits.group(x) == hits.group(y)) {
                do { match(x, y, ex, ey, flip, len, h); }
                while (x < ex && y < ey && hits.group(x) == hits.group(y));
                continue;
            }
            const size_t x0 = x, y0 = y;
            const auto a = _mm256_srli_epi32(_mm256_loadu_si256((const __m256i*)&hits.key[x]), 1);
            const auto b = _mm256_srli_epi32(_mm256_loadu_si256((const __m256i*)&hits.key[y]), 1);
            // Four rotations within each half, then swap halves. Each query
            // lane is compared against all eight target words exactly once.
            const auto c = _mm256_permute2x128_si256(b,b,1);
            auto z = _mm256_or_si256(_mm256_cmpeq_epi32(a,b), _mm256_cmpeq_epi32(a,c));
            z = _mm256_or_si256(z, _mm256_cmpeq_epi32(a,_mm256_shuffle_epi32(b,0x39)));
            z = _mm256_or_si256(z, _mm256_cmpeq_epi32(a,_mm256_shuffle_epi32(c,0x39)));
            z = _mm256_or_si256(z, _mm256_cmpeq_epi32(a,_mm256_shuffle_epi32(b,0x4e)));
            z = _mm256_or_si256(z, _mm256_cmpeq_epi32(a,_mm256_shuffle_epi32(c,0x4e)));
            z = _mm256_or_si256(z, _mm256_cmpeq_epi32(a,_mm256_shuffle_epi32(b,0x93)));
            z = _mm256_or_si256(z, _mm256_cmpeq_epi32(a,_mm256_shuffle_epi32(c,0x93)));
            unsigned mask = _mm256_movemask_ps(_mm256_castsi256_ps(z));
            while (mask) {
                x = x0 + std::countr_zero(mask);
                auto eq = _mm256_cmpeq_epi32(b,_mm256_set1_epi32((int)hits.group(x)));
                unsigned lanes = _mm256_movemask_ps(_mm256_castsi256_ps(eq));
                y = y0 + std::countr_zero(lanes);
                match(x,y,ex,ey,flip,len,h);
                if (x >= x0 + 8) break;
                mask &= ~0u << (x - x0);
            }
            // A word in the block with smaller maximum cannot match a
            // later block: equality at its boundary was handled above.
            Slot last_x = hits.group(x0 + 7), last_y = hits.group(y0 + 7);
            if (last_x <= last_y) x = std::max(x, x0 + 8);
            if (last_y <= last_x) y = std::max(y, y0 + 8);
        }
    }
#endif
    template<class Output>
    void anchors(size_t i, size_t j, unsigned flip, int len, Output& h) const {
        const Row& a = rows[i];
        const Row& b = rows[j];
        size_t x = a.start, y = b.start;
        const size_t ex = x + a.shared, ey = y + b.shared;
        if constexpr (std::is_same_v<Output, Ordered>) h.reset(len);
        else h.clear();
#if (defined(__GNUC__) || defined(__clang__)) && defined(__x86_64__)
        if constexpr (sizeof(Slot) == 4)
            if (__builtin_cpu_supports("avx2")) intersect(x,y,ex,ey,flip,len,h);
#endif
        while (x < ex && y < ey) {
            Slot u = hits.group(x), v = hits.group(y);
            if (u < v) { ++x; continue; }
            if (v < u) { ++y; continue; }
            match(x,y,ex,ey,flip,len,h);
        }
    }

    // A split only takes substrings and may reverse-complement them. With
    // odd syncmer widths the selection test is local to the k bases and
    // invariant under reverse complement, including tied minima. Thus every
    // child occurrence is an old occurrence, and no posting list can grow.
    vector<Slot> changed;
    void split(Read& left, Read& right, size_t right_begin, int original_flip) {
        Row r = rows[left.source];
        vector<Hit> a, b;
        const size_t end = r.start + r.count;
        for (size_t u = r.start; u < end; ++u) {
            Hit h = hits[u];
            if (h.group != absent && (u == r.start || h.group != hits[u-1].group))
                changed.push_back(h.group);
            size_t pos = h.pr >> 1;
            if (pos + k <= left.size()) {
                if (left.flip != original_flip)
                    h.pr = (uint32_t)((left.size() - pos - k) << 1) | ((h.pr ^ 1) & 1);
                a.push_back(h);
            } else if (pos >= right_begin) {
                pos -= right_begin;
                h.pr = (uint32_t)(pos << 1) | (h.pr & 1);
                if (right.flip != original_flip)
                    h.pr = (uint32_t)((right.size() - pos - k) << 1) | ((h.pr ^ 1) & 1);
                b.push_back(h);
            }
        }
        auto child = [&](Read& rd, size_t off, const vector<Hit>& v) {
            rd.source = rows.size();
            rows.push_back({off, (uint32_t)v.size(), 0});
            for (size_t z = 0; z < v.size(); ++z) hits.set(off + z, v[z]);
            vector<Hit> buf;
            sort_row(rows.back(), buf);
        };
        child(left, r.start, a);
        child(right, r.start + a.size(), b);
    }
    void reorder(vector<Read>& reads, size_t old_n) {
        vector<Slot> map(old_n, absent);
        vector<Row> new_rows(reads.size());
        vector<pair<Slot, Slot>> add;
        for (size_t i = 0; i < reads.size(); ++i) {
            size_t old = reads[i].source;
            reads[i].source = i;
            const Row& r = rows[old];
            new_rows[i] = r;
            if (old < old_n) map[old] = (Slot)i;
            else {
                for (size_t t = r.start; t < r.start + r.shared; ++t)
                    add.push_back({hits[t].group, ((Slot)i << 1) | (hits[t].pr & 1)});
            }
        }
        rows.swap(new_rows);
        // Surviving unsplit reads retain relative order including exact ties.
#pragma omp parallel for schedule(static)
        for (size_t u = 0; u < post.size(); ++u) {
            Slot x = post[u];
            if (x == absent) continue;
            Slot rank = map[x >> 1];
            post[u] = rank == absent ? absent : (rank << 1) | (x & 1);
        }
        std::sort(changed.begin(), changed.end());
        changed.erase(std::unique(changed.begin(), changed.end()), changed.end());
        std::stable_sort(add.begin(), add.end(), [](const auto& x, const auto& y) { return x.first < y.first; });
        size_t j = 0;
        for (Slot g : changed) {
            auto beg = post.begin() + g, end = post.begin() + limit(g);
            auto keep = std::remove(beg, end, absent), dst = keep;
            while (j < add.size() && add[j].first == g) *dst++ = add[j++].second;
            std::inplace_merge(beg, keep, dst, [](Slot x, Slot y) { return (x >> 1) < (y >> 1); });
            std::fill(dst, end, absent);
        }
        changed.clear();
    }
};
}  // namespace wl
