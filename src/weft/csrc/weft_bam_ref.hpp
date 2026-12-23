#pragma once
// WEFT: Streaming Native C++20/OpenMP Direct BGZF/BAM Reference-Guided Assembler
// - O(1)-RAM Pass-1 global library calibration (strandedness, library-wide splice-motif spectrum,
//   per-chromosome 1-kb unspliced coverage bins for local flanking background, read-length model)
// - On-demand .fai indexed FASTA reader (one chromosome at a time, zero full-genome RAM)
// - Streaming coordinate-ordered bundle-by-bundle Pass-2 assembly using exact paired-end pnext tracking
// - Post-validation connected-component re-partitioning (immune to chimeric read locus fusion)
// - Native NH multi-mapper fractional weighting, CG long-CIGAR (>65,535 ops), -G annotation guidance,
//   native C++ CB/UB UMI collapse, cross-cell NNLS phasing, and sparse cell-by-isoform matrix output.

#include <zlib.h>
#include <cstdint>
#include <cstring>
#include <cmath>
#include <algorithm>
#include <array>
#include <fstream>
#include <iomanip>
#include <map>
#include <numeric>
#include <queue>
#include <set>
#include <sstream>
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

struct BamReadRec {
    int32_t ref_id = -1;
    int32_t start = 0;
    int32_t end = 0;
    int32_t next_ref_id = -1;
    int32_t next_pos = -1;
    uint16_t flag = 0;
    uint16_t nh = 1;
    uint8_t mapq = 60;
    char strand = 0;  // '+', '-', or 0 (unknown)
    float err_rate = 0.005f;
    uint64_t qname_hash = 0;
    uint32_t cell_id = 0;     // 0 = untagged; >0 = interned CB id
    int32_t bam_pos = 0;      // raw 0-based BAM alignment start (monotonic even with leading N ops)
    uint64_t umi_bits = 0;    // 2-bit packed UMI (up to 32 bp)
    uint8_t umi_len = 0;      // 0 = no UB tag
    uint8_t bam_idx = 0;      // input BAM index (multi-channel hybrid separation)
    int32_t tlen = 0;         // BAM observed template length (for PE insert-size calibration)
    std::vector<std::pair<int32_t, int32_t>> exons;
    std::vector<std::pair<int32_t, int32_t>> introns;
};

struct RefAssembledTx {
    std::string transcript_id;
    std::string gene_id;
    std::string chrom;
    char strand = '.';
    std::vector<std::pair<int32_t, int32_t>> exons;  // 1-based inclusive [a, b]
    double abundance = 0.0;
    double tpm = 0.0;
    double delta_mdl = 0.0;
    bool phasing_certified = true;
    int n_unphased = 0;
    bool cross_cell_phased = false;
    std::unordered_map<uint32_t, double> cell_counts;
};

static inline char rc_base_c(char c) {
    switch (c) {
        case 'A': case 'a': return 'T';
        case 'C': case 'c': return 'G';
        case 'G': case 'g': return 'C';
        case 'T': case 't': case 'U': case 'u': return 'A';
        default: return 'N';
    }
}

static inline char up_base_c(char c) {
    if (c == 'u' || c == 'U') return 'T';
    if (c >= 'a' && c <= 'z') return static_cast<char>(c - 'a' + 'A');
    return c;
}

static inline uint64_t hash_str64(const char* s, size_t n) {
    uint64_t h = 14695981039346656037ULL;
    for (size_t i = 0; i < n; ++i) {
        h ^= static_cast<uint8_t>(s[i]);
        h *= 1099511628211ULL;
    }
    return h ? h : 1ULL;
}

static inline bool encode_umi_2bit(const char* s, size_t len, uint64_t& bits, uint8_t& out_len) {
    if (len == 0) { bits = 0; out_len = 0; return false; }
    uint64_t b = 0;
    uint8_t n_bases = 0;
    for (size_t i = 0; i < len && n_bases < 32; ++i) {
        if (s[i] == '-' || s[i] == '_' || s[i] == '+') continue;
        int v = base_to_2bit(s[i]);
        if (v < 0) { bits = 0; out_len = 0; return false; }
        b = (b << 2) | static_cast<uint64_t>(v);
        ++n_bases;
    }
    if (n_bases == 0) { bits = 0; out_len = 0; return false; }
    bits = b;
    out_len = n_bases;
    return true;
}

// On-demand .fai indexed FASTA reader (fetches one chromosome at a time, zero full-genome RAM)
class FaiFastaReader {
public:
    struct Entry {
        int64_t length = 0;
        int64_t offset = 0;
        int64_t line_blen = 0;
        int64_t line_len = 0;
    };
    std::string fasta_path;
    std::unordered_map<std::string, Entry> index;
    bool loaded = false;

    bool open(const std::string& path) {
        fasta_path = path;
        index.clear();
        loaded = false;
        if (path.empty()) return true;
        std::string fai_path = path + ".fai";
        std::ifstream f_fai(fai_path);
        if (f_fai) {
            std::string line;
            while (std::getline(f_fai, line)) {
                if (line.empty()) continue;
                std::istringstream iss(line);
                std::string name;
                Entry e;
                if (iss >> name >> e.length >> e.offset >> e.line_blen >> e.line_len) {
                    index[name] = e;
                }
            }
            if (!index.empty()) { loaded = true; return true; }
        }
        std::ifstream f_fa(path, std::ios::binary);
        if (!f_fa) return false;
        std::string line, cur_name;
        Entry cur{};
        bool have_cur = false;
        while (true) {
            std::streampos pos_before = f_fa.tellg();
            if (!std::getline(f_fa, line)) break;
            std::streampos pos_after = f_fa.tellg();
            int64_t raw_len = (pos_after >= 0) ? static_cast<int64_t>(pos_after - pos_before) : static_cast<int64_t>(line.size() + 1);
            size_t clean_len = line.size();
            while (clean_len > 0 && (line[clean_len - 1] == '\r' || line[clean_len - 1] == '\n')) --clean_len;
            if (clean_len > 0 && line[0] == '>') {
                if (have_cur) index[cur_name] = cur;
                size_t sp = 1;
                while (sp < clean_len && line[sp] != ' ' && line[sp] != '\t') ++sp;
                cur_name = line.substr(1, sp - 1);
                cur = Entry{};
                cur.offset = static_cast<int64_t>(pos_after);
                have_cur = true;
            } else if (have_cur && clean_len > 0) {
                if (cur.line_blen == 0) {
                    cur.line_blen = static_cast<int64_t>(clean_len);
                    cur.line_len = raw_len;
                }
                cur.length += static_cast<int64_t>(clean_len);
            }
        }
        if (have_cur) index[cur_name] = cur;
        loaded = !index.empty();
        return loaded;
    }

    bool fetch_chrom(const std::string& chrom, std::string& out) const {
        out.clear();
        if (!loaded) return false;
        auto it = index.find(chrom);
        if (it == index.end()) return false;
        const Entry& e = it->second;
        if (e.length <= 0) return true;
        std::ifstream f(fasta_path, std::ios::binary);
        if (!f) return false;
        f.seekg(e.offset);
        out.reserve(static_cast<size_t>(e.length));
        std::string line;
        while (static_cast<int64_t>(out.size()) < e.length && std::getline(f, line)) {
            if (!line.empty() && line[0] == '>') break;
            for (char c : line) {
                if (c != '\r' && c != '\n') out.push_back(up_base_c(c));
            }
        }
        if (static_cast<int64_t>(out.size()) > e.length) out.resize(static_cast<size_t>(e.length));
        return true;
    }
};

static inline bool get_dinuc_motif_code(
    const std::string* chrom_seq, int32_t s, int32_t e, char strand, std::string& out_m
) {
    if (!chrom_seq || s < 0 || e <= s + 4 || static_cast<size_t>(e) > chrom_seq->size()) return false;
    char d0 = (*chrom_seq)[s], d1 = (*chrom_seq)[s + 1];
    char a0 = (*chrom_seq)[e - 2], a1 = (*chrom_seq)[e - 1];
    out_m.resize(4);
    if (strand == '-') {
        out_m[0] = rc_base_c(a1); out_m[1] = rc_base_c(a0);
        out_m[2] = rc_base_c(d1); out_m[3] = rc_base_c(d0);
    } else {
        out_m[0] = d0; out_m[1] = d1; out_m[2] = a0; out_m[3] = a1;
    }
    return true;
}


// Streaming BGZF/BAM record reader (1 alignment at a time; supports CG long-CIGAR, MAPQ, NH, XS/ts, CB/UB, pnext)
class StreamingBamReader {
public:
    gzFile fp = nullptr;
    FILE* raw_fp = nullptr;
    bool use_mt_bgzf = false;
    bool raw_eof = false;
    std::vector<std::vector<uint8_t>> blk_data;
    size_t blk_idx = 0, blk_pos = 0;

    std::vector<std::string> ref_names;
    std::vector<int32_t> ref_lens;
    std::vector<uint8_t> rec_buf;
    bool eof_reached = false;
    int err_code = 0;

    bool refill_bgzf_batch() {
        blk_data.clear();
        blk_idx = 0; blk_pos = 0;
        if (!raw_fp || raw_eof) return false;
        constexpr size_t kBatchBlocks = 64;
        struct RawBlk { std::vector<uint8_t> comp; uint32_t isize; uint32_t crc; size_t pay_len; };
        std::vector<RawBlk> batch;
        batch.reserve(kBatchBlocks);
        while (batch.size() < kBatchBlocks) {
            uint8_t hdr[12];
            size_t nr = std::fread(hdr, 1, 12, raw_fp);
            if (nr == 0) { raw_eof = true; break; }
            // Strict BGZF header check: ID1=31, ID2=139, CM=8, FLG==0x04 (FEXTRA only)
            if (nr != 12 || hdr[0] != 0x1fu || hdr[1] != 0x8bu || hdr[2] != 8 || hdr[3] != 0x04u) {
                err_code = -6; raw_eof = true; return false;
            }
            uint16_t xlen = static_cast<uint16_t>(hdr[10]) | (static_cast<uint16_t>(hdr[11]) << 8);
            std::vector<uint8_t> extra(xlen);
            if (xlen > 0 && std::fread(extra.data(), 1, xlen, raw_fp) != xlen) {
                err_code = -6; raw_eof = true; return false;
            }
            int32_t bsize = -1;
            for (size_t k = 0; k + 4 <= xlen; ) {
                uint16_t slen = static_cast<uint16_t>(extra[k + 2]) | (static_cast<uint16_t>(extra[k + 3]) << 8);
                if (extra[k] == 66 && extra[k + 1] == 67 && slen == 2 && k + 6 <= xlen) {
                    bsize = static_cast<int32_t>(static_cast<uint16_t>(extra[k + 4]) | (static_cast<uint16_t>(extra[k + 5]) << 8));
                    break;
                }
                if (k + 4 + static_cast<size_t>(slen) > xlen) { err_code = -6; raw_eof = true; return false; }
                k += 4 + static_cast<size_t>(slen);
            }
            if (bsize < 0) { err_code = -6; raw_eof = true; return false; }
            size_t total_blk = static_cast<size_t>(bsize) + 1u;
            size_t header_sz = 12u + static_cast<size_t>(xlen);
            // Unsigned-underflow guard: require total_blk >= header_sz + 8 (at least CRC32 + ISIZE) and >= 26
            if (total_blk < header_sz + 8u || total_blk < 26u) { err_code = -6; raw_eof = true; return false; }
            size_t rem_sz = total_blk - header_sz;
            RawBlk rb;
            rb.comp.resize(rem_sz);
            if (std::fread(rb.comp.data(), 1, rem_sz, raw_fp) != rem_sz) {
                err_code = -6; raw_eof = true; return false;
            }
            rb.pay_len = rem_sz - 8u;
            std::memcpy(&rb.crc, rb.comp.data() + rb.pay_len, 4);
            std::memcpy(&rb.isize, rb.comp.data() + rb.pay_len + 4, 4);
            if (rb.isize > 65536u) { err_code = -6; raw_eof = true; return false; }
            if (rb.isize == 0) {
                // Validate empty BGZF block CRC (0) and continue scanning for trailing/concatenated blocks
                if (rb.crc != 0u) { err_code = -6; raw_eof = true; return false; }
                continue;
            }
            batch.push_back(std::move(rb));
        }
        if (batch.empty()) return false;
        size_t nb = batch.size();
        blk_data.resize(nb);
        int any_err = 0;
#pragma omp parallel for schedule(static) if(nb >= 4)
        for (size_t i = 0; i < nb; ++i) {
            const auto& rb = batch[i];
            std::vector<uint8_t> out(rb.isize);
            z_stream zs;
            std::memset(&zs, 0, sizeof(zs));
            zs.next_in = const_cast<Bytef*>(rb.comp.data());
            zs.avail_in = static_cast<uInt>(rb.pay_len);
            zs.next_out = out.data();
            zs.avail_out = static_cast<uInt>(rb.isize);
            if (inflateInit2(&zs, -MAX_WBITS) != Z_OK) {
#pragma omp atomic write
                any_err = 1;
                continue;
            }
            int zrc = inflate(&zs, Z_FINISH);
            uLong got_out = zs.total_out;
            uInt rem_in = zs.avail_in;
            inflateEnd(&zs);
            if (zrc != Z_STREAM_END || rem_in != 0 || got_out != rb.isize) {
#pragma omp atomic write
                any_err = 1;
                continue;
            }
            uLong crc = crc32(0L, out.data(), static_cast<uInt>(got_out));
            if (static_cast<uint32_t>(crc) != rb.crc) {
#pragma omp atomic write
                any_err = 1;
                continue;
            }
            blk_data[i] = std::move(out);
        }
        if (any_err) { err_code = -6; blk_data.clear(); return false; }
        return true;
    }

    size_t read_bytes(void* dst, size_t n) {
        if (!use_mt_bgzf) {
            uint8_t* p = static_cast<uint8_t*>(dst);
            size_t got = 0;
            while (got < n) {
                unsigned int chunk = static_cast<unsigned int>(std::min<size_t>(n - got, 1u << 28));
                int r = gzread(fp, p + got, chunk);
                if (r <= 0) break;
                got += static_cast<size_t>(r);
            }
            return got;
        }
        uint8_t* p = static_cast<uint8_t*>(dst);
        size_t got = 0;
        while (got < n) {
            if (blk_idx >= blk_data.size()) {
                if (!refill_bgzf_batch()) break;
            }
            const auto& b = blk_data[blk_idx];
            size_t avail = b.size() - blk_pos;
            if (avail == 0) { ++blk_idx; blk_pos = 0; continue; }
            size_t take = std::min(n - got, avail);
            std::memcpy(p + got, b.data() + blk_pos, take);
            got += take;
            blk_pos += take;
            if (blk_pos == b.size()) { ++blk_idx; blk_pos = 0; }
        }
        return got;
    }

    bool read_exact(void* dst, size_t n) { return read_bytes(dst, n) == n; }

    bool open(const std::string& path, int& out_rc) {
        close();
        out_rc = 0;
        err_code = 0;
        eof_reached = false;
        raw_eof = false;
        use_mt_bgzf = false;
        {
            std::ifstream raw_f(path, std::ios::binary | std::ios::ate);
            if (!raw_f) { out_rc = -2; return false; }
            std::streamoff fsz = raw_f.tellg();
            if (fsz < 2) { out_rc = -4; return false; }
            uint8_t hdr2[2] = {0, 0};
            raw_f.seekg(0);
            raw_f.read(reinterpret_cast<char*>(hdr2), 2);
            if (hdr2[0] != 0x1fu || hdr2[1] != 0x8bu) { out_rc = -4; return false; }
            if (fsz >= 16) {
                uint8_t bgzf_hdr[12] = {0};
                raw_f.seekg(0);
                raw_f.read(reinterpret_cast<char*>(bgzf_hdr), 12);
                if (bgzf_hdr[2] == 8 && bgzf_hdr[3] == 0x04u) {
                    uint16_t xlen = static_cast<uint16_t>(bgzf_hdr[10]) | (static_cast<uint16_t>(bgzf_hdr[11]) << 8);
                    bool has_bc = false;
                    if (fsz >= static_cast<std::streamoff>(12 + xlen)) {
                        std::vector<uint8_t> ex(xlen);
                        raw_f.read(reinterpret_cast<char*>(ex.data()), xlen);
                        for (size_t k = 0; k + 4 <= xlen; ) {
                            uint16_t slen = static_cast<uint16_t>(ex[k + 2]) | (static_cast<uint16_t>(ex[k + 3]) << 8);
                            if (ex[k] == 66 && ex[k + 1] == 67 && slen == 2 && k + 6 <= xlen) { has_bc = true; break; }
                            if (k + 4 + static_cast<size_t>(slen) > xlen) break;
                            k += 4 + static_cast<size_t>(slen);
                        }
                    }
                    if (has_bc) {
                        static const uint8_t kBgzfEof[28] = {
                            0x1f,0x8b,0x08,0x04,0x00,0x00,0x00,0x00,0x00,0xff,0x06,0x00,0x42,0x43,
                            0x02,0x00,0x1b,0x00,0x03,0x00,0x00,0x00,0x00,0x00,0x00,0x00,0x00,0x00
                        };
                        if (fsz < 28) { out_rc = -6; return false; }
                        uint8_t tail28[28] = {0};
                        raw_f.seekg(fsz - 28);
                        raw_f.read(reinterpret_cast<char*>(tail28), 28);
                        if (std::memcmp(tail28, kBgzfEof, 28) != 0) { out_rc = -6; return false; }
                        use_mt_bgzf = true;
                    }
                }
            }
        }
        if (use_mt_bgzf) {
            raw_fp = std::fopen(path.c_str(), "rb");
            if (!raw_fp) { out_rc = -2; return false; }
        } else {
            fp = gzopen(path.c_str(), "rb");
            if (!fp) { out_rc = -2; return false; }
            gzbuffer(fp, 1 << 20);
        }

        char magic[4];
        if (!read_exact(magic, 4) || std::memcmp(magic, "BAM\1", 4) != 0) {
            close(); out_rc = -4; return false;
        }
        constexpr uint32_t kMaxText = 512u << 20;
        constexpr int32_t kMaxRefs = 2000000;
        constexpr uint32_t kMaxName = 4096u;

        uint32_t l_text = 0;
        if (!read_exact(&l_text, 4) || l_text > kMaxText) { close(); out_rc = -6; return false; }
        if (l_text > 0) {
            std::vector<char> skip(std::min<size_t>(l_text, 1u << 20));
            size_t rem = l_text;
            while (rem > 0) {
                size_t ch = std::min(rem, skip.size());
                if (!read_exact(skip.data(), ch)) { close(); out_rc = -6; return false; }
                rem -= ch;
            }
        }
        int32_t n_ref = 0;
        if (!read_exact(&n_ref, 4) || n_ref < 0 || n_ref > kMaxRefs) { close(); out_rc = -6; return false; }
        ref_names.resize(static_cast<size_t>(n_ref));
        ref_lens.resize(static_cast<size_t>(n_ref));
        for (int32_t i = 0; i < n_ref; ++i) {
            uint32_t l_name = 0;
            if (!read_exact(&l_name, 4) || l_name == 0 || l_name > kMaxName) { close(); out_rc = -6; return false; }
            std::string rname(static_cast<size_t>(l_name), '\0');
            if (!read_exact(rname.data(), l_name)) { close(); out_rc = -6; return false; }
            while (!rname.empty() && rname.back() == '\0') rname.pop_back();
            int32_t l_ref = 0;
            if (!read_exact(&l_ref, 4)) { close(); out_rc = -4; return false; }
            ref_names[i] = std::move(rname);
            ref_lens[i] = l_ref;
        }
        rec_buf.resize(65536);
        return true;
    }

    void close() {
        if (fp) { gzclose(fp); fp = nullptr; }
        if (raw_fp) { std::fclose(raw_fp); raw_fp = nullptr; }
        blk_data.clear(); blk_idx = 0; blk_pos = 0;
    }
    ~StreamingBamReader() { close(); }

    bool next_read(
        BamReadRec& rec,
        const std::vector<int32_t>& local_to_global,
        const std::string& umi_tag,
        const std::string& cb_tag,
        std::unordered_map<std::string, uint32_t>* cb_intern,
        std::vector<std::string>* cb_names
    ) {
        constexpr uint32_t kMaxBlock = 64u << 20;
        while (!eof_reached && (fp || raw_fp)) {
            uint32_t block_size = 0;
            size_t nb = read_bytes(&block_size, 4);
            if (nb == 0) { eof_reached = true; return false; }
            if (nb != 4) { err_code = -6; eof_reached = true; return false; }
            if (block_size < 32 || block_size > kMaxBlock) { err_code = -6; eof_reached = true; return false; }
            size_t need = static_cast<size_t>(block_size) + 4096u;
            if (need > rec_buf.size()) rec_buf.resize(need);
            if (!read_exact(rec_buf.data(), static_cast<size_t>(block_size))) {
                err_code = -6; eof_reached = true; return false;
            }
            const uint8_t* p = rec_buf.data();
            int32_t l_ref_id = 0, pos = 0, l_seq = 0, l_next_ref = -1, l_next_pos = -1, l_tlen = 0;
            uint32_t bin_mq_nl = 0, flag_nc = 0;
            std::memcpy(&l_ref_id, p + 0, 4);
            std::memcpy(&pos, p + 4, 4);
            std::memcpy(&bin_mq_nl, p + 8, 4);
            std::memcpy(&flag_nc, p + 12, 4);
            std::memcpy(&l_seq, p + 16, 4);
            std::memcpy(&l_next_ref, p + 20, 4);
            std::memcpy(&l_next_pos, p + 24, 4);
            std::memcpy(&l_tlen, p + 28, 4);

            uint16_t flag = static_cast<uint16_t>(flag_nc >> 16);
            uint16_t n_cigar_op = static_cast<uint16_t>(flag_nc & 0xFFFFu);
            uint8_t l_read_name = static_cast<uint8_t>(bin_mq_nl & 0xFFu);
            uint8_t mapq = static_cast<uint8_t>((bin_mq_nl >> 8) & 0xFFu);

            if ((flag & 0x0B04u) != 0 || l_ref_id < 0 || pos < 0 ||
                static_cast<size_t>(l_ref_id) >= local_to_global.size()) continue;
            if (ref_lens[l_ref_id] > 0 && pos >= ref_lens[l_ref_id]) continue;

            size_t off = 32;
            if (off + l_read_name > block_size) continue;
            size_t qlen = l_read_name;
            while (qlen > 0 && p[off + qlen - 1] == 0) --qlen;
            uint64_t qh = (qlen > 0) ? hash_str64(reinterpret_cast<const char*>(p + off), qlen) : 0ULL;
            off += l_read_name;

            size_t cigar_off = off;
            if (off + static_cast<size_t>(n_cigar_op) * 4 > block_size) continue;
            off += static_cast<size_t>(n_cigar_op) * 4;

            size_t seq_bytes = static_cast<size_t>((l_seq + 1) / 2);
            size_t qual_bytes = static_cast<size_t>(l_seq);
            if (off + seq_bytes + qual_bytes > block_size) continue;
            off += seq_bytes + qual_bytes;

            char xs_tag = 0, ts_tag = 0;
            int32_t nm_val = -1;
            uint16_t nh_val = 1;
            uint64_t umi_b = 0;
            uint8_t umi_l = 0;
            uint32_t cid = 0;
            const uint8_t* cg_ptr = nullptr;
            uint32_t cg_cnt = 0;

            while (off + 3 <= block_size) {
                char t0 = static_cast<char>(p[off]);
                char t1 = static_cast<char>(p[off + 1]);
                char vt = static_cast<char>(p[off + 2]);
                off += 3;
                bool is_xs = (t0 == 'X' && t1 == 'S');
                bool is_ts = (t0 == 't' && t1 == 's');
                bool is_nm = (t0 == 'N' && t1 == 'M');
                bool is_nh = (t0 == 'N' && t1 == 'H');
                bool is_cg = (t0 == 'C' && t1 == 'G');
                bool is_ub = (umi_tag.size() == 2 && t0 == umi_tag[0] && t1 == umi_tag[1]);
                bool is_cb = (cb_tag.size() == 2 && t0 == cb_tag[0] && t1 == cb_tag[1]);

                auto set_int_tag = [&](int64_t v) {
                    if (is_nm) nm_val = static_cast<int32_t>(std::max<int64_t>(0, v));
                    else if (is_nh && v >= 1) nh_val = static_cast<uint16_t>(std::min<int64_t>(65535, v));
                };

                if (vt == 'A') {
                    if (off + 1 > block_size) break;
                    char v = static_cast<char>(p[off]); off += 1;
                    if (is_xs) xs_tag = v; else if (is_ts) ts_tag = v;
                } else if (vt == 'c') {
                    if (off + 1 > block_size) break;
                    int8_t v = static_cast<int8_t>(p[off]); off += 1; set_int_tag(v);
                } else if (vt == 'C') {
                    if (off + 1 > block_size) break;
                    uint8_t v = p[off]; off += 1; set_int_tag(v);
                } else if (vt == 's') {
                    if (off + 2 > block_size) break;
                    int16_t v = 0; std::memcpy(&v, p + off, 2); off += 2; set_int_tag(v);
                } else if (vt == 'S') {
                    if (off + 2 > block_size) break;
                    uint16_t v = 0; std::memcpy(&v, p + off, 2); off += 2; set_int_tag(v);
                } else if (vt == 'i') {
                    if (off + 4 > block_size) break;
                    int32_t v = 0; std::memcpy(&v, p + off, 4); off += 4; set_int_tag(v);
                } else if (vt == 'I') {
                    if (off + 4 > block_size) break;
                    uint32_t v = 0; std::memcpy(&v, p + off, 4); off += 4; set_int_tag(v);
                } else if (vt == 'f') {
                    if (off + 4 > block_size) break;
                    off += 4;
                } else if (vt == 'Z' || vt == 'H') {
                    size_t z_start = off;
                    while (off < block_size && p[off] != 0) ++off;
                    if (vt == 'Z') {
                        size_t zlen = off - z_start;
                        if (zlen == 1) {
                            char zv = static_cast<char>(p[z_start]);
                            if (zv == '+' || zv == '-') {
                                if (is_xs) xs_tag = zv; else if (is_ts) ts_tag = zv;
                            }
                        }
                        if (zlen > 0) {
                            if (is_ub) encode_umi_2bit(reinterpret_cast<const char*>(p + z_start), zlen, umi_b, umi_l);
                            else if (is_cb && cb_intern && cb_names) {
                                std::string cbs(reinterpret_cast<const char*>(p + z_start), zlen);
                                auto it = cb_intern->find(cbs);
                                if (it != cb_intern->end()) cid = it->second;
                                else {
                                    cid = static_cast<uint32_t>(cb_names->size() + 1);
                                    cb_names->push_back(cbs);
                                    (*cb_intern)[std::move(cbs)] = cid;
                                }
                            }
                        }
                    }
                    if (off < block_size) ++off;
                } else if (vt == 'B') {
                    if (off + 5 > block_size) break;
                    char sub = static_cast<char>(p[off]);
                    uint32_t cnt = 0; std::memcpy(&cnt, p + off + 1, 4);
                    off += 5;
                    size_t esz = (sub == 'c' || sub == 'C') ? 1 : ((sub == 's' || sub == 'S') ? 2 : 4);
                    if (static_cast<uint64_t>(cnt) * esz > block_size - off) break;
                    if (is_cg && (sub == 'I' || sub == 'i') && cnt > 0) { cg_ptr = p + off; cg_cnt = cnt; }
                    off += static_cast<size_t>(cnt) * esz;
                } else {
                    break;
                }
            }

            const uint8_t* use_cig_ptr = cg_ptr ? cg_ptr : (p + cigar_off);
            uint32_t use_cig_n = cg_ptr ? cg_cnt : static_cast<uint32_t>(n_cigar_op);

            rec.exons.clear();
            rec.introns.clear();
            int32_t cur = pos, blk_s = pos, aln_bp = 0;
            bool in_blk = false;
            for (uint32_t ci = 0; ci < use_cig_n; ++ci) {
                uint32_t cw = 0; std::memcpy(&cw, use_cig_ptr + static_cast<size_t>(ci) * 4, 4);
                uint32_t op = cw & 0xFu;
                int32_t len = static_cast<int32_t>(cw >> 4);
                if (op == 0 || op == 7 || op == 8) {
                    if (!in_blk) { blk_s = cur; in_blk = true; }
                    cur += len; aln_bp += len;
                } else if (op == 2) {
                    if (!in_blk) { blk_s = cur; in_blk = true; }
                    cur += len; aln_bp += len;
                } else if (op == 1) {
                    aln_bp += len;
                } else if (op == 3) {
                    if (len >= 1) {
                        if (in_blk && cur > blk_s) {
                            rec.exons.push_back({blk_s, cur});
                            rec.introns.push_back({cur, cur + len});
                        } else if (!rec.introns.empty() && rec.introns.back().second == cur) {
                            // Coalesce adjacent N operations cleanly so exons.size() == introns.size() + 1
                            rec.introns.back().second = cur + len;
                        }
                        cur += len; in_blk = false;
                    } else {
                        if (!in_blk) { blk_s = cur; in_blk = true; }
                        cur += len;
                    }
                }
            }
            if (in_blk && cur > blk_s) rec.exons.push_back({blk_s, cur});
            while (!rec.introns.empty() && rec.introns.size() >= rec.exons.size()) rec.introns.pop_back();
            if (rec.exons.empty()) continue;

            rec.ref_id = local_to_global[l_ref_id];
            rec.bam_pos = pos;
            rec.next_ref_id = (l_next_ref >= 0 && static_cast<size_t>(l_next_ref) < local_to_global.size()) ? local_to_global[l_next_ref] : -1;
            rec.next_pos = l_next_pos;
            rec.start = rec.exons.front().first;
            rec.end = rec.exons.back().second;
            if (ref_lens[l_ref_id] > 0 && rec.end > ref_lens[l_ref_id]) continue;
            rec.flag = flag;
            rec.nh = nh_val;
            rec.mapq = mapq;
            rec.qname_hash = qh;
            rec.cell_id = cid;
            rec.umi_bits = umi_b;
            rec.umi_len = umi_l;
            rec.tlen = l_tlen;

            double er = (nm_val >= 0 && aln_bp > 0) ? (static_cast<double>(nm_val) / static_cast<double>(aln_bp)) : 0.005;
            rec.err_rate = static_cast<float>(std::max(0.002, std::min(0.25, er)));

            char st = 0;
            if (xs_tag == '+' || xs_tag == '-') st = xs_tag;
            else if (ts_tag == '+' || ts_tag == '-') {
                bool is_rev = (flag & 0x10u) != 0;
                st = (ts_tag == '+') ? (is_rev ? '-' : '+') : (is_rev ? '+' : '-');
            }
            rec.strand = st;
            return true;
        }
        return false;
    }
};

struct LibraryCalibration {
    int se_mode = 3;
    int pe_mode = 3;
    double bg_density_per_bp = 0.0;
    double phi_lib = 0.05;
    double ret_intron_null = 0.05;
    double med_read_len_bp = 150.0;
    double med_long_read_len_bp = 0.0;
    std::unordered_map<std::string, double> global_motif_cnts;
    double global_motif_tot = 0.0;
    std::unordered_set<std::string> global_canon_motifs;
    int n_loci_est = 100;
    std::unordered_map<std::string, std::vector<uint32_t>> bins_by_chrom;
    std::unordered_map<std::string, std::vector<uint32_t>> bins_plus_by_chrom, bins_minus_by_chrom;
    std::unordered_map<std::string, std::vector<uint8_t>> spliced_mask_by_chrom;
    std::vector<ChannelModel> ch_models;  // 2*bi = unpaired/SE/long, 2*bi+1 = paired/PE
};

struct GuideAnnotation {
    bool active = false;
    std::unordered_map<std::string, std::set<std::tuple<char, int32_t, int32_t>>> introns_by_chrom;

    bool load_gtf(const std::string& path) {
        active = false;
        introns_by_chrom.clear();
        if (path.empty()) return true;
        std::ifstream ifs(path);
        if (!ifs) return false;
        struct TxEx { std::string chrom; char strand; std::vector<std::pair<int32_t, int32_t>> ex; };
        std::unordered_map<std::string, TxEx> txs;
        std::string line;
        while (std::getline(ifs, line)) {
            if (line.empty() || line[0] == '#') continue;
            size_t p1 = line.find('\t'); if (p1 == std::string::npos) continue;
            size_t p2 = line.find('\t', p1 + 1); if (p2 == std::string::npos) continue;
            size_t p3 = line.find('\t', p2 + 1); if (p3 == std::string::npos) continue;
            if (line.compare(p2 + 1, p3 - p2 - 1, "exon") != 0) continue;
            size_t p4 = line.find('\t', p3 + 1); if (p4 == std::string::npos) continue;
            size_t p5 = line.find('\t', p4 + 1); if (p5 == std::string::npos) continue;
            size_t p6 = line.find('\t', p5 + 1); if (p6 == std::string::npos) continue;
            size_t p7 = line.find('\t', p6 + 1); if (p7 == std::string::npos) continue;
            size_t p8 = line.find('\t', p7 + 1); if (p8 == std::string::npos) continue;
            std::string chrom = line.substr(0, p1);
            int32_t s1 = std::stoi(line.substr(p3 + 1, p4 - p3 - 1));
            int32_t e1 = std::stoi(line.substr(p4 + 1, p5 - p4 - 1));
            char st = (p7 > p6 + 1) ? line[p6 + 1] : '.';
            size_t ti = line.find("transcript_id", p8 + 1);
            if (ti == std::string::npos) continue;
            size_t q1 = line.find('"', ti);
            if (q1 == std::string::npos) continue;
            size_t q2 = line.find('"', q1 + 1);
            if (q2 == std::string::npos) continue;
            std::string tid = line.substr(q1 + 1, q2 - q1 - 1);
            auto& rec = txs[tid];
            if (rec.chrom.empty()) { rec.chrom = std::move(chrom); rec.strand = st; }
            rec.ex.push_back({s1 - 1, e1});
        }
        for (auto& kv : txs) {
            auto& ex = kv.second.ex;
            if (ex.size() < 2) continue;
            std::sort(ex.begin(), ex.end());
            auto& dst = introns_by_chrom[kv.second.chrom];
            for (size_t i = 0; i + 1 < ex.size(); ++i) {
                if (ex[i + 1].first > ex[i].second) dst.insert({kv.second.strand, ex[i].second, ex[i + 1].first});
            }
        }
        active = true;
        return true;
    }

    bool has_intron(const std::string& chrom, char strand, int32_t s, int32_t e) const {
        if (!active) return false;
        auto it = introns_by_chrom.find(chrom);
        if (it == introns_by_chrom.end()) return false;
        return it->second.count({strand, s, e}) > 0 || it->second.count({'.', s, e}) > 0;
    }
};

static std::vector<RefAssembledTx> assemble_component_ref_cpp(
    const std::string& chrom,
    char strand,
    int locus_idx,
    const std::vector<const BamReadRec*>& reads,
    const std::string* chrom_seq,
    const LibraryCalibration& cal,
    const GuideAnnotation& guide,
    bool use_umi,
    const std::set<std::pair<int32_t, int32_t>>& valid_introns,
    const std::map<std::pair<int32_t, int32_t>, std::pair<int32_t, int32_t>>& raw_to_snapped,
    const std::map<std::pair<int32_t, int32_t>, double>& intron_cnts,
    bool has_comp_bounds = false,
    int32_t comp_min = 0,
    int32_t comp_max = 0
) {
    (void)chrom_seq;
    (void)guide;
    if (reads.size() < 2) return {};
    double phi_disp = use_umi ? 0.0 : cal.phi_lib;

    struct CleanFrag {
        const BamReadRec* r;
        double r_weight;
        std::vector<std::pair<int32_t, int32_t>> blocks;
        std::vector<std::pair<int32_t, int32_t>> ivs;
    };
    std::vector<CleanFrag> clean_reads;
    clean_reads.reserve(reads.size());
    auto in_comp_window = [&](const std::vector<std::pair<int32_t, int32_t>>& blks) -> bool {
        if (!has_comp_bounds || blks.empty()) return true;
        int32_t fs = blks.front().first, fe = blks.back().second;
        return (fe > comp_min && fs < comp_max);
    };
    for (const auto* r : reads) {
        double p_uniq = (r->mapq == 255 || r->mapq >= 40) ? 1.0 : (1.0 - std::pow(10.0, -static_cast<double>(r->mapq) / 10.0));
        double rw = std::min(1.0 / static_cast<double>(std::max<uint16_t>(r->nh, 1)), p_uniq);
        if (rw <= 1e-6) continue;
        if (r->introns.empty()) {
            if (in_comp_window(r->exons)) clean_reads.push_back({r, rw, r->exons, {}});
            continue;
        }
        std::vector<std::pair<int32_t, int32_t>> cb, civ;
        cb.push_back(r->exons[0]);
        for (size_t i = 0; i < r->introns.size() && i + 1 < r->exons.size(); ++i) {
            auto iv_c = r->introns[i];
            auto it_s = raw_to_snapped.find(iv_c);
            auto sn = (it_s != raw_to_snapped.end()) ? it_s->second : iv_c;
            if (valid_introns.count(sn)) {
                cb.back().second = sn.first;
                auto nxt = r->exons[i + 1];
                nxt.first = sn.second;
                if (nxt.second > nxt.first) { cb.push_back(nxt); civ.push_back(sn); }
            } else {
                if (!cb.empty() && cb.back().second > cb.back().first && in_comp_window(cb))
                    clean_reads.push_back({r, rw, std::move(cb), std::move(civ)});
                cb.clear(); civ.clear();
                cb.push_back(r->exons[i + 1]);
            }
        }
        if (!cb.empty() && cb.back().second > cb.back().first && in_comp_window(cb))
            clean_reads.push_back({r, rw, std::move(cb), std::move(civ)});
    }
    if (clean_reads.size() < 2) return {};

    std::vector<std::pair<int32_t, int32_t>> cov_ev;
    cov_ev.reserve(clean_reads.size() * 4);
    for (const auto& cf : clean_reads) {
        for (const auto& bk : cf.blocks) {
            if (bk.second > bk.first) { cov_ev.push_back({bk.first, 1}); cov_ev.push_back({bk.second, -1}); }
        }
    }
    if (cov_ev.empty()) return {};
    std::sort(cov_ev.begin(), cov_ev.end()); // closing (-1) sorts before opening (+1) at equal coordinate

    std::vector<std::pair<int32_t, int32_t>> islands;
    int depth = 0, cur_s = -1;
    for (size_t i = 0; i < cov_ev.size(); ) {
        int32_t pos = cov_ev[i].first;
        while (i < cov_ev.size() && cov_ev[i].first == pos && cov_ev[i].second < 0) { depth += cov_ev[i].second; ++i; }
        if (depth < 1 && cur_s >= 0) {
            if (pos > cur_s) islands.push_back({cur_s, pos});
            cur_s = -1;
        }
        while (i < cov_ev.size() && cov_ev[i].first == pos) { depth += cov_ev[i].second; ++i; }
        if (depth >= 1 && cur_s < 0) cur_s = pos;
    }
    if (islands.empty()) return {};

    std::vector<int32_t> splice_cuts, valid_donors_v, valid_acceptors_v;
    double max_iv_cnt = 0.0;
    for (const auto& iv : valid_introns) {
        splice_cuts.push_back(iv.first); splice_cuts.push_back(iv.second);
        valid_donors_v.push_back(iv.first); valid_acceptors_v.push_back(iv.second);
        auto it = intron_cnts.find(iv);
        if (it != intron_cnts.end()) max_iv_cnt = std::max(max_iv_cnt, it->second);
    }
    std::sort(splice_cuts.begin(), splice_cuts.end());
    splice_cuts.erase(std::unique(splice_cuts.begin(), splice_cuts.end()), splice_cuts.end());
    std::sort(valid_donors_v.begin(), valid_donors_v.end());
    valid_donors_v.erase(std::unique(valid_donors_v.begin(), valid_donors_v.end()), valid_donors_v.end());
    std::sort(valid_acceptors_v.begin(), valid_acceptors_v.end());
    valid_acceptors_v.erase(std::unique(valid_acceptors_v.begin(), valid_acceptors_v.end()), valid_acceptors_v.end());

    auto nearest_within = [](const std::vector<int32_t>& vec, int32_t target, int32_t max_d) -> int32_t {
        if (vec.empty()) return target;
        auto it = std::lower_bound(vec.begin(), vec.end(), target);
        int32_t best = target, best_d = max_d + 1;
        if (it != vec.end() && std::abs(*it - target) < best_d) { best_d = std::abs(*it - target); best = *it; }
        if (it != vec.begin()) {
            auto prev = it; --prev;
            if (std::abs(*prev - target) < best_d) { best_d = std::abs(*prev - target); best = *prev; }
        }
        return best;
    };
    for (auto& isl : islands) {
        int32_t na = nearest_within(valid_acceptors_v, isl.first, 10);
        if (na < isl.second) isl.first = na;
        int32_t nd = nearest_within(valid_donors_v, isl.second, 10);
        if (nd > isl.first) isl.second = nd;
    }

    if (islands.size() >= 2) {
        std::unordered_map<uint64_t, std::vector<std::pair<int32_t, int32_t>>> q_spans;
        std::vector<std::pair<int32_t, int32_t>> bridges;
        for (const auto& cf : clean_reads) {
            if (((cf.r->flag & 0x1u) != 0) && !(cf.r->flag & 0x8u) && cf.r->qname_hash != 0)
                q_spans[cf.r->qname_hash].push_back({cf.blocks.front().first, cf.blocks.back().second});
            for (size_t bi = 0; bi + 1 < cf.blocks.size(); ++bi) {
                int32_t g0 = cf.blocks[bi].second, g1 = cf.blocks[bi + 1].first;
                if (g1 - g0 >= 10 && g1 - g0 <= 350) bridges.push_back({g0, g1});
            }
        }
        for (auto& kv : q_spans) {
            auto& sp = kv.second;
            if (sp.size() >= 2) {
                std::sort(sp.begin(), sp.end());
                if (sp.front().second < sp.back().first && sp.back().first - sp.front().second <= 350)
                    bridges.push_back({sp.front().second, sp.back().first});
            }
        }
        std::sort(bridges.begin(), bridges.end());
        struct BlkIdxRec { int32_t key; int32_t other; double w; };
        bool blk_idx_built = false;
        std::vector<BlkIdxRec> blk_by_end, blk_by_start;
        auto ensure_blk_idx = [&]() {
            if (blk_idx_built) return;
            blk_idx_built = true;
            size_t nb = 0;
            for (const auto& cf : clean_reads) nb += cf.blocks.size();
            blk_by_end.reserve(nb); blk_by_start.reserve(nb);
            for (const auto& cf : clean_reads) {
                for (const auto& bk : cf.blocks) {
                    blk_by_end.push_back({bk.second, bk.first, cf.r_weight});
                    blk_by_start.push_back({bk.first, bk.second, cf.r_weight});
                }
            }
            auto cmp_blk = [](const BlkIdxRec& a, const BlkIdxRec& b) {
                return (a.key != b.key) ? (a.key < b.key) : (a.other < b.other);
            };
            std::sort(blk_by_end.begin(), blk_by_end.end(), cmp_blk);
            std::sort(blk_by_start.begin(), blk_by_start.end(), cmp_blk);
        };
        std::vector<std::pair<int32_t, int32_t>> merged;
        merged.push_back(islands[0]);
        for (size_t idx = 1; idx < islands.size(); ++idx) {
            int32_t prev_e = merged.back().second, cur_a = islands[idx].first, gap = cur_a - prev_e;
            auto sc_it = std::lower_bound(splice_cuts.begin(), splice_cuts.end(), prev_e - 10);
            bool iv_in_gap = (sc_it != splice_cuts.end() && *sc_it <= cur_a + 10);
            if (!iv_in_gap && (gap <= 50 || (gap <= 350 && !bridges.empty()))) {
                bool bridged = false;
                if (gap <= 50) {
                    // Monotonic Poisson zero-touch test under continuous-exon null (alpha = 0.01):
                    // Under uniform flanking depth d_min and block length r_flank, expected reads touching
                    // a gap-bp hole is lam_touch = d_min * (1 + gap / r_flank); merge iff P(0) >= 0.01.
                    ensure_blk_idx();
                    double d_l = 0.0, d_r = 0.0, span_sum = 0.0, span_w = 0.0;
                    auto it_l = std::lower_bound(blk_by_end.begin(), blk_by_end.end(), prev_e - 10,
                        [](const BlkIdxRec& a, int32_t k) { return a.key < k; });
                    for (; it_l != blk_by_end.end() && it_l->key <= prev_e + 2; ++it_l) {
                        if (it_l->other < prev_e) {
                            d_l += it_l->w; span_sum += it_l->w * static_cast<double>(it_l->key - it_l->other); span_w += it_l->w;
                        }
                    }
                    auto it_r = std::lower_bound(blk_by_start.begin(), blk_by_start.end(), cur_a - 2,
                        [](const BlkIdxRec& a, int32_t k) { return a.key < k; });
                    for (; it_r != blk_by_start.end() && it_r->key <= cur_a + 10; ++it_r) {
                        if (it_r->other > cur_a) {
                            d_r += it_r->w; span_sum += it_r->w * static_cast<double>(it_r->other - it_r->key); span_w += it_r->w;
                        }
                    }
                    double d_min = std::min(d_l, d_r);
                    double r_flank = (span_w > 0.0) ? (span_sum / span_w) : std::max(cal.med_read_len_bp, 100.0);
                    double lam_touch = d_min * (1.0 + static_cast<double>(gap) / std::max(r_flank, 1.0));
                    if (std::exp(-lam_touch) >= 0.01) bridged = true;
                }
                if (!bridged) {
                    int n_br = 0;
                    auto bit = std::lower_bound(bridges.begin(), bridges.end(), std::make_pair(prev_e - 350, int32_t(-1)));
                    for (; bit != bridges.end() && bit->first <= prev_e + 20; ++bit) {
                        if (bit->second >= cur_a - 20) { if (++n_br >= 2) { bridged = true; break; } }
                    }
                }
                if (bridged) { merged.back().second = std::max(merged.back().second, islands[idx].second); continue; }
            }
            merged.push_back(islands[idx]);
        }
        islands = std::move(merged);
    }

    std::vector<std::pair<int32_t, int32_t>> raw_intervals;
    for (auto [ia, ib] : islands) {
        auto i0 = std::upper_bound(splice_cuts.begin(), splice_cuts.end(), ia);
        auto i1 = std::lower_bound(splice_cuts.begin(), splice_cuts.end(), ib);
        int32_t cur = ia;
        for (auto it = i0; it != i1; ++it) {
            if (*it > cur) raw_intervals.push_back({cur, *it});
            cur = *it;
        }
        if (ib > cur) raw_intervals.push_back({cur, ib});
    }
    if (raw_intervals.empty()) return {};

    int n_raw = static_cast<int>(raw_intervals.size());
    std::vector<double> seg_full(n_raw, 0.0), seg_ov(n_raw, 0.0), seg_full_long(n_raw, 0.0);
    std::vector<double> skip_w_long(n_raw, 0.0);
    bool any_long_in_comp = false;
    for (const auto& cf : clean_reads) {
        int32_t abp = 0; for (const auto& bk : cf.blocks) abp += (bk.second - bk.first);
        bool is_lr = ((cf.r->flag & 0x1u) == 0) && (abp >= 250);
        if (is_lr) any_long_in_comp = true;
        for (const auto& bk : cf.blocks) {
            auto it = std::lower_bound(raw_intervals.begin(), raw_intervals.end(), std::make_pair(bk.first, int32_t(-1)),
                [](const auto& a, const auto& b) { return a.second <= b.first; });
            for (int idx = static_cast<int>(it - raw_intervals.begin()); idx < n_raw; ++idx) {
                auto [ia, ib] = raw_intervals[idx];
                if (ia >= bk.second) break;
                int32_t ov = std::min(ib, bk.second) - std::max(ia, bk.first);
                if (ov > 0) {
                    int32_t ilen = ib - ia;
                    if (ov >= std::min(10, std::max(1, ilen / 2))) seg_ov[idx] += cf.r_weight;
                    if (ov >= static_cast<int32_t>(0.8 * ilen) || (bk.first <= ia && bk.second >= ib)) {
                        seg_full[idx] += cf.r_weight;
                        if (is_lr) seg_full_long[idx] += cf.r_weight;
                    }
                }
            }
        }
    }

    std::vector<double> skip_w_vec(n_raw, 0.0);
    {
        struct IvEv { int32_t pos; double delta; };
        std::vector<IvEv> evs;
        evs.reserve(valid_introns.size() * 2);
        for (const auto& iv : valid_introns) {
            auto it = intron_cnts.find(iv);
            double w = (it != intron_cnts.end()) ? it->second : 0.0;
            if (w > 0.0) { evs.push_back({iv.first, w}); evs.push_back({iv.second, -w}); }
        }
        std::sort(evs.begin(), evs.end(), [](const IvEv& a, const IvEv& b) { return a.pos < b.pos; });
        double cur_skip = 0.0;
        size_t ei = 0;
        for (int idx = 0; idx < n_raw; ++idx) {
            int32_t ia = raw_intervals[idx].first;
            while (ei < evs.size() && evs[ei].pos <= ia) { cur_skip += evs[ei].delta; ++ei; }
            skip_w_vec[idx] = std::max(0.0, cur_skip);
        }
        if (any_long_in_comp) {
            std::vector<IvEv> evl;
            for (const auto& cf : clean_reads) {
                int32_t abp = 0; for (const auto& bk : cf.blocks) abp += (bk.second - bk.first);
                if (((cf.r->flag & 0x1u) != 0) || abp < 250) continue;
                for (const auto& iv : cf.ivs) { evl.push_back({iv.first, cf.r_weight}); evl.push_back({iv.second, -cf.r_weight}); }
            }
            std::sort(evl.begin(), evl.end(), [](const IvEv& a, const IvEv& b) { return a.pos < b.pos; });
            double csl = 0.0; size_t el = 0;
            for (int idx = 0; idx < n_raw; ++idx) {
                int32_t ia = raw_intervals[idx].first;
                while (el < evl.size() && evl[el].pos <= ia) { csl += evl[el].delta; ++el; }
                skip_w_long[idx] = std::max(0.0, csl);
            }
        }
    }

    std::unordered_set<int32_t> donor_set(valid_donors_v.begin(), valid_donors_v.end());
    std::unordered_set<int32_t> acc_set(valid_acceptors_v.begin(), valid_acceptors_v.end());
    std::vector<std::pair<int32_t, int32_t>> kept;
    for (int idx = 0; idx < n_raw; ++idx) {
        auto [ia, ib] = raw_intervals[idx];
        bool is_canon_ex = (donor_set.count(ib) > 0 || acc_set.count(ia) > 0);
        if (is_canon_ex) {
            if (seg_ov[idx] >= 1.0) kept.push_back({ia, ib});
            continue;
        }
        double skip_w = skip_w_vec[idx];
        if (skip_w > 0.0) {
            double cov_s = seg_full[idx];
            if (cov_s < 2.0) continue;
            double ret_null = cal.ret_intron_null;
            bool keep_all = local_channel_mdl_branch_test(cov_s, cov_s + skip_w, ret_null, std::max(phi_disp, 0.05), 2, std::max(n_raw, 1));
            bool keep_lr = (any_long_in_comp && seg_full_long[idx] >= 2.0 &&
                            local_channel_mdl_branch_test(seg_full_long[idx], seg_full_long[idx] + skip_w_long[idx], ret_null, std::max(phi_disp, 0.05), 2, std::max(n_raw, 1)));
            if (!keep_all && !keep_lr) continue;
            kept.push_back({ia, ib});
        } else if (seg_ov[idx] >= 1.0) {
            if (valid_introns.empty() || seg_ov[idx] >= std::max(1.0, 0.01 * max_iv_cnt))
                kept.push_back({ia, ib});
        }
    }
    if (kept.empty()) return {};
    if (strand == '-') std::reverse(kept.begin(), kept.end());
    int n_nodes = static_cast<int>(kept.size());

    std::vector<std::pair<int32_t, int>> kept_by_start(n_nodes);
    for (int i = 0; i < n_nodes; ++i) kept_by_start[i] = {kept[i].first, i};
    std::sort(kept_by_start.begin(), kept_by_start.end());

    auto map_blocks = [&](const std::vector<std::pair<int32_t, int32_t>>& blks) -> std::vector<int> {
        std::vector<int> nodes;
        for (const auto& bk : blks) {
            auto it = std::lower_bound(kept_by_start.begin(), kept_by_start.end(), std::make_pair(bk.first, -1));
            if (it != kept_by_start.begin()) {
                auto prev = it; --prev;
                if (kept[prev->second].second > bk.first) it = prev;
            }
            for (; it != kept_by_start.end(); ++it) {
                int nid = it->second;
                auto [ia, ib] = kept[nid];
                if (ia >= bk.second) break;
                int32_t ov = std::min(ib, bk.second) - std::max(ia, bk.first);
                if (ov > 0 && ov >= std::min(5, std::max(1, (ib - ia) / 2))) nodes.push_back(nid);
            }
        }
        std::sort(nodes.begin(), nodes.end());
        nodes.erase(std::unique(nodes.begin(), nodes.end()), nodes.end());
        return nodes;
    };

    struct RawMeuRec {
        std::vector<int> path, mate_path;
        double weight = 1.0;
        int32_t start_bp = 0, end_bp = 0;
        float err_rate = 0.005f;
        uint32_t cell_id = 0;
        uint64_t umi_bits = 0;
        uint8_t umi_len = 0;
        bool is_single_mol_long = false;
        uint8_t channel_id = 0;
    };

    using PeFrag = std::tuple<std::vector<int>, const BamReadRec*, double>;
    struct PeItem { uint64_t qh; PeFrag f; };
    std::vector<PeItem> pe_flat;
    std::vector<RawMeuRec> raw_meus;
    raw_meus.reserve(clean_reads.size() / 2 + 16);
    pe_flat.reserve(clean_reads.size());
    for (const auto& cf : clean_reads) {
        auto p = map_blocks(cf.blocks);
        if (p.empty()) continue;
        bool is_paired = ((cf.r->flag & 0x1u) != 0) && ((cf.r->flag & 0x8u) == 0);
        if (is_paired && cf.r->qname_hash != 0) {
            pe_flat.push_back({cf.r->qname_hash, {std::move(p), cf.r, cf.r_weight}});
        } else {
            int32_t aln_bp = 0;
            for (const auto& bk : cf.blocks) aln_bp += (bk.second - bk.first);
            bool sml = ((cf.r->flag & 0x1u) == 0) && (aln_bp >= 250) && ((cf.r->end - cf.r->start) >= 300);
            raw_meus.push_back({std::move(p), {}, cf.r_weight, cf.r->start, cf.r->end, cf.r->err_rate,
                                cf.r->cell_id, cf.r->umi_bits, cf.r->umi_len, sml, static_cast<uint8_t>(std::min<int>(254, 2 * cf.r->bam_idx))});
        }
    }
    double clean_sum_e = 0.0;
    size_t n_clean_reads = clean_reads.size();
    for (const auto& cf : clean_reads) clean_sum_e += static_cast<double>(cf.r->err_rate);
    std::vector<CleanFrag>().swap(clean_reads);
    std::stable_sort(pe_flat.begin(), pe_flat.end(), [](const PeItem& a, const PeItem& b) { return a.qh < b.qh; });
    auto emit_unpaired = [&](const PeFrag& f) {
        const auto* r0 = std::get<1>(f);
        raw_meus.push_back({std::get<0>(f), {}, std::get<2>(f), r0->start, r0->end,
                            r0->err_rate, r0->cell_id, r0->umi_bits, r0->umi_len, false,
                            static_cast<uint8_t>(std::min<int>(254, 2 * r0->bam_idx))});
    };
    auto pair_is_compat = [](const std::vector<int>& u, const std::vector<int>& v) -> bool {
        const auto& p1 = (v < u) ? v : u;
        const auto& p2 = (v < u) ? u : v;
        if (p1.back() < p2.front()) return true;
        int jpos = -1;
        for (size_t k_i = 0; k_i < p1.size(); ++k_i) {
            if (p1[k_i] == p2.front()) { jpos = static_cast<int>(k_i); break; }
        }
        if (jpos < 0) return false;
        for (size_t k_i = 0; k_i + static_cast<size_t>(jpos) < p1.size() && k_i < p2.size(); ++k_i) {
            if (p1[static_cast<size_t>(jpos) + k_i] != p2[k_i]) return false;
        }
        return true;
    };
    auto emit_pair = [&](const PeFrag* frag_a, const PeFrag* frag_b) {
        if (std::get<0>(*frag_b) < std::get<0>(*frag_a)) std::swap(frag_a, frag_b);
        const auto& p1 = std::get<0>(*frag_a);
        const auto& p2 = std::get<0>(*frag_b);
        const auto* r0 = std::get<1>(*frag_a);
        const auto* r1 = std::get<1>(*frag_b);
        double w_m = std::min(std::get<2>(*frag_a), std::get<2>(*frag_b));
        int32_t sb = std::min(r0->start, r1->start);
        int32_t eb = std::max(r0->end, r1->end);
        float er = std::min(r0->err_rate, r1->err_rate);
        uint32_t cid = r0->cell_id ? r0->cell_id : r1->cell_id;
        uint64_t ub = r0->umi_len ? r0->umi_bits : r1->umi_bits;
        uint8_t ul = r0->umi_len ? r0->umi_len : r1->umi_len;
        if (p1.back() >= p2.front()) {
            int jpos = -1;
            for (size_t k_i = 0; k_i < p1.size(); ++k_i) if (p1[k_i] == p2.front()) { jpos = static_cast<int>(k_i); break; }
            bool compat = (jpos >= 0);
            if (compat) {
                for (size_t k_i = 0; k_i + static_cast<size_t>(jpos) < p1.size() && k_i < p2.size(); ++k_i)
                    if (p1[static_cast<size_t>(jpos) + k_i] != p2[k_i]) { compat = false; break; }
            }
            if (compat) {
                std::vector<int> comb(p1.begin(), p1.begin() + jpos);
                comb.insert(comb.end(), p2.begin(), p2.end());
                raw_meus.push_back({std::move(comb), {}, w_m, sb, eb, er, cid, ub, ul, false, static_cast<uint8_t>(std::min<int>(255, 2 * r0->bam_idx + 1))});
            } else {
                emit_unpaired(*frag_a);
                emit_unpaired(*frag_b);
            }
        } else {
            raw_meus.push_back({p1, p2, w_m, sb, eb, er, cid, ub, ul, false, static_cast<uint8_t>(std::min<int>(255, 2 * r0->bam_idx + 1))});
        }
    };
    const size_t n_single_meus = raw_meus.size();
    std::vector<const BamReadRec*> rec_ptrs;
    std::vector<std::vector<PeFrag>> by_rec;
    for (size_t gi0 = 0; gi0 < pe_flat.size(); ) {
        size_t gi1 = gi0 + 1;
        while (gi1 < pe_flat.size() && pe_flat[gi1].qh == pe_flat[gi0].qh) ++gi1;
        if (gi1 - gi0 == 1) {
            emit_unpaired(pe_flat[gi0].f);
            gi0 = gi1;
            continue;
        }
        // Zero-allocation fast path for the ~99% common 2-entry read-pair case
        if (gi1 - gi0 == 2) {
            if (std::get<1>(pe_flat[gi0].f) != std::get<1>(pe_flat[gi0 + 1].f)) {
                emit_pair(&pe_flat[gi0].f, &pe_flat[gi0 + 1].f);
            } else {
                emit_unpaired(pe_flat[gi0].f);
                if (std::get<0>(pe_flat[gi0 + 1].f) != std::get<0>(pe_flat[gi0].f)) {
                    emit_unpaired(pe_flat[gi0 + 1].f);
                }
            }
            gi0 = gi1;
            continue;
        }
        rec_ptrs.clear();
        for (auto& v : by_rec) v.clear();
        size_t n_rec = 0;
        for (size_t gix = gi0; gix < gi1; ++gix) {
            auto& item = pe_flat[gix].f;
            const BamReadRec* rp = std::get<1>(item);
            size_t ridx = n_rec;
            for (size_t k = 0; k < n_rec; ++k) {
                if (rec_ptrs[k] == rp) { ridx = k; break; }
            }
            if (ridx == n_rec) {
                rec_ptrs.push_back(rp);
                if (n_rec == by_rec.size()) by_rec.emplace_back();
                ++n_rec;
            }
            bool dup = false;
            for (const auto& ex : by_rec[ridx]) {
                if (std::get<0>(ex) == std::get<0>(item)) { dup = true; break; }
            }
            if (!dup) by_rec[ridx].push_back(std::move(item));
        }
        if (n_rec != 2) {
            for (size_t ri = 0; ri < n_rec; ++ri) {
                for (const auto& item : by_rec[ri]) emit_unpaired(item);
            }
            gi0 = gi1;
            continue;
        }
        size_t best_k[2] = {0, 0};
        auto pair_better = [&](size_t i0, size_t j0, size_t bi0, size_t bj0) -> bool {
            const auto& a = std::get<0>(by_rec[0][i0]);
            const auto& b = std::get<0>(by_rec[1][j0]);
            const auto& ba = std::get<0>(by_rec[0][bi0]);
            const auto& bb = std::get<0>(by_rec[1][bj0]);
            bool c_cur = pair_is_compat(a, b), c_bst = pair_is_compat(ba, bb);
            if (c_cur != c_bst) return c_cur;
            auto node_gap = [](const std::vector<int>& u, const std::vector<int>& v) -> int {
                if (u.back() >= v.front() && v.back() >= u.front()) return 0;
                return (u.back() < v.front()) ? (v.front() - u.back()) : (u.front() - v.back());
            };
            int g_cur = node_gap(a, b), g_bst = node_gap(ba, bb);
            if (g_cur != g_bst) return g_cur < g_bst;
            size_t l_cur = a.size() + b.size(), l_bst = ba.size() + bb.size();
            if (l_cur != l_bst) return l_cur > l_bst;
            const auto& c_lo = (a < b) ? a : b;
            const auto& c_hi = (a < b) ? b : a;
            const auto& b_lo = (ba < bb) ? ba : bb;
            const auto& b_hi = (ba < bb) ? bb : ba;
            if (c_lo != b_lo) return c_lo < b_lo;
            return c_hi < b_hi;
        };
        for (size_t i0 = 0; i0 < by_rec[0].size(); ++i0) {
            for (size_t j0 = 0; j0 < by_rec[1].size(); ++j0) {
                if ((i0 != 0 || j0 != 0) && pair_better(i0, j0, best_k[0], best_k[1])) {
                    best_k[0] = i0;
                    best_k[1] = j0;
                }
            }
        }
        emit_pair(&by_rec[0][best_k[0]], &by_rec[1][best_k[1]]);
        for (int g = 0; g < 2; ++g) {
            for (size_t k = 0; k < by_rec[g].size(); ++k) {
                if (k != best_k[g]) emit_unpaired(by_rec[g][k]);
            }
        }
        gi0 = gi1;
    }
    std::vector<PeItem>().swap(pe_flat);

    if (raw_meus.empty()) return {};

    std::vector<RawMeuRec> dedup_meus;
    bool locus_has_umi = false;
    if (use_umi) {
        for (const auto& m : raw_meus) if (m.umi_len > 0) { locus_has_umi = true; break; }
    }
    if (locus_has_umi) {
        // Returns 0 if disjoint/empty, +1 if overlapping & compatible, -1 if conflicting.
        auto paths_rel = [](const std::vector<int>& a, const std::vector<int>& b) -> int {
            if (a.empty() || b.empty()) return 0;
            if (a == b) return 1;
            const auto& first = (a.front() <= b.front()) ? a : b;
            const auto& second = (a.front() <= b.front()) ? b : a;
            if (first.back() < second.front()) return 0;
            int jp = -1;
            for (size_t i = 0; i < first.size(); ++i) if (first[i] == second.front()) { jp = static_cast<int>(i); break; }
            if (jp < 0) return -1;
            for (size_t i = 0; i + static_cast<size_t>(jp) < first.size() && i < second.size(); ++i)
                if (first[static_cast<size_t>(jp) + i] != second[i]) return -1;
            return 1;
        };
        // Paired records arrive in read-name order, so no step below may depend on which record of a UMI comes first.
        // Components without paired records keep BAM order, and with it their existing first-record behaviour.
        const bool has_pe = raw_meus.size() > n_single_meus;
        // On an unstranded locus the contig orientation decides which mate fills `path`, so both mates count there.
        const bool both_mates = has_pe && strand == '.';
        auto path_len = [&](const RawMeuRec* r) { return both_mates ? std::max(r->path.size(), r->mate_path.size()) : r->path.size(); };
        using WeightedRec = std::pair<const RawMeuRec*, uint64_t>;
        auto tied_longest_weighted = [&](const std::vector<const RawMeuRec*>& recs) {
            std::vector<const RawMeuRec*> tmp;
            size_t best_len = 0;
            for (const auto* r : recs) {
                const size_t len = path_len(r);
                if (tmp.empty() || len > best_len) { best_len = len; tmp.assign(1, r); }
                else if (len == best_len) tmp.push_back(r);
            }
            std::sort(tmp.begin(), tmp.end(), [&](const RawMeuRec* x, const RawMeuRec* y) {
                return both_mates ? std::tie(x->path, x->mate_path) < std::tie(y->path, y->mate_path)
                                  : x->path < y->path;
            });
            std::vector<WeightedRec> out;
            for (size_t i = 0, j = 0; i < tmp.size(); i = j) {
                while (j < tmp.size() && (both_mates
                        ? (tmp[j]->path == tmp[i]->path && tmp[j]->mate_path == tmp[i]->mate_path)
                        : (tmp[j]->path == tmp[i]->path))) ++j;
                out.emplace_back(tmp[i], static_cast<uint64_t>(j - i));
            }
            return out;
        };
        // Require a strict majority of overlapping tied-longest evidence to be compatible (or zero conflicts if disjoint),
        // keeping compatibility symmetric/order-invariant without letting a rare noisy read block deep-family merges.
        auto recs_compat = [&](const std::vector<WeightedRec>& a_tied, const std::vector<const RawMeuRec*>& b_recs) -> bool {
            auto b_tied = tied_longest_weighted(b_recs);
            uint64_t n_support = 0, n_conflict = 0;
            for (const auto& [x, cx] : a_tied) for (const auto& [y, cy] : b_tied) {
                const uint64_t w = cx * cy;
                int r0 = paths_rel(x->path, y->path);
                if (!both_mates) {
                    if (r0 < 0) n_conflict += w;
                    else if (r0 > 0) n_support += w;
                } else {
                    int r1 = paths_rel(x->path, y->mate_path);
                    int r2 = paths_rel(x->mate_path, y->path);
                    int r3 = paths_rel(x->mate_path, y->mate_path);
                    if (r0 < 0 || r1 < 0 || r2 < 0 || r3 < 0) n_conflict += w;
                    else if (r0 > 0 || r1 > 0 || r2 > 0 || r3 > 0) n_support += w;
                }
            }
            return n_conflict == 0 || n_support > n_conflict;
        };
        std::map<uint32_t, std::map<uint64_t, std::vector<const RawMeuRec*>>> by_cb_umi;
        for (const auto& m : raw_meus) {
            if (m.umi_len > 0) by_cb_umi[m.cell_id][m.umi_bits].push_back(&m);
        }
        for (auto& kv_cb : by_cb_umi) {
            auto& cid = kv_cb.first; (void)cid;
            auto& umi_map = kv_cb.second;
            std::vector<uint64_t> umis;
            umis.reserve(umi_map.size());
            for (const auto& kv : umi_map) umis.push_back(kv.first);
            std::sort(umis.begin(), umis.end(), [&](uint64_t a, uint64_t b) {
                if (umi_map[a].size() != umi_map[b].size()) return umi_map[a].size() > umi_map[b].size();
                return a < b;
            });
            std::unordered_map<uint64_t, uint64_t> parent_of;
            std::unordered_map<uint64_t, size_t> umi_pos;
            for (size_t i = 0; i < umis.size(); ++i) { parent_of[umis[i]] = umis[i]; umi_pos[umis[i]] = i; }
            uint8_t u_len = umi_map[umis[0]][0]->umi_len;
            for (size_t idx = 0; idx < umis.size(); ++idx) {
                uint64_t u_maj = umis[idx];
                if (parent_of[u_maj] != u_maj) continue;
                const auto& maj_recs = umi_map[u_maj];
                size_t c_maj = maj_recs.size();
                if (c_maj < 2) continue;
                std::vector<WeightedRec> maj_tied;
                for (uint8_t pos = 0; pos < u_len; ++pos) {
                    uint64_t shift = static_cast<uint64_t>(pos) * 2ULL;
                    uint64_t orig_b = (u_maj >> shift) & 3ULL;
                    for (uint64_t nb = 0; nb < 4; ++nb) {
                        if (nb == orig_b) continue;
                        uint64_t probe = (u_maj & ~(3ULL << shift)) | (nb << shift);
                        auto it = umi_pos.find(probe);
                        if (it != umi_pos.end() && it->second > idx && parent_of[probe] == probe) {
                            const auto& min_recs = umi_map[probe];
                            size_t c_min = min_recs.size();
                            if (c_min < c_maj && !local_channel_mdl_branch_test(
                                    static_cast<double>(c_min), static_cast<double>(c_maj + c_min),
                                    0.005 * static_cast<double>(u_len), 0.05, 4, std::max<int>(static_cast<int>(umis.size()), 1))) {
                                if (!has_pe) {
                                    if (paths_rel(maj_recs[0]->path, min_recs[0]->path) >= 0) parent_of[probe] = u_maj;
                                } else {
                                    if (maj_tied.empty()) maj_tied = tied_longest_weighted(maj_recs);
                                    if (recs_compat(maj_tied, min_recs)) parent_of[probe] = u_maj;
                                }
                            }
                        }
                    }
                }
            }
            std::map<uint64_t, std::vector<const RawMeuRec*>> groups;
            for (uint64_t u : umis) {
                auto& dst = groups[parent_of[u]];
                const auto& src = umi_map[u];
                dst.insert(dst.end(), src.begin(), src.end());
            }
            size_t m_obs = groups.size();
            double space = std::pow(4.0, static_cast<double>(std::min<uint8_t>(u_len, 12)));
            double frac = std::min(0.9999, static_cast<double>(m_obs) / space);
            double w_mol = (frac > 1e-6) ? (-std::log(1.0 - frac) / frac) : 1.0;
            // Fragments of one molecule often tie for the longest `path`. Share the molecule's weight equally among them, then
            // sum identical records in sorted order so that rounding does not depend on record order either.
            auto key = [](const RawMeuRec* r) { return std::tie(r->path, r->mate_path, r->is_single_mol_long, r->channel_id); };
            std::vector<const RawMeuRec*> tied;
            for (const auto& [root_u, grecs] : groups) {
                int32_t s_min = grecs[0]->start_bp, e_max = grecs[0]->end_bp;
                float er_min = grecs[0]->err_rate;
                tied.clear();
                for (const auto* r : grecs) {
                    if (tied.empty() || path_len(r) > path_len(tied[0])) tied.assign(1, r);
                    else if (has_pe && path_len(r) == path_len(tied[0])) tied.push_back(r);
                    s_min = std::min(s_min, r->start_bp);
                    e_max = std::max(e_max, r->end_bp);
                    er_min = std::min(er_min, r->err_rate);
                }
                std::sort(tied.begin(), tied.end(), [&](const auto* x, const auto* y) { return key(x) < key(y); });
                // Quantize equal shares onto 2^-40 with the remainder on the last group so whole molecules sum bit-exactly.
                double sum_w = 0.0;
                for (size_t i = 0, j = 0; i < tied.size(); i = j) {
                    while (j < tied.size() && key(tied[j]) == key(tied[i])) ++j;
                    const RawMeuRec& r = *tied[i];
                    const double w = (j == tied.size())
                        ? (w_mol - sum_w)
                        : std::ldexp(std::nearbyint(std::ldexp(
                              w_mol * static_cast<double>(j - i) / static_cast<double>(tied.size()), 40)), -40);
                    sum_w += w;
                    dedup_meus.push_back({r.path, r.mate_path, w, s_min, e_max, er_min, cid, root_u, u_len, r.is_single_mol_long, r.channel_id});
                }
            }
        }
    } else {
        using CKey = std::tuple<std::vector<int>, std::vector<int>, int32_t, int32_t, uint32_t, uint8_t>;
        std::map<CKey, double> c_tot;
        std::map<CKey, float> c_err;
        std::map<CKey, bool> c_sml;
        for (const auto& m : raw_meus) {
            if (m.start_bp == 0 && m.end_bp == 0) { dedup_meus.push_back(m); continue; }
            CKey k{m.path, m.mate_path, m.start_bp, m.end_bp, m.cell_id, m.channel_id};
            c_tot[k] += m.weight;
            if (!c_err.count(k)) c_err[k] = m.err_rate;
            if (m.is_single_mol_long) c_sml[k] = true;
        }
        if (!c_tot.empty()) {
            std::vector<double> depths;
            depths.reserve(c_tot.size());
            for (const auto& kv : c_tot) depths.push_back(kv.second);
            std::sort(depths.begin(), depths.end());
            double med_d = depths[depths.size() / 2];
            double tau = std::max(5.0 * med_d, 10.0);
            for (const auto& kv : c_tot) {
                double c = kv.second;
                double w_eff = (c <= tau) ? c : (tau + std::log1p(c - tau));
                dedup_meus.push_back({std::get<0>(kv.first), std::get<1>(kv.first), w_eff,
                                      std::get<2>(kv.first), std::get<3>(kv.first), c_err[kv.first],
                                      std::get<4>(kv.first), 0ULL, 0, c_sml[kv.first], std::get<5>(kv.first)});
            }
        }
    }

    SegmentDAG dag;
    dag.n_nodes = n_nodes;
    dag.lengths.resize(n_nodes);
    dag.edges.resize(n_nodes);
    dag.in_edges.resize(n_nodes);
    dag.is_start.assign(n_nodes, 0);
    dag.is_end.assign(n_nodes, 0);
    double sum_len = 0.0;
    for (int i = 0; i < n_nodes; ++i) {
        dag.lengths[i] = static_cast<double>(std::max(1, kept[i].second - kept[i].first));
        sum_len += dag.lengths[i];
    }

    std::vector<double> node_w(n_nodes, 0.0), start_hits(n_nodes, 0.0), end_hits(n_nodes, 0.0), thru_in(n_nodes, 0.0), thru_out(n_nodes, 0.0);
    std::vector<double> thru_in_long(n_nodes, 0.0), thru_out_long(n_nodes, 0.0);
    std::vector<std::vector<int32_t>> st_coords(n_nodes), en_coords(n_nodes);
    std::map<std::pair<int, int>, double> edge_w, edge_w_long;

    for (const auto& m : dedup_meus) {
        for (int v : m.path) node_w[v] += m.weight;
        for (size_t i = 0; i + 1 < m.path.size(); ++i)
            if (m.path[i] < m.path[i + 1]) {
                edge_w[{m.path[i], m.path[i + 1]}] += m.weight;
                if (m.is_single_mol_long && m.mate_path.empty()) edge_w_long[{m.path[i], m.path[i + 1]}] += m.weight;
            }
        for (int v : m.mate_path) node_w[v] += m.weight;
        for (size_t i = 0; i + 1 < m.mate_path.size(); ++i)
            if (m.mate_path[i] < m.mate_path[i + 1]) edge_w[{m.mate_path[i], m.mate_path[i + 1]}] += m.weight;
        int mf = m.path.front();
        int ml = m.mate_path.empty() ? m.path.back() : m.mate_path.back();
        for (int v : m.path) { if (v > mf) thru_in[v] += m.weight; if (v < ml) thru_out[v] += m.weight; }
        for (int v : m.mate_path) { if (v > mf) thru_in[v] += m.weight; if (v < ml) thru_out[v] += m.weight; }
        if (m.is_single_mol_long && m.mate_path.empty()) {
            for (int v : m.path) { if (v > mf) thru_in_long[v] += m.weight; if (v < ml) thru_out_long[v] += m.weight; }
        }
        if (m.is_single_mol_long && m.mate_path.empty() && m.path.size() >= 3) {
            start_hits[mf] += m.weight;
            end_hits[ml] += m.weight;
            int32_t c5 = (strand != '-') ? m.start_bp : m.end_bp;
            int32_t c3 = (strand != '-') ? m.end_bp : m.start_bp;
            int reps = std::min(10, std::max(1, static_cast<int>(std::round(m.weight))));
            for (int ri = 0; ri < reps; ++ri) { st_coords[mf].push_back(c5); en_coords[ml].push_back(c3); }
        }
    }

    std::unordered_map<int32_t, std::vector<int>> nodes_ending_at, nodes_starting_at;
    nodes_ending_at.reserve(static_cast<size_t>(n_nodes) * 2);
    nodes_starting_at.reserve(static_cast<size_t>(n_nodes) * 2);
    for (int i = 0; i < n_nodes; ++i) {
        nodes_ending_at[kept[i].second].push_back(i);
        nodes_starting_at[kept[i].first].push_back(i);
    }
    for (const auto& iv : valid_introns) {
        double ic = intron_cnts.count(iv) ? intron_cnts.at(iv) : 1.0;
        auto it_d = nodes_ending_at.find(iv.first);
        auto it_a = nodes_starting_at.find(iv.second);
        if (it_d != nodes_ending_at.end() && it_a != nodes_starting_at.end()) {
            for (int nu : it_d->second) {
                for (int nv : it_a->second) {
                    int a = (strand != '-') ? nu : nv;
                    int b = (strand != '-') ? nv : nu;
                    if (a < b && !edge_w.count({a, b})) edge_w[{a, b}] = std::max(1.0, ic);
                }
            }
        }
    }

    std::set<std::pair<int, int>> edge_set;
    for (const auto& kv : edge_w) {
        if (kv.second > 0.0 && kv.first.first < kv.first.second) {
            edge_set.insert(kv.first);
            dag.edges[kv.first.first].push_back(kv.first.second);
            dag.in_edges[kv.first.second].push_back(kv.first.first);
        }
    }
    for (int i = 0; i < n_nodes; ++i) {
        std::sort(dag.edges[i].begin(), dag.edges[i].end());
        std::sort(dag.in_edges[i].begin(), dag.in_edges[i].end());
    }

    std::map<std::pair<int, int>, std::vector<int>> bridge_cache;
    std::vector<RawMeuRec> valid_meus;
    valid_meus.reserve(dedup_meus.size());
    for (auto& m : dedup_meus) {
        auto ok_chain = [&](const std::vector<int>& p) -> bool {
            for (size_t i = 0; i + 1 < p.size(); ++i) if (!edge_set.count({p[i], p[i + 1]})) return false;
            return true;
        };
        if (!ok_chain(m.path)) continue;
        if (!m.mate_path.empty() && !ok_chain(m.mate_path)) m.mate_path.clear();
        if (!m.mate_path.empty()) {
            int u = m.path.back(), v = m.mate_path.front();
            auto bit = bridge_cache.find({u, v});
            if (bit == bridge_cache.end()) {
                std::vector<std::vector<int>> found;
                std::vector<int> cur = {u};
                auto dfs = [&](auto& self, int x, int depth_d) -> void {
                    if (found.size() > 1 || depth_d > 5) return;
                    for (int nx : dag.edges[x]) {
                        if (nx == v) { cur.push_back(v); found.push_back(cur); cur.pop_back(); }
                        else if (nx < v && depth_d < 5) { cur.push_back(nx); self(self, nx, depth_d + 1); cur.pop_back(); }
                    }
                };
                dfs(dfs, u, 0);
                bit = bridge_cache.emplace(std::make_pair(u, v), (found.size() == 1) ? found[0] : std::vector<int>{}).first;
            }
            if (!bit->second.empty()) {
                std::vector<int> bridged = m.path;
                bridged.insert(bridged.end(), bit->second.begin() + 1, bit->second.end() - 1);
                bridged.insert(bridged.end(), m.mate_path.begin(), m.mate_path.end());
                m.path = std::move(bridged);
                m.mate_path.clear();
            }
        }
        valid_meus.push_back(std::move(m));
    }
    if (valid_meus.empty()) return {};

    for (int u = 0; u < n_nodes; ++u) {
        if (dag.in_edges[u].empty()) dag.is_start[u] = 1;
        if (dag.edges[u].empty()) dag.is_end[u] = 1;
    }

    auto is_sharp = [](std::vector<int32_t>& cs, double ex_len) -> bool {
        if (cs.size() < 5 || ex_len < 40.0) return false;
        std::sort(cs.begin(), cs.end());
        size_t best = 0, l = 0;
        for (size_t r = 0; r < cs.size(); ++r) {
            while (cs[r] - cs[l] > 30) ++l;
            if (r - l + 1 > best) best = r - l + 1;
        }
        double frac = static_cast<double>(best) / static_cast<double>(cs.size());
        double unif = std::min(1.0, 30.0 / std::max(ex_len, 30.0));
        return frac >= std::max(0.45, 2.0 * unif);
    };

    auto run_kirchhoff_channel = [&](const std::map<std::pair<int, int>, double>& ew_map,
                                     std::vector<int>& out_start, std::vector<int>& out_end) {
        if (ew_map.empty()) return;
        std::vector<double> fin(n_nodes, 0.0), fout(n_nodes, 0.0);
        for (const auto& kv : ew_map) { fin[kv.first.second] += kv.second; fout[kv.first.first] += kv.second; }
        std::vector<std::pair<int, double>> lrn;
        for (int u = 0; u < n_nodes; ++u) {
            if (!dag.in_edges[u].empty() && !dag.edges[u].empty() && fin[u] >= 2.0 && fout[u] >= 2.0 && dag.lengths[u] >= 20.0)
                lrn.push_back({u, std::log(fout[u] / fin[u]) / dag.lengths[u]});
        }
        auto loo_decay_and_allow = [&](int excl_u, double sign, double& out_allow) -> double {
            std::vector<double> vals;
            vals.reserve(lrn.size());
            for (const auto& kv : lrn) {
                if (kv.first == excl_u) continue;
                vals.push_back(std::max(0.0, std::min(0.005, sign * kv.second)));
            }
            if (vals.empty()) { out_allow = 0.0; return -1.0; }
            std::sort(vals.begin(), vals.end());
            size_t m = vals.size();
            double g = (m % 2 == 1) ? vals[m / 2] : 0.5 * (vals[m / 2 - 1] + vals[m / 2]);
            // Empirical leave-one-out upper-quartile residual excess dispersion (floored by technical CV sqrt(phi))
            std::vector<double> res;
            res.reserve(vals.size());
            for (const auto& kv : lrn) {
                if (kv.first == excl_u) continue;
                double dev = std::max(0.0, sign * kv.second * dag.lengths[kv.first] - g * dag.lengths[kv.first]);
                res.push_back(1.0 - std::exp(-dev));
            }
            std::sort(res.begin(), res.end());
            double q_res = res[(res.size() * 3) / 4];
            double slack = std::max(std::sqrt(std::max(phi_disp, 0.05)), q_res);
            out_allow = std::max(0.0, 1.0 - slack);
            return g;
        };
        for (int u = 0; u < n_nodes; ++u) {
            if (!dag.in_edges[u].empty()) {
                double exc_s = fout[u] - fin[u];
                double allow_s = 0.0;
                double g3_u = loo_decay_and_allow(u, 1.0, allow_s);
                double p0_s = (g3_u >= 0.0) ? std::min(0.95, 1.0 - allow_s * std::exp(-g3_u * dag.lengths[u])) : 1.0;
                if (exc_s > 0.0 && g3_u >= 0.0 &&
                    local_channel_mdl_branch_test(exc_s, fout[u], p0_s, std::max(phi_disp, 0.05), 2, std::max(n_nodes, 1))) {
                    out_start[u] = 1;
                }
            }
            if (!dag.edges[u].empty()) {
                double exc_e = fin[u] - fout[u];
                double allow_e = 0.0;
                double g5_u = loo_decay_and_allow(u, -1.0, allow_e);
                double p0_e = (g5_u >= 0.0) ? std::min(0.95, 1.0 - allow_e * std::exp(-g5_u * dag.lengths[u])) : 1.0;
                if (exc_e > 0.0 && g5_u >= 0.0 &&
                    local_channel_mdl_branch_test(exc_e, fin[u], p0_e, std::max(phi_disp, 0.05), 2, std::max(n_nodes, 1))) {
                    out_end[u] = 1;
                }
            }
        }
    };
    run_kirchhoff_channel(edge_w, dag.is_start, dag.is_end);
    if (!edge_w_long.empty()) {
        run_kirchhoff_channel(edge_w_long, dag.is_start, dag.is_end);
    }
    // Length-scaled symmetric sharp-peak null rate (30-bp peak window / median long-read length, capped at 0.05)
    double p0_peak = (cal.med_long_read_len_bp >= 250.0)
        ? std::min(0.05, 30.0 / cal.med_long_read_len_bp)
        : 0.05;
    for (int u = 0; u < n_nodes; ++u) {
        if (!dag.in_edges[u].empty()) {
            bool peak_s = (start_hits[u] >= 5.0 && is_sharp(st_coords[u], dag.lengths[u]) &&
                           local_channel_mdl_branch_test(start_hits[u], start_hits[u] + thru_in_long[u], p0_peak, std::max(phi_disp, 0.05), 2, std::max(n_nodes, 1)));
            if (peak_s) dag.is_start[u] = 1;
        }
        if (!dag.edges[u].empty()) {
            bool peak_e = (end_hits[u] >= 5.0 && is_sharp(en_coords[u], dag.lengths[u]) &&
                           local_channel_mdl_branch_test(end_hits[u], end_hits[u] + thru_out_long[u], p0_peak, std::max(phi_disp, 0.05), 2, std::max(n_nodes, 1)));
            if (peak_e) dag.is_end[u] = 1;
        }
    }

    double mean_e = (n_clean_reads == 0) ? 0.005 : (clean_sum_e / static_cast<double>(n_clean_reads));
    dag.node_counts = node_w;
    dag.n_loci_genome = std::max(cal.n_loci_est, 1);
    dag.locus_len_bp = std::max(sum_len, 100.0);

    // Strand-specific, spliced-exon-excluded Q25 local flanking background law (10 kb flanks; outward scan when fully spliced)
    {
        double bg_loc = cal.bg_density_per_bp;
        const std::unordered_map<std::string, std::vector<uint32_t>>* bmap = &cal.bins_by_chrom;
        if (strand == '+' && !cal.bins_plus_by_chrom.empty()) bmap = &cal.bins_plus_by_chrom;
        else if (strand == '-' && !cal.bins_minus_by_chrom.empty()) bmap = &cal.bins_minus_by_chrom;
        auto itb = bmap->find(chrom);
        auto itm = cal.spliced_mask_by_chrom.find(chrom);
        const std::vector<uint8_t>* smask = (itm != cal.spliced_mask_by_chrom.end()) ? &itm->second : nullptr;
        if (itb != bmap->end() && !kept.empty()) {
            const auto& bv = itb->second;
            int32_t ls = kept.front().first, le = kept.front().second;
            for (const auto& kk : kept) { ls = std::min(ls, kk.first); le = std::max(le, kk.second); }
            long b0 = ls / 1000, b1 = (std::max(le, ls + 1) - 1) / 1000, nbv = static_cast<long>(bv.size());
            auto q25_of = [&](long start_b, long step) -> double {
                std::vector<uint32_t> vu;
                vu.reserve(10);
                for (long k = 0; k < 10; ++k) {
                    long b = start_b + k * step;
                    if (b < 0 || b >= nbv) break;
                    size_t bi = static_cast<size_t>(b);
                    if (!smask || (bi >> 3) >= smask->size() || (((*smask)[bi >> 3] >> (bi & 7)) & 1u) == 0u) {
                        vu.push_back(bv[bi]);
                    }
                }
                if (vu.empty()) {
                    for (long b = start_b + 10 * step; b >= 0 && b < nbv && vu.size() < 10; b += step) {
                        size_t bi = static_cast<size_t>(b);
                        if (!smask || (bi >> 3) >= smask->size() || (((*smask)[bi >> 3] >> (bi & 7)) & 1u) == 0u) {
                            vu.push_back(bv[bi]);
                        }
                    }
                }
                if (vu.empty()) return -1.0;
                std::sort(vu.begin(), vu.end());
                size_t idx = (vu.size() >= 4) ? (vu.size() / 4) : 0;
                return static_cast<double>(vu[idx]);
            };
            double ml = q25_of(b0 - 1, -1), mr = q25_of(b1 + 1, 1);
            if (ml >= 0.0 || mr >= 0.0) bg_loc = std::max(std::max(ml, mr), 0.0) / 1000.0 + 1e-9;
        }
        dag.bg_density_per_bp = bg_loc;
    }

    dag.eps_hat = std::max(0.001, mean_e * mean_e);
    dag.phi_disp = phi_disp;
    dag.alpha_fwer = 0.01;
    dag.med_read_len_bp = cal.med_read_len_bp;
    dag.ch_models = cal.ch_models;

    using AggKey = std::tuple<std::vector<int>, std::vector<int>, uint32_t, uint8_t>;
    std::map<AggKey, double> agg_m;
    for (const auto& m : valid_meus) agg_m[{m.path, m.mate_path, m.cell_id, m.channel_id}] += m.weight;
    std::vector<MEU> compact_meus;
    compact_meus.reserve(agg_m.size());
    for (const auto& kv : agg_m) {
        compact_meus.push_back({std::get<0>(kv.first), std::get<1>(kv.first), kv.second, std::get<2>(kv.first), std::get<3>(kv.first)});
    }

    auto sol = solve_locus_internal(dag, compact_meus);
    if (sol.paths.empty()) return {};

    struct CandTx {
        std::vector<std::pair<int32_t, int32_t>> ex;
        std::vector<std::pair<int32_t, int32_t>> ic;
        double abund;
        std::unordered_map<uint32_t, double> c_abund;
    };
    std::vector<CandTx> cands;
    for (size_t i = 0; i < sol.paths.size(); ++i) {
        double ab = sol.abundances[i];
        if (ab <= 0.0) continue;
        std::vector<std::pair<int32_t, int32_t>> exs;
        exs.reserve(sol.paths[i].size());
        for (int u : sol.paths[i]) exs.push_back(kept[u]);
        std::sort(exs.begin(), exs.end());
        std::vector<std::pair<int32_t, int32_t>> merged_ex;
        for (auto [a, b] : exs) {
            if (!merged_ex.empty() && a <= merged_ex.back().second)
                merged_ex.back().second = std::max(merged_ex.back().second, b);
            else merged_ex.push_back({a, b});
        }
        std::vector<std::pair<int32_t, int32_t>> ic;
        for (size_t j = 0; j + 1 < merged_ex.size(); ++j) ic.push_back({merged_ex[j].second, merged_ex[j + 1].first});
        std::unordered_map<uint32_t, double> ca = (i < sol.cell_abundances.size()) ? sol.cell_abundances[i] : std::unordered_map<uint32_t, double>{};
        cands.push_back({std::move(merged_ex), std::move(ic), ab, std::move(ca)});
    }
    std::sort(cands.begin(), cands.end(), [](const CandTx& a, const CandTx& b) {
        if (a.ic.size() != b.ic.size()) return a.ic.size() > b.ic.size();
        return a.abund > b.abund;
    });

    std::vector<RefAssembledTx> out;
    std::map<std::vector<std::pair<int32_t, int32_t>>, size_t> chain_idx;
    std::string gid = "WEFT." + chrom + "." + std::to_string(locus_idx);
    for (auto& c : cands) {
        if (!c.ic.empty()) {
            auto it = chain_idx.find(c.ic);
            if (it != chain_idx.end()) {
                out[it->second].abundance += c.abund;
                for (const auto& kv : c.c_abund) out[it->second].cell_counts[kv.first] += kv.second;
                continue;
            }
            chain_idx[c.ic] = out.size();
        }
        RefAssembledTx tx;
        tx.gene_id = gid;
        tx.transcript_id = gid + "." + std::to_string(out.size() + 1);
        tx.chrom = chrom;
        tx.strand = strand;
        tx.exons.reserve(c.ex.size());
        for (auto [a, b] : c.ex) tx.exons.push_back({a + 1, b});
        tx.abundance = c.abund;
        tx.delta_mdl = sol.delta_mdl;
        tx.phasing_certified = sol.unphased_bridges.empty();
        tx.n_unphased = static_cast<int>(sol.unphased_bridges.size());
        tx.cross_cell_phased = sol.cross_cell_phased;
        tx.cell_counts = std::move(c.c_abund);
        out.push_back(std::move(tx));
    }
    return out;
}

static std::vector<RefAssembledTx> process_raw_bundle_cpp(
    const std::string& chrom,
    char strand,
    int base_locus_idx,
    const std::vector<const BamReadRec*>& reads,
    const std::string* chrom_seq,
    const LibraryCalibration& cal,
    const GuideAnnotation& guide,
    bool use_umi
) {
    if (reads.size() < 2) return {};
    double phi_disp = use_umi ? 0.0 : cal.phi_lib;

    std::map<std::pair<int32_t, int32_t>, double> raw_cnt;
    std::map<std::pair<int32_t, int32_t>, double> raw_err, raw_log_err;
    std::map<std::pair<int32_t, int32_t>, int32_t> raw_max_ovh;
    for (const auto* r : reads) {
        double p_uniq = (r->mapq == 255 || r->mapq >= 40) ? 1.0 : (1.0 - std::pow(10.0, -static_cast<double>(r->mapq) / 10.0));
        double rw = std::min(1.0 / static_cast<double>(std::max<uint16_t>(r->nh, 1)), p_uniq);
        if (rw <= 1e-6) continue;
        double er = std::max<double>(r->err_rate, 0.002);
        double ler = std::log(er);
        for (size_t i = 0; i < r->introns.size(); ++i) {
            auto iv = r->introns[i];
            raw_cnt[iv] += rw;
            raw_err[iv] += rw * er;
            raw_log_err[iv] += rw * ler;
            if (i + 1 < r->exons.size()) {
                int32_t ovh = std::min(r->exons[i].second - r->exons[i].first,
                                       r->exons[i + 1].second - r->exons[i + 1].first);
                if (ovh > raw_max_ovh[iv]) raw_max_ovh[iv] = ovh;
            }
        }
    }

    std::unordered_map<std::string, double> motif_cnts = cal.global_motif_cnts;
    double tot_m = cal.global_motif_tot;
    std::string m_tmp;
    if (chrom_seq && tot_m < 50.0 && !raw_cnt.empty()) {
        for (const auto& kv : raw_cnt) {
            if (kv.second >= 1.99 && get_dinuc_motif_code(chrom_seq, kv.first.first, kv.first.second, strand, m_tmp)) {
                motif_cnts[m_tmp] += kv.second;
                tot_m += kv.second;
            }
        }
    }
    std::unordered_set<std::string> canon_motifs;
    if (!cal.global_canon_motifs.empty()) canon_motifs = cal.global_canon_motifs;
    else if (tot_m > 0.0) {
        for (const auto& kv : motif_cnts) if (kv.second >= 0.01 * tot_m) canon_motifs.insert(kv.first);
    }
    auto is_canon = [&](int32_t s, int32_t e) -> bool {
        if (!chrom_seq || canon_motifs.empty()) return true;
        if (!get_dinuc_motif_code(chrom_seq, s, e, strand, m_tmp)) return false;
        return canon_motifs.count(m_tmp) > 0;
    };
    auto log_motif_prior = [&](int32_t s, int32_t e) -> double {
        if (!chrom_seq) return 0.0;
        if (!get_dinuc_motif_code(chrom_seq, s, e, strand, m_tmp)) return std::log(0.5 / 128.0);
        double c = motif_cnts.count(m_tmp) ? motif_cnts[m_tmp] : 0.0;
        // Smooth unconditional conjugate motif prior over the 256 dinucleotide-pair space (no step at tot_m == 20)
        if (m_tmp == "GTAG") c += 2.0;
        else if (m_tmp == "GCAG" || m_tmp == "ATAC") c += 0.2;
        return std::log((c + 0.5) / (tot_m + 2.4 + 128.0));
    };

    std::vector<std::pair<int32_t, int32_t>> sorted_raw;
    sorted_raw.reserve(raw_cnt.size());
    for (const auto& kv : raw_cnt) sorted_raw.push_back(kv.first);
    std::sort(sorted_raw.begin(), sorted_raw.end(), [&](const auto& a, const auto& b) {
        if (raw_cnt[a] != raw_cnt[b]) return raw_cnt[a] > raw_cnt[b];
        return a < b;
    });

    struct IvCluster { int32_t as_, ae_; int rad; std::vector<std::pair<int32_t, int32_t>> members; };
    std::vector<IvCluster> clusters;
    std::unordered_map<int32_t, std::vector<int>> anchor_buckets;

    for (const auto& iv : sorted_raw) {
        int32_t s = iv.first, e = iv.second;
        double meps = raw_err[iv] / std::max(raw_cnt[iv], 1e-9);
        double geps_raw = std::exp(raw_log_err[iv] / std::max(raw_cnt[iv], 1e-9));
        bool ic = (chrom_seq && !canon_motifs.empty()) ? is_canon(s, e) : false;
        int rad = (geps_raw < 0.015 && ic) ? 0 : std::max(1, std::min(8, static_cast<int>(std::ceil(2.5 * std::sqrt(meps * 25.0)))));
        int best_cid = -1, best_d = 1000000;
        if (rad > 0) {
            int32_t b0 = s / 32;
            for (int32_t b = b0 - 1; b <= b0 + 1; ++b) {
                auto bit = anchor_buckets.find(b);
                if (bit == anchor_buckets.end()) continue;
                for (int cid : bit->second) {
                    const auto& cl = clusters[cid];
                    if (ic && raw_cnt[iv] >= 1.99 && is_canon(cl.as_, cl.ae_) && (s != cl.as_ || e != cl.ae_)) {
                        double anchor_c = raw_cnt[cl.members[0]];
                        if (local_channel_mdl_branch_test(raw_cnt[iv],
                                                          (anchor_c + raw_cnt[iv]),
                                                          std::max(meps, 0.002), std::max(phi_disp, 0.05), 2,
                                                          std::max<int>(static_cast<int>(sorted_raw.size()), 1))) {
                            continue;
                        }
                    }
                    int reff = std::max(rad, cl.rad);
                    int ds = std::abs(s - cl.as_), de = std::abs(e - cl.ae_);
                    if (ds <= reff && de <= reff && ds + de < best_d) { best_d = ds + de; best_cid = cid; }
                }
            }
        }
        if (best_cid >= 0) clusters[best_cid].members.push_back(iv);
        else {
            int cid = static_cast<int>(clusters.size());
            clusters.push_back({s, e, rad, {iv}});
            anchor_buckets[s / 32].push_back(cid);
        }
    }

    std::map<std::pair<int32_t, int32_t>, std::pair<int32_t, int32_t>> raw_to_snapped;
    std::map<std::pair<int32_t, int32_t>, double> intron_cnts, intron_meps;
    std::map<std::pair<int32_t, int32_t>, int32_t> intron_max_ovh;
    for (const auto& cl : clusters) {
        double tot_c = 0.0, err_s = 0.0;
        int32_t max_ovh = 0;
        for (const auto& m : cl.members) {
            tot_c += raw_cnt[m]; err_s += raw_err[m];
            if (raw_max_ovh[m] > max_ovh) max_ovh = raw_max_ovh[m];
        }
        double meps = err_s / std::max(tot_c, 1e-9);
        std::set<std::pair<int32_t, int32_t>> cands(cl.members.begin(), cl.members.end());
        if (chrom_seq && meps >= 0.02) {
            int lim = std::min(cl.rad, 4);
            for (int ds = -lim; ds <= lim; ++ds) {
                for (int de = -lim; de <= lim; ++de) {
                    if (std::abs(ds) + std::abs(de) <= std::min(cl.rad, 5) && (cl.ae_ + de) - (cl.as_ + ds) >= 4)
                        cands.insert({cl.as_ + ds, cl.ae_ + de});
                }
            }
        }
        std::pair<int32_t, int32_t> best_c = cl.members[0];
        double best_sc = -1e18;
        for (const auto& c : cands) {
            double ll = 0.0;
            for (const auto& iv_m : cl.members) {
                double dm = std::abs(iv_m.first - c.first) + std::abs(iv_m.second - c.second);
                double em = raw_err[iv_m] / std::max(raw_cnt[iv_m], 1e-9);
                double sig = std::max(0.3, 2.0 * std::sqrt(std::max(em, 0.002) * 25.0));
                ll -= raw_cnt[iv_m] * (dm / sig);
            }
            double sc = ll + log_motif_prior(c.first, c.second);
            if (guide.has_intron(chrom, strand, c.first, c.second)) sc += std::log(std::max(tot_m, 20.0) + 128.0);
            if (sc > best_sc) { best_sc = sc; best_c = c; }
        }
        for (const auto& iv_m : cl.members) raw_to_snapped[iv_m] = best_c;
        intron_cnts[best_c] += tot_c;
        intron_meps[best_c] = meps;
        if (max_ovh > intron_max_ovh[best_c]) intron_max_ovh[best_c] = max_ovh;
    }

    std::set<std::pair<int32_t, int32_t>> valid_introns;
    if (!intron_cnts.empty()) {
        std::vector<int32_t> all_donors, all_accs;
        std::unordered_map<int32_t, double> donor_d, acc_d;
        double max_iv_cnt = 0.0;
        for (const auto& kv : intron_cnts) {
            donor_d[kv.first.first] += kv.second;
            acc_d[kv.first.second] += kv.second;
            all_donors.push_back(kv.first.first);
            all_accs.push_back(kv.first.second);
            max_iv_cnt = std::max(max_iv_cnt, kv.second);
        }
        std::sort(all_donors.begin(), all_donors.end());
        all_donors.erase(std::unique(all_donors.begin(), all_donors.end()), all_donors.end());
        std::sort(all_accs.begin(), all_accs.end());
        all_accs.erase(std::unique(all_accs.begin(), all_accs.end()), all_accs.end());

        for (const auto* r : reads) {
            double p_uniq = (r->mapq == 255 || r->mapq >= 40) ? 1.0 : (1.0 - std::pow(10.0, -static_cast<double>(r->mapq) / 10.0));
            double rw = std::min(1.0 / static_cast<double>(std::max<uint16_t>(r->nh, 1)), p_uniq);
            if (rw <= 1e-6) continue;
            for (const auto& bk : r->exons) {
                if (bk.second - bk.first < 10) continue;
                auto i0 = std::lower_bound(all_donors.begin(), all_donors.end(), bk.first + 5);
                auto i1 = std::upper_bound(all_donors.begin(), all_donors.end(), bk.second - 5);
                for (auto it = i0; it < i1; ++it) donor_d[*it] += rw;
                auto j0 = std::lower_bound(all_accs.begin(), all_accs.end(), bk.first + 5);
                auto j1 = std::upper_bound(all_accs.begin(), all_accs.end(), bk.second - 5);
                for (auto it = j0; it < j1; ++it) acc_d[*it] += rw;
            }
        }

        int n_iv_tests = std::max<int>(static_cast<int>(intron_cnts.size()), 1);
        for (const auto& kv : intron_cnts) {
            int32_t s = kv.first.first, e = kv.first.second;
            double cnt = kv.second;
            bool in_guide = guide.has_intron(chrom, strand, s, e);
            if (cnt < 1.99 && !in_guide) continue;
            if (in_guide && cnt >= 0.90) { valid_introns.insert(kv.first); continue; }
            double pd = std::max({donor_d[s], acc_d[e], cnt});
            double meps = intron_meps[kv.first];
            bool ic = (chrom_seq && !canon_motifs.empty()) ? is_canon(s, e) : true;
            double eps_j = std::max(0.001, meps * meps) * (ic ? 1.0 : 5.0);
            double eff_p = ic ? pd : std::max(pd, 0.25 * max_iv_cnt);
            if (local_channel_mdl_branch_test(cnt, eff_p, std::min(0.25, eps_j),
                                              std::max(phi_disp, 0.05), ic ? 3 : 16, n_iv_tests)) {
                valid_introns.insert(kv.first);
            }
        }
        // Validated-bundle uncontradicted canonical intron admission:
        // Any bundle containing at least one validated intron admits uncontradicted (pd <= cnt + 0.001)
        // canonical introns (cnt >= 0.90, >= 10 bp overhang on both flanks) into the DAG, monotone in cnt,
        // letting the full-space MDL solver adjudicate the connected chain rather than slicing the read.
        // Bundles with zero validated introns (including isolated 1-read loci) never reach this admission.
        if (chrom_seq && !canon_motifs.empty() && reads.size() >= 2 && !valid_introns.empty()) {
            for (const auto& kv : intron_cnts) {
                if (valid_introns.count(kv.first)) continue;
                if (kv.second < 0.90) continue;
                int32_t s = kv.first.first, e = kv.first.second;
                if (!is_canon(s, e)) continue;
                if (intron_max_ovh[kv.first] < 10) continue;
                double pd = std::max({donor_d[s], acc_d[e], kv.second});
                if (pd > kv.second + 0.001) continue;
                valid_introns.insert(kv.first);
            }
        }
    }

    // Re-partition reads into exact post-validation connected components
    struct FragSpan { int32_t s, e; const BamReadRec* r; };
    std::vector<FragSpan> fspans;
    fspans.reserve(reads.size());
    for (const auto* r : reads) {
        if (r->introns.empty()) { fspans.push_back({r->start, r->end, r}); continue; }
        int32_t cur_s = r->exons[0].first, cur_e = r->exons[0].second;
        for (size_t i = 0; i < r->introns.size() && i + 1 < r->exons.size(); ++i) {
            auto iv_c = r->introns[i];
            auto it_s = raw_to_snapped.find(iv_c);
            auto sn = (it_s != raw_to_snapped.end()) ? it_s->second : iv_c;
            if (valid_introns.count(sn)) {
                cur_e = std::max(cur_e, r->exons[i + 1].second);
            } else {
                fspans.push_back({cur_s, cur_e, r});
                cur_s = r->exons[i + 1].first;
                cur_e = r->exons[i + 1].second;
            }
        }
        fspans.push_back({cur_s, cur_e, r});
    }
    {
        std::unordered_map<uint64_t, std::pair<int32_t, int32_t>> mate_span;
        for (const auto& fs : fspans) {
            if (((fs.r->flag & 0x1u) != 0) && !(fs.r->flag & 0x8u) && fs.r->qname_hash != 0) {
                auto it = mate_span.find(fs.r->qname_hash);
                if (it == mate_span.end()) mate_span[fs.r->qname_hash] = {fs.s, fs.e};
                else {
                    int32_t ns = std::min(it->second.first, fs.s), ne = std::max(it->second.second, fs.e);
                    if (ne - ns <= 25000) it->second = {ns, ne};
                }
            }
        }
        for (auto& fs : fspans) {
            if (((fs.r->flag & 0x1u) != 0) && !(fs.r->flag & 0x8u) && fs.r->qname_hash != 0) {
                auto it = mate_span.find(fs.r->qname_hash);
                if (it != mate_span.end() && it->second.second - it->second.first <= 25000 &&
                    fs.s >= it->second.first && fs.e <= it->second.second) {
                    fs.s = it->second.first; fs.e = it->second.second;
                }
            }
        }
        std::sort(fspans.begin(), fspans.end(), [](const FragSpan& a, const FragSpan& b) { return a.s < b.s; });
    }

    std::vector<std::vector<const BamReadRec*>> comps;
    std::vector<std::pair<int32_t, int32_t>> comp_bounds;
    if (!fspans.empty()) {
        std::vector<const BamReadRec*> cur_r;
        std::unordered_set<const BamReadRec*> cur_seen;
        int32_t cs = fspans[0].s, ce = fspans[0].e;
        cur_r.push_back(fspans[0].r);
        cur_seen.insert(fspans[0].r);
        for (size_t i = 1; i < fspans.size(); ++i) {
            if (fspans[i].s <= ce + 50) {
                if (cur_seen.insert(fspans[i].r).second) cur_r.push_back(fspans[i].r);
                ce = std::max(ce, fspans[i].e);
            } else {
                comps.push_back(std::move(cur_r));
                comp_bounds.push_back({cs, ce});
                cur_r.clear(); cur_seen.clear();
                cur_r.push_back(fspans[i].r);
                cur_seen.insert(fspans[i].r);
                cs = fspans[i].s;
                ce = fspans[i].e;
            }
        }
        comps.push_back(std::move(cur_r));
        comp_bounds.push_back({cs, ce});
    }

    bool is_unstranded_lib = (cal.se_mode == 3 && cal.pe_mode == 3);
    if (comps.size() <= 1) {
        char eff_st = (is_unstranded_lib && valid_introns.empty()) ? '.' : strand;
        return assemble_component_ref_cpp(chrom, eff_st, base_locus_idx, reads, chrom_seq, cal, guide, use_umi, valid_introns, raw_to_snapped, intron_cnts);
    }

    std::vector<RefAssembledTx> all_out;
    for (size_t ci = 0; ci < comps.size(); ++ci) {
        int32_t c_min = comp_bounds[ci].first;
        int32_t c_max = comp_bounds[ci].second;
        std::set<std::pair<int32_t, int32_t>> sub_vi;
        std::map<std::pair<int32_t, int32_t>, double> sub_ic;
        for (auto it = valid_introns.lower_bound({c_min - 16, INT32_MIN}); it != valid_introns.end() && it->first <= c_max + 16; ++it) {
            if (it->second <= c_max + 16) {
                sub_vi.insert(*it);
                auto cit = intron_cnts.find(*it);
                if (cit != intron_cnts.end()) sub_ic[*it] = cit->second;
            }
        }
        char eff_st = (is_unstranded_lib && sub_vi.empty()) ? '.' : strand;
        auto sub_txs = assemble_component_ref_cpp(chrom, eff_st, base_locus_idx, comps[ci], chrom_seq, cal, guide, use_umi, sub_vi, raw_to_snapped, sub_ic, true, c_min, c_max);
        for (auto& stx : sub_txs) { stx.gene_id += "c" + std::to_string(ci + 1); }
        for (auto& t : sub_txs) all_out.push_back(std::move(t));
    }
    return all_out;
}

// End-to-end streaming C++20/OpenMP reference-guided pipeline
static int run_ref_bam_pipeline(
    const std::vector<std::string>& bam_paths,
    const std::string& out_gtf,
    const std::string& ref_fasta,
    const std::string& out_fasta,
    int stranded_mode,
    int threads,
    int use_umi,
    const std::string& umi_tag,
    const std::string& cb_tag,
    const std::string& guide_gtf,
    const std::string& out_cell_matrix,
    int* out_n_tx
) {
#ifdef _OPENMP
    if (threads > 0) omp_set_num_threads(threads);
#endif
    FaiFastaReader fai;
    if (!ref_fasta.empty() && !fai.open(ref_fasta)) return -2;

    GuideAnnotation guide;
    if (!guide_gtf.empty() && !guide.load_gtf(guide_gtf)) return -2;

    std::vector<std::string> ref_names;
    std::vector<int32_t> ref_lens;
    std::unordered_map<std::string, int32_t> ref_map;
    std::vector<std::vector<int32_t>> bam_l2g(bam_paths.size());

    // Pass 1: O(1)-RAM streaming library calibration + coordinate-sorted check
    LibraryCalibration cal;
    uint64_t se_f = 0, se_r = 0, pe_f = 0, pe_r = 0;
    uint64_t total_unspliced_p1 = 0;
    // Exact zero-RNG O(1)-per-read length histogram (replaces reservoir sampling completely; 0% seed flip!)
    struct ExactLenHist {
        std::vector<uint64_t> fast;
        std::map<int32_t, uint64_t> tail;
        uint64_t total = 0;
        ExactLenHist() : fast(8192, 0) {}
        void add(int32_t v) {
            if (v < 0) v = 0;
            if (v < 8192) ++fast[static_cast<size_t>(v)];
            else ++tail[v];
            ++total;
        }
        int32_t quantile(double q, int32_t min_v = 0) const {
            if (total == 0) return 150;
            uint64_t tot_f = total;
            if (min_v > 0) {
                tot_f = 0;
                for (int32_t i = min_v; i < 8192; ++i) tot_f += fast[static_cast<size_t>(i)];
                for (const auto& kv : tail) if (kv.first >= min_v) tot_f += kv.second;
                if (tot_f == 0) return 0;
            }
            uint64_t target = std::min<uint64_t>(tot_f - 1, static_cast<uint64_t>(q * static_cast<double>(tot_f)));
            uint64_t acc = 0;
            for (int32_t i = std::max<int32_t>(0, min_v); i < 8192; ++i) {
                uint64_t c = fast[static_cast<size_t>(i)];
                if (c == 0) continue;
                acc += c;
                if (acc > target) return i;
            }
            for (const auto& kv : tail) {
                if (kv.first < min_v) continue;
                acc += kv.second;
                if (acc > target) return kv.first;
            }
            return 150;
        }
    };
    ExactLenHist len_hist;
    size_t n_bams_cap = std::min<size_t>(bam_paths.size(), 127);
    std::vector<ExactLenHist> se_len_hist(n_bams_cap), pe_len_hist(n_bams_cap);
    uint64_t est_loci_cnt = 0;
    bool any_bam_unsorted = false;

    std::map<std::string, std::map<std::pair<int32_t, int32_t>, int>> sampled_juncs;

    std::vector<std::pair<double, double>> p1_iv_us;  // (u_base_depth, s_spliced)
    std::vector<double> bam_err_num(bam_paths.size(), 0.0), bam_err_den(bam_paths.size(), 0.0);
    std::vector<uint64_t> bam_n_reads(bam_paths.size(), 0ULL), bam_content_hash(bam_paths.size(), 0ULL);
    std::vector<std::vector<std::string>> per_bam_ref_names(bam_paths.size());
    std::vector<std::vector<int32_t>> per_bam_ref_lens(bam_paths.size());
    std::vector<std::vector<uint8_t>> per_bam_has_reads(bam_paths.size());
    auto splitmix64 = [](uint64_t x) -> uint64_t {
        x += 0x9e3779b97f4a7c15ULL;
        x = (x ^ (x >> 30)) * 0xbf58476d1ce4e5b9ULL;
        x = (x ^ (x >> 27)) * 0x94d049bb133111ebULL;
        return x ^ (x >> 31);
    };
    auto fnv1a_str = [](const std::string& s) -> uint64_t {
        uint64_t h = 14695981039346656037ULL;
        for (unsigned char c : s) { h ^= c; h *= 1099511628211ULL; }
        return h;
    };

    for (size_t bi = 0; bi < bam_paths.size(); ++bi) {
        StreamingBamReader sr;
        int rc = 0;
        if (!sr.open(bam_paths[bi], rc)) return rc;
        per_bam_ref_names[bi] = sr.ref_names;
        per_bam_ref_lens[bi] = sr.ref_lens;
        per_bam_has_reads[bi].assign(sr.ref_names.size(), 0u);
        std::vector<int32_t> local_l2g(sr.ref_names.size());
        std::vector<uint64_t> local_ref_hash(sr.ref_names.size());
        for (size_t i = 0; i < sr.ref_names.size(); ++i) {
            local_l2g[i] = static_cast<int32_t>(i);
            local_ref_hash[i] = fnv1a_str(sr.ref_names[i]);
        }

        BamReadRec rec;
        int32_t prev_cid = -1, prev_start = -1, cur_bundle_e = -1;
        uint32_t cur_bundle_cnt = 0;
        int32_t active_bin_cid = -1;
        std::vector<uint32_t> chrom_bins, chrom_bins_fwd, chrom_bins_rev;
        std::vector<uint8_t> chrom_smask;
        std::string active_fa_chrom, active_fa_seq;
        int32_t cached_jm_cid = -1;
        std::map<std::pair<int32_t, int32_t>, int>* cached_jm = nullptr;

        auto ensure_chrom_bins = [&](int32_t rid) {
            if (rid == active_bin_cid) return;
            if (active_bin_cid >= 0 && !chrom_bins.empty()) {
                const std::string& cn = sr.ref_names[active_bin_cid];
                auto& dstb = cal.bins_by_chrom[cn];
                if (dstb.size() < chrom_bins.size()) dstb.resize(chrom_bins.size(), 0u);
                for (size_t bi2 = 0; bi2 < chrom_bins.size(); ++bi2) dstb[bi2] += chrom_bins[bi2];
                auto& dstp = cal.bins_plus_by_chrom[cn];
                if (dstp.size() < chrom_bins_fwd.size()) dstp.resize(chrom_bins_fwd.size(), 0u);
                for (size_t bi2 = 0; bi2 < chrom_bins_fwd.size(); ++bi2) dstp[bi2] += chrom_bins_fwd[bi2];
                auto& dstm = cal.bins_minus_by_chrom[cn];
                if (dstm.size() < chrom_bins_rev.size()) dstm.resize(chrom_bins_rev.size(), 0u);
                for (size_t bi2 = 0; bi2 < chrom_bins_rev.size(); ++bi2) dstm[bi2] += chrom_bins_rev[bi2];
                auto& dsts = cal.spliced_mask_by_chrom[cn];
                if (dsts.size() < chrom_smask.size()) dsts.resize(chrom_smask.size(), 0u);
                for (size_t bi2 = 0; bi2 < chrom_smask.size(); ++bi2) dsts[bi2] |= chrom_smask[bi2];
            }
            chrom_bins.clear(); chrom_bins_fwd.clear(); chrom_bins_rev.clear(); chrom_smask.clear();
            active_bin_cid = rid;
            if (rid >= 0 && static_cast<size_t>(rid) < sr.ref_lens.size() && sr.ref_lens[rid] > 0) {
                size_t nb = static_cast<size_t>((sr.ref_lens[rid] + 999) / 1000);
                chrom_bins.assign(nb, 0u);
                chrom_bins_fwd.assign(nb, 0u);
                chrom_bins_rev.assign(nb, 0u);
                chrom_smask.assign((nb + 7) >> 3, 0u);
            }
        };
        auto flush_chrom_bins = [&]() { ensure_chrom_bins(-1); };
        std::map<std::pair<int32_t, int32_t>, int32_t> p1_iv_sp;
        std::vector<std::pair<int32_t, int32_t>> p1_ex_spans;
        auto flush_p1_pre = [&]() {
            if (!p1_iv_sp.empty()) {
                std::sort(p1_ex_spans.begin(), p1_ex_spans.end());
                std::vector<int32_t> pref_max_e(p1_ex_spans.size(), 0);
                std::vector<std::pair<int32_t, int32_t>> merged_ex;
                int32_t cur_me = -1;
                for (size_t i = 0; i < p1_ex_spans.size(); ++i) {
                    cur_me = std::max(cur_me, p1_ex_spans[i].second);
                    pref_max_e[i] = cur_me;
                    if (merged_ex.empty() || p1_ex_spans[i].first > merged_ex.back().second + 50) {
                        merged_ex.push_back(p1_ex_spans[i]);
                    } else {
                        merged_ex.back().second = std::max(merged_ex.back().second, p1_ex_spans[i].second);
                    }
                }
                auto mark_ex_at = [&](int32_t pos) {
                    if (merged_ex.empty() || chrom_smask.empty() || active_bin_cid != prev_cid) return;
                    auto it = std::upper_bound(merged_ex.begin(), merged_ex.end(), std::make_pair(pos, INT32_MAX));
                    if (it != merged_ex.begin()) {
                        --it;
                        if (pos >= it->first - 1 && pos <= it->second + 1 && it->second > it->first) {
                            size_t bs = static_cast<size_t>(std::max(0, it->first) / 1000);
                            size_t be = static_cast<size_t>(std::max(0, it->second - 1) / 1000);
                            for (size_t bidx = bs; bidx <= be && (bidx >> 3) < chrom_smask.size(); ++bidx) {
                                chrom_smask[bidx >> 3] |= static_cast<uint8_t>(1u << (bidx & 7));
                            }
                        }
                    }
                };
                for (const auto& kv : p1_iv_sp) {
                    if (kv.second < 2) continue;
                    int32_t is = kv.first.first, ie = kv.first.second;
                    int32_t ilen = ie - is;
                    auto it_hi = std::lower_bound(p1_ex_spans.begin(), p1_ex_spans.end(), std::make_pair(ie, int32_t(-1)));
                    double ov_bp = 0.0;
                    for (size_t idx = static_cast<size_t>(it_hi - p1_ex_spans.begin()); idx > 0; --idx) {
                        if (pref_max_e[idx - 1] <= is) break;
                        const auto& ex = p1_ex_spans[idx - 1];
                        int32_t ov = std::min(ie, ex.second) - std::max(is, ex.first);
                        if (ov > 0) ov_bp += static_cast<double>(ov);
                    }
                    double u_depth = ov_bp / static_cast<double>(ilen);
                    // Only genuine majority-spliced introns (excludes 2-read aligner deletions inside high-depth exons)
                    if (u_depth < static_cast<double>(kv.second)) {
                        // Mask full contiguous flanking exons (not only junction-spanning overhangs) out of background
                        mark_ex_at(is);
                        mark_ex_at(ie);
                        p1_iv_us.push_back({u_depth, static_cast<double>(kv.second)});
                    }
                }
            }
            p1_iv_sp.clear();
            p1_ex_spans.clear();
        };

        while (sr.next_read(rec, local_l2g, umi_tag, cb_tag, nullptr, nullptr)) {
            ++bam_n_reads[bi];
            if (rec.ref_id >= 0 && static_cast<size_t>(rec.ref_id) < per_bam_has_reads[bi].size()) per_bam_has_reads[bi][rec.ref_id] = 1u;
            {
                uint64_t rh = local_ref_hash[rec.ref_id];
                rh = splitmix64(rh ^ (static_cast<uint64_t>(static_cast<uint32_t>(rec.start)) << 32) ^ static_cast<uint32_t>(rec.end));
                rh = splitmix64(rh ^ (static_cast<uint64_t>(rec.flag) << 16) ^ static_cast<uint64_t>(rec.introns.size()));
                if (!rec.introns.empty()) rh = splitmix64(rh ^ (static_cast<uint64_t>(static_cast<uint32_t>(rec.introns[0].first)) << 32) ^ static_cast<uint32_t>(rec.introns[0].second));
                bam_content_hash[bi] += rh;
            }
            if (rec.ref_id < prev_cid || (rec.ref_id == prev_cid && rec.bam_pos < prev_start)) {
                any_bam_unsorted = true;
            }
            if (rec.ref_id != prev_cid || rec.bam_pos > cur_bundle_e + 50) {
                if (cur_bundle_cnt >= 2) ++est_loci_cnt;
                flush_p1_pre();
                cur_bundle_e = rec.end;
                cur_bundle_cnt = 1;
            } else {
                cur_bundle_e = std::max(cur_bundle_e, rec.end);
                if (cur_bundle_cnt < 2) ++cur_bundle_cnt;
            }
            prev_cid = rec.ref_id;
            prev_start = rec.bam_pos;

            int32_t abp = 0;
            for (const auto& ex : rec.exons) {
                abp += (ex.second - ex.first);
                if (ex.second - ex.first >= 16) p1_ex_spans.push_back(ex);
            }
            if (abp > 0) { bam_err_num[bi] += static_cast<double>(rec.err_rate) * static_cast<double>(abp); bam_err_den[bi] += static_cast<double>(abp); }
            for (const auto& iv : rec.introns) ++p1_iv_sp[iv];
            len_hist.add(abp);
            if (bi < n_bams_cap) {
                se_len_hist[bi].add(abp);
                if (rec.introns.empty() && ((rec.flag & 0x1u) != 0) && ((rec.flag & 0x8u) == 0) &&
                    rec.next_ref_id == rec.ref_id && rec.tlen >= abp && rec.tlen <= 2000) {
                    pe_len_hist[bi].add(rec.tlen);
                }
            }

            if (rec.introns.empty()) {
                ++total_unspliced_p1;
                ensure_chrom_bins(rec.ref_id);
                size_t bidx = static_cast<size_t>(rec.start / 1000);
                if (bidx < chrom_bins.size()) {
                    if (chrom_bins[bidx] < UINT32_MAX) ++chrom_bins[bidx];
                    bool is_pe = (rec.flag & 0x1u) != 0;
                    bool is_rev = (rec.flag & 0x10u) != 0;
                    bool is_r2 = is_pe && ((rec.flag & 0x80u) != 0) && ((rec.flag & 0x40u) == 0);
                    bool fwd_tx = is_r2 ? is_rev : !is_rev;
                    if (fwd_tx) { if (chrom_bins_fwd[bidx] < UINT32_MAX) ++chrom_bins_fwd[bidx]; }
                    else { if (chrom_bins_rev[bidx] < UINT32_MAX) ++chrom_bins_rev[bidx]; }
                }
            } else {
                ensure_chrom_bins(rec.ref_id);
                for (const auto& ex : rec.exons) {
                    if (ex.second <= ex.first) continue;
                    size_t bs = static_cast<size_t>(ex.first / 1000);
                    size_t be = static_cast<size_t>((ex.second - 1) / 1000);
                    for (size_t bidx = bs; bidx <= be && (bidx >> 3) < chrom_smask.size(); ++bidx) {
                        chrom_smask[bidx >> 3] |= static_cast<uint8_t>(1u << (bidx & 7));
                    }
                }
                {
                    if (rec.ref_id != cached_jm_cid) {
                        cached_jm_cid = rec.ref_id;
                        cached_jm = &sampled_juncs[sr.ref_names[rec.ref_id]];
                    }
                    auto& jm = *cached_jm;
                    for (const auto& iv : rec.introns) {
                        jm[iv] += 1;
                    }
                }
                char st = rec.strand;
                if (st == 0 && fai.loaded) {
                    const std::string& cn = sr.ref_names[rec.ref_id];
                    if (cn != active_fa_chrom) { fai.fetch_chrom(cn, active_fa_seq); active_fa_chrom = cn; }
                    int pv = 0, mv = 0;
                    std::string mt;
                    for (const auto& iv : rec.introns) {
                        if (get_dinuc_motif_code(&active_fa_seq, iv.first, iv.second, '+', mt)) {
                            if (mt == "GTAG" || mt == "GCAG" || mt == "ATAC") ++pv;
                            else if (mt == "CTAC" || mt == "CTGC" || mt == "GTAT") ++mv;
                        }
                    }
                    if (pv > mv) st = '+';
                    else if (mv > pv) st = '-';
                }
                if (st == '+' || st == '-') {
                    bool is_pe = (rec.flag & 0x1u) != 0;
                    bool is_rev = (rec.flag & 0x10u) != 0;
                    bool is_r2 = is_pe && ((rec.flag & 0x80u) != 0) && ((rec.flag & 0x40u) == 0);
                    char rd = is_rev ? '-' : '+';
                    if (!is_pe) { if (st == rd) ++se_f; else ++se_r; }
                    else { bool fm = is_r2 ? (st != rd) : (st == rd); if (fm) ++pe_f; else ++pe_r; }
                }
            }
        }
        if (cur_bundle_cnt >= 2) ++est_loci_cnt;
        flush_p1_pre();
        flush_chrom_bins();
        if (sr.err_code != 0) return sr.err_code;
    }
    if (any_bam_unsorted) return -8;

    // Order-invariant canonical BAM permutation from Pass-1 alignment content (filename-independent):
    // ensures identical channel_id numbering, ch_models, ref_names, FP accumulation order, and Pass-2 merge
    // for every permutation of input BAM arguments (e.g., [PE, dRNA] == [dRNA, PE]).
    std::vector<size_t> bam_perm(bam_paths.size());
    std::iota(bam_perm.begin(), bam_perm.end(), 0);
    if (bam_paths.size() > 1) {
        auto bam_sig = [&](size_t bi) {
            int32_t se_med = (bi < n_bams_cap && se_len_hist[bi].total > 0) ? se_len_hist[bi].quantile(0.5) : 0;
            int32_t pe_med = (bi < n_bams_cap && pe_len_hist[bi].total > 0) ? pe_len_hist[bi].quantile(0.5) : 0;
            uint64_t pe_tot = (bi < n_bams_cap) ? pe_len_hist[bi].total : 0ULL;
            return std::make_tuple(se_med, pe_med, bam_n_reads[bi], pe_tot, bam_content_hash[bi]);
        };
        std::sort(bam_perm.begin(), bam_perm.end(), [&](size_t a, size_t b) {
            auto sa = bam_sig(a), sb = bam_sig(b);
            if (sa != sb) return sa < sb;
            return a < b;
        });
    }
    double p1_err_num = 0.0, p1_err_den = 0.0;
    for (size_t cbi = 0; cbi < bam_paths.size(); ++cbi) {
        size_t orig_bi = bam_perm[cbi];
        p1_err_num += bam_err_num[orig_bi];
        p1_err_den += bam_err_den[orig_bi];
    }
    if (bam_paths.size() == 1) {
        const auto& rnames = per_bam_ref_names[0];
        const auto& rlens = per_bam_ref_lens[0];
        bam_l2g[0].resize(rnames.size(), -1);
        for (size_t i = 0; i < rnames.size(); ++i) {
            int32_t gid = static_cast<int32_t>(ref_names.size());
            ref_map[rnames[i]] = gid;
            ref_names.push_back(rnames[i]);
            ref_lens.push_back(rlens[i]);
            bam_l2g[0][i] = gid;
        }
    } else {
        // Order-invariant Kahn topological sort over aligned contigs across all input BAMs:
        // produces a single CLI-order-independent global contig order monotone for every BAM
        // whenever a common ordering exists (e.g., [chr1, chr2] + [chr1, chr1_alt, chr2]),
        // and returns -8 only on a genuine cross-BAM contig ordering cycle.
        std::map<std::string, int32_t> all_len_by_sn;
        std::set<std::string> used_sns;
        std::map<std::string, std::set<std::string>> topo_adj;
        std::map<std::string, int> topo_indeg;
        for (size_t cbi = 0; cbi < bam_paths.size(); ++cbi) {
            size_t orig_bi = bam_perm[cbi];
            const auto& rnames = per_bam_ref_names[orig_bi];
            const auto& rlens = per_bam_ref_lens[orig_bi];
            std::string prev_used;
            for (size_t i = 0; i < rnames.size(); ++i) {
                if (!all_len_by_sn.count(rnames[i])) all_len_by_sn[rnames[i]] = rlens[i];
                if (per_bam_has_reads[orig_bi][i]) {
                    used_sns.insert(rnames[i]);
                    topo_indeg.try_emplace(rnames[i], 0);
                    if (!prev_used.empty() && prev_used != rnames[i]) {
                        if (topo_adj[prev_used].insert(rnames[i]).second) {
                            ++topo_indeg[rnames[i]];
                        }
                    }
                    prev_used = rnames[i];
                }
            }
        }
        std::priority_queue<std::string, std::vector<std::string>, std::greater<std::string>> ready;
        for (const auto& kv : topo_indeg) {
            if (kv.second == 0) ready.push(kv.first);
        }
        std::vector<std::string> topo_used;
        topo_used.reserve(used_sns.size());
        while (!ready.empty()) {
            std::string u = ready.top();
            ready.pop();
            topo_used.push_back(u);
            auto ait = topo_adj.find(u);
            if (ait != topo_adj.end()) {
                for (const auto& v : ait->second) {
                    if (--topo_indeg[v] == 0) ready.push(v);
                }
            }
        }
        if (topo_used.size() != used_sns.size()) return -8;
        for (const auto& sn : topo_used) {
            int32_t gid = static_cast<int32_t>(ref_names.size());
            ref_map[sn] = gid;
            ref_names.push_back(sn);
            ref_lens.push_back(all_len_by_sn[sn]);
        }
        for (const auto& kv : all_len_by_sn) {
            if (!ref_map.count(kv.first)) {
                int32_t gid = static_cast<int32_t>(ref_names.size());
                ref_map[kv.first] = gid;
                ref_names.push_back(kv.first);
                ref_lens.push_back(kv.second);
            }
        }
        for (size_t cbi = 0; cbi < bam_paths.size(); ++cbi) {
            size_t orig_bi = bam_perm[cbi];
            const auto& rnames = per_bam_ref_names[orig_bi];
            bam_l2g[orig_bi].resize(rnames.size(), -1);
            int32_t prev_used_gid = -1;
            for (size_t i = 0; i < rnames.size(); ++i) {
                int32_t gid = ref_map[rnames[i]];
                bam_l2g[orig_bi][i] = gid;
                if (per_bam_has_reads[orig_bi][i]) {
                    if (gid < prev_used_gid) return -8;
                    prev_used_gid = gid;
                }
            }
        }
    }

    if (stranded_mode == 1) cal.se_mode = cal.pe_mode = 1;
    else if (stranded_mode == 2) cal.se_mode = cal.pe_mode = 2;
    else if (stranded_mode == 3) cal.se_mode = cal.pe_mode = 3;
    else {
        if (se_f + se_r >= 20) {
            if (static_cast<double>(se_f) / (se_f + se_r) >= 0.85) cal.se_mode = 1;
            else if (static_cast<double>(se_r) / (se_f + se_r) >= 0.85) cal.se_mode = 2;
        }
        if (pe_f + pe_r >= 20) {
            if (static_cast<double>(pe_f) / (pe_f + pe_r) >= 0.85) cal.pe_mode = 1;
            else if (static_cast<double>(pe_r) / (pe_f + pe_r) >= 0.85) cal.pe_mode = 2;
        }
    }
    int eff_sm = (cal.pe_mode != 3) ? cal.pe_mode : cal.se_mode;
    if (eff_sm == 2) {
        std::swap(cal.bins_plus_by_chrom, cal.bins_minus_by_chrom);
    } else if (eff_sm != 1) {
        cal.bins_plus_by_chrom.clear();
        cal.bins_minus_by_chrom.clear();
    }

    if (len_hist.total > 0) {
        cal.med_read_len_bp = static_cast<double>(len_hist.quantile(0.5));
        int32_t lr_med = len_hist.quantile(0.5, 250);
        if (lr_med > 0) cal.med_long_read_len_bp = static_cast<double>(lr_med);
    }
    auto make_qbins = [](const ExactLenHist& hist, double fallback) -> std::vector<FragLenBin> {
        if (hist.total == 0) return {{fallback, 1.0}};
        constexpr int B = 16;
        std::map<int32_t, double> merged;
        for (int b = 0; b < B; ++b) {
            int32_t fv = std::max<int32_t>(15, hist.quantile((b + 0.5) / static_cast<double>(B)));
            merged[fv] += 1.0 / B;
        }
        std::vector<FragLenBin> out;
        out.reserve(merged.size());
        for (const auto& kv : merged) out.push_back({static_cast<double>(kv.first), kv.second});
        return out;
    };
    cal.ch_models.resize(n_bams_cap * 2);
    for (size_t cbi = 0; cbi < n_bams_cap; ++cbi) {
        size_t orig_bi = bam_perm[cbi];
        if (orig_bi < n_bams_cap) {
            auto sb = make_qbins(se_len_hist[orig_bi], cal.med_read_len_bp);
            double r_med = (se_len_hist[orig_bi].total == 0) ? cal.med_read_len_bp : static_cast<double>(se_len_hist[orig_bi].quantile(0.5));
            cal.ch_models[2 * cbi] = {sb, r_med};
            if (pe_len_hist[orig_bi].total >= 10) {
                cal.ch_models[2 * cbi + 1] = {make_qbins(pe_len_hist[orig_bi], 2.0 * r_med), r_med};
            } else {
                cal.ch_models[2 * cbi + 1] = {{{std::max(r_med + 20.0, 2.0 * r_med), 1.0}}, r_med};
            }
        } else {
            cal.ch_models[2 * cbi] = {{{cal.med_read_len_bp, 1.0}}, cal.med_read_len_bp};
            cal.ch_models[2 * cbi + 1] = {{{std::max(cal.med_read_len_bp + 20.0, 2.0 * cal.med_read_len_bp), 1.0}}, cal.med_read_len_bp};
        }
    }

    uint64_t total_g_bp = 1, unmasked_unspl = 0, unmasked_bp = 0;
    for (size_t ci = 0; ci < ref_names.size(); ++ci) {
        int32_t clen = std::max(ref_lens[ci], 0);
        total_g_bp += static_cast<uint64_t>(clen);
        auto itb = cal.bins_by_chrom.find(ref_names[ci]);
        if (itb == cal.bins_by_chrom.end()) continue;
        const auto& bv = itb->second;
        auto itm = cal.spliced_mask_by_chrom.find(ref_names[ci]);
        const std::vector<uint8_t>* smask = (itm != cal.spliced_mask_by_chrom.end()) ? &itm->second : nullptr;
        for (size_t bi = 0; bi < bv.size(); ++bi) {
            if (!smask || (bi >> 3) >= smask->size() || (((*smask)[bi >> 3] >> (bi & 7)) & 1u) == 0u) {
                unmasked_unspl += bv[bi];
                int64_t rem = static_cast<int64_t>(clen) - static_cast<int64_t>(bi) * 1000;
                if (rem > 0) unmasked_bp += static_cast<uint64_t>(std::min<int64_t>(1000, rem));
            }
        }
    }
    cal.bg_density_per_bp = (unmasked_bp > 0)
        ? (static_cast<double>(unmasked_unspl) / static_cast<double>(unmasked_bp))
        : (static_cast<double>(total_unspliced_p1) / static_cast<double>(total_g_bp));
    // Derived Beta-Binomial retained-intron null rate (zero count cutoff, zero picked quantile):
    // Symmetric Cauchy IRLS over length-invariant per-base intronic depth u_depth = ov_bp / ilen across all
    // Pass-1 majority-spliced introns (initialized at the s-weighted median so true RI/alt-exon outliers cannot trap it),
    // estimating pooled background rate rho and between-intron overdispersion phi_pre, floored by exact
    // two-dinucleotide splice-error probability (1 - (1 - e_lib)^2)^2.
    {
        double e_lib = (p1_err_den > 0.0) ? std::max(0.002, std::min(0.25, p1_err_num / p1_err_den)) : 0.005;
        double p_dinuc_fail = 1.0 - (1.0 - e_lib) * (1.0 - e_lib);
        double p_both_fail = p_dinuc_fail * p_dinuc_fail;
        double rho = 0.05;
        double phi_pre = 0.05;
        if (!p1_iv_us.empty()) {
            std::sort(p1_iv_us.begin(), p1_iv_us.end());
            std::vector<std::pair<double, double>> rw;
            rw.reserve(p1_iv_us.size());
            double tot_sw = 0.0;
            for (const auto& us : p1_iv_us) {
                rw.push_back({us.first / (us.first + us.second), us.second});
                tot_sw += us.second;
            }
            std::sort(rw.begin(), rw.end());
            double acc_w = 0.0;
            rho = rw.front().first;
            for (const auto& pr : rw) {
                acc_w += pr.second;
                if (acc_w >= 0.5 * tot_sw) { rho = pr.first; break; }
            }
            rho = std::max(0.001, std::min(0.25, rho));
            for (int it = 0; it < 6; ++it) {
                double wu = 0.0, wn = 0.0;
                double r_cur = std::max(1e-4, std::min(0.5, rho));
                for (const auto& us : p1_iv_us) {
                    double n = us.first + us.second;
                    double mu = r_cur * n;
                    double var = mu * (1.0 - r_cur) + phi_pre * mu * mu;
                    double z = std::fabs(us.first - mu) / std::sqrt(std::max(var, 1.0));
                    double w = 1.0 / (1.0 + z * z);
                    wu += w * us.first;
                    wn += w * n;
                }
                rho = (wu + 0.5) / (wn + 10.0);
                double r_upd = std::max(1e-4, std::min(0.5, std::max(p_both_fail, rho)));
                double num_phi = 0.0, den_phi = 0.0;
                for (const auto& us : p1_iv_us) {
                    double n = us.first + us.second;
                    double mu = r_upd * n;
                    double var = mu * (1.0 - r_upd) + phi_pre * mu * mu;
                    double z_pos = (us.first > mu) ? ((us.first - mu) / std::sqrt(std::max(var, 1.0))) : 0.0;
                    double w = 1.0 / (1.0 + z_pos * z_pos);
                    double excess = (us.first - mu) * (us.first - mu) - mu * (1.0 - r_upd);
                    num_phi += w * excess;
                    den_phi += w * mu * mu;
                }
                if (den_phi > 10.0) {
                    phi_pre = std::max(0.05, std::min(2.0, num_phi / den_phi));
                }
            }
        }
        double rho_adj = rho * (1.0 + std::sqrt(std::max(0.0, phi_pre - 0.05)));
        cal.ret_intron_null = std::min(0.25, std::max(p_both_fail, rho_adj));
    }

    if (fai.loaded && !sampled_juncs.empty()) {
        std::string cseq, m_fwd, m_rev;
        for (const auto& [cn, jmap] : sampled_juncs) {
            if (!fai.fetch_chrom(cn, cseq)) continue;
            for (const auto& [iv, cnt] : jmap) {
                if (cnt < 2) continue;
                if (get_dinuc_motif_code(&cseq, iv.first, iv.second, '+', m_fwd) &&
                    get_dinuc_motif_code(&cseq, iv.first, iv.second, '-', m_rev)) {
                    std::string key = (m_fwd == "GTAG" || m_fwd == "GCAG" || m_fwd == "ATAC") ? m_fwd :
                                      ((m_rev == "GTAG" || m_rev == "GCAG" || m_rev == "ATAC") ? m_rev : m_fwd);
                    cal.global_motif_cnts[key] += static_cast<double>(cnt);
                    cal.global_motif_tot += static_cast<double>(cnt);
                }
            }
        }
        if (cal.global_motif_tot > 0.0) {
            for (const auto& kv : cal.global_motif_cnts) {
                if (kv.second >= 0.01 * cal.global_motif_tot) cal.global_canon_motifs.insert(kv.first);
            }
        }
    }
    sampled_juncs.clear();

    cal.phi_lib = use_umi ? 0.0 : 0.05;
    cal.n_loci_est = std::max<int>(static_cast<int>(est_loci_cnt), 100);

    // Pass 2: Streaming coordinate-ordered bundle-by-bundle assembly
    std::unordered_map<std::string, uint32_t> cb_intern;
    std::vector<std::string> cb_names;
    bool need_cells = (use_umi != 0 || !out_cell_matrix.empty());

    std::vector<RefAssembledTx> all_txs;
    int global_locus_counter = 0;

    auto solve_chrom_batch = [&](
        int32_t cid,
        const std::string* fa_ptr,
        std::vector<BamReadRec>& batch_reads,
        int& locus_ctr_ref
    ) {
        if (batch_reads.empty()) return;
        bool need_start_sort = false;
        for (size_t i = 1; i < batch_reads.size(); ++i) {
            if (batch_reads[i].start < batch_reads[i - 1].start) { need_start_sort = true; break; }
        }
        if (need_start_sort) {
            std::stable_sort(batch_reads.begin(), batch_reads.end(),
                [](const BamReadRec& a, const BamReadRec& b) { return a.start < b.start; });
        }
        const std::string& cname = ref_names[cid];

        std::unordered_map<uint64_t, char> q_strand;
        for (auto& r : batch_reads) {
            if (r.strand == 0 && fa_ptr && !r.introns.empty()) {
                int pv = 0, mv = 0; std::string mt;
                for (const auto& iv : r.introns) {
                    if (get_dinuc_motif_code(fa_ptr, iv.first, iv.second, '+', mt)) {
                        if (mt == "GTAG" || mt == "GCAG" || mt == "ATAC") ++pv;
                        else if (mt == "CTAC" || mt == "CTGC" || mt == "GTAT") ++mv;
                    }
                }
                if (pv > mv) r.strand = '+';
                else if (mv > pv) r.strand = '-';
            }
            if (r.strand == 0) {
                bool is_pe = (r.flag & 0x1u) != 0;
                int mode = is_pe ? cal.pe_mode : cal.se_mode;
                if (mode == 1 || mode == 2) {
                    bool is_rev = (r.flag & 0x10u) != 0;
                    bool is_r2 = is_pe && ((r.flag & 0x80u) != 0) && ((r.flag & 0x40u) == 0);
                    char rd = is_rev ? '-' : '+', od = is_rev ? '+' : '-';
                    r.strand = (mode == 1) ? (is_r2 ? od : rd) : (is_r2 ? rd : od);
                }
            }
            if (((r.flag & 0x1u) != 0) && !(r.flag & 0x8u) && r.qname_hash != 0 && (r.strand == '+' || r.strand == '-'))
                q_strand[r.qname_hash] = r.strand;
        }
        for (auto& r : batch_reads) {
            if (((r.flag & 0x1u) != 0) && !(r.flag & 0x8u) && r.qname_hash != 0 && r.strand == 0) {
                auto it = q_strand.find(r.qname_hash);
                if (it != q_strand.end()) r.strand = it->second;
            }
        }
        q_strand.clear();

        std::vector<const BamReadRec*> st_plus, st_minus, st_un;
        for (const auto& r : batch_reads) {
            if (r.strand == '+') st_plus.push_back(&r);
            else if (r.strand == '-') st_minus.push_back(&r);
            else st_un.push_back(&r);
        }

        struct SpanLocus { char strand; int32_t s, e; std::vector<const BamReadRec*> rs; };
        std::vector<SpanLocus> cloci;

        auto cluster_frags = [&](const std::vector<const BamReadRec*>& src, char st_c) {
            if (src.empty()) return;
            std::vector<std::pair<uint64_t, const BamReadRec*>> by_q;
            by_q.reserve(src.size());
            std::vector<std::tuple<int32_t, int32_t, std::vector<const BamReadRec*>>> frags;
            for (const auto* r : src) {
                if (((r->flag & 0x1u) != 0) && !(r->flag & 0x8u) && r->qname_hash != 0) by_q.push_back({r->qname_hash, r});
                else frags.push_back({r->start, r->end, {r}});
            }
            std::stable_sort(by_q.begin(), by_q.end(), [](const auto& a, const auto& b) { return a.first < b.first; });
            for (size_t qi0 = 0; qi0 < by_q.size(); ) {
                size_t qi1 = qi0 + 1;
                while (qi1 < by_q.size() && by_q[qi1].first == by_q[qi0].first) ++qi1;
                int32_t smin = by_q[qi0].second->start, emax = by_q[qi0].second->end;
                for (size_t k = qi0; k < qi1; ++k) {
                    smin = std::min(smin, by_q[k].second->start);
                    emax = std::max(emax, by_q[k].second->end);
                }
                if (qi1 - qi0 > 1 && emax - smin <= 25000) {
                    std::vector<const BamReadRec*> ql;
                    ql.reserve(qi1 - qi0);
                    for (size_t k = qi0; k < qi1; ++k) ql.push_back(by_q[k].second);
                    frags.push_back({smin, emax, std::move(ql)});
                } else {
                    for (size_t k = qi0; k < qi1; ++k) frags.push_back({by_q[k].second->start, by_q[k].second->end, {by_q[k].second}});
                }
                qi0 = qi1;
            }
            std::sort(frags.begin(), frags.end(), [](const auto& a, const auto& b) { return std::get<0>(a) < std::get<0>(b); });
            std::vector<const BamReadRec*> cur = std::move(std::get<2>(frags[0]));
            int32_t cs = std::get<0>(frags[0]), ce = std::get<1>(frags[0]);
            for (size_t i = 1; i < frags.size(); ++i) {
                int32_t fs = std::get<0>(frags[i]), fe = std::get<1>(frags[i]);
                if (fs <= ce + 50) {
                    auto& fl = std::get<2>(frags[i]);
                    cur.insert(cur.end(), fl.begin(), fl.end());
                    ce = std::max(ce, fe);
                } else {
                    cloci.push_back({st_c, cs, ce, std::move(cur)});
                    cur = std::move(std::get<2>(frags[i]));
                    cs = fs; ce = fe;
                }
            }
            cloci.push_back({st_c, cs, ce, std::move(cur)});
        };

        cluster_frags(st_plus, '+');
        cluster_frags(st_minus, '-');

        if (!st_un.empty()) {
            std::sort(st_un.begin(), st_un.end(), [](const auto* a, const auto* b) { return a->start < b->start; });
            struct UnSpan { int32_t s, e; std::vector<const BamReadRec*> rs; };
            std::vector<UnSpan> uspans;
            for (const auto* r : st_un) {
                if (!uspans.empty() && r->start <= uspans.back().e + 50) {
                    uspans.back().rs.push_back(r);
                    uspans.back().e = std::max(uspans.back().e, r->end);
                } else uspans.push_back({r->start, r->end, {r}});
            }
            std::sort(cloci.begin(), cloci.end(), [](const auto& a, const auto& b) { return a.s < b.s; });
            std::vector<const BamReadRec*> pure_un;
            size_t l_ptr = 0;
            for (auto& us : uspans) {
                while (l_ptr < cloci.size() && cloci[l_ptr].e + 50 < us.s) ++l_ptr;
                std::vector<size_t> ov_p, ov_m;
                for (size_t k = l_ptr; k < cloci.size() && cloci[k].s <= us.e + 50; ++k) {
                    if (cloci[k].e + 50 >= us.s) {
                        if (cloci[k].strand == '+') ov_p.push_back(k);
                        else ov_m.push_back(k);
                    }
                }
                if (ov_p.empty() && ov_m.empty()) {
                    pure_un.insert(pure_un.end(), us.rs.begin(), us.rs.end());
                } else {
                    auto merge_strand = [&](const std::vector<size_t>& idxs) {
                        if (idxs.empty()) return;
                        size_t dst = idxs[0];
                        cloci[dst].rs.insert(cloci[dst].rs.end(), us.rs.begin(), us.rs.end());
                        cloci[dst].s = std::min(cloci[dst].s, us.s);
                        cloci[dst].e = std::max(cloci[dst].e, us.e);
                        for (size_t j = 1; j < idxs.size(); ++j) {
                            size_t src = idxs[j];
                            cloci[dst].rs.insert(cloci[dst].rs.end(), cloci[src].rs.begin(), cloci[src].rs.end());
                            cloci[dst].s = std::min(cloci[dst].s, cloci[src].s);
                            cloci[dst].e = std::max(cloci[dst].e, cloci[src].e);
                            cloci[src].rs.clear();
                            cloci[src].e = -1000;
                        }
                    };
                    merge_strand(ov_p);
                    merge_strand(ov_m);
                }
            }
            cloci.erase(std::remove_if(cloci.begin(), cloci.end(), [](const SpanLocus& l) { return l.rs.empty(); }), cloci.end());
            cluster_frags(pure_un, '.');
        }

        size_t n_j = cloci.size();
        int base_idx = locus_ctr_ref;
        locus_ctr_ref += static_cast<int>(n_j);
        std::vector<std::vector<RefAssembledTx>> per_job(n_j);

        std::vector<size_t> order(n_j);
        std::iota(order.begin(), order.end(), 0);
        std::sort(order.begin(), order.end(), [&](size_t a, size_t b) {
            if (cloci[a].rs.size() != cloci[b].rs.size()) return cloci[a].rs.size() > cloci[b].rs.size();
            return a < b;
        });
#pragma omp parallel for schedule(dynamic, 1)
        for (size_t oi = 0; oi < n_j; ++oi) {
            size_t i = order[oi];
            per_job[i] = process_raw_bundle_cpp(
                cname, cloci[i].strand, base_idx + static_cast<int>(i) + 1,
                cloci[i].rs, fa_ptr, cal, guide, use_umi != 0);
        }
        for (auto& v : per_job) for (auto& tx : v) all_txs.push_back(std::move(tx));
        batch_reads.clear();
        if (batch_reads.capacity() > 1048576u) std::vector<BamReadRec>().swap(batch_reads);
    };

    auto next_pe_bound = [](const BamReadRec& r) -> int32_t {
        bool is_pe = ((r.flag & 0x1u) != 0) && ((r.flag & 0x8u) == 0);
        if (is_pe && r.next_ref_id == r.ref_id && r.next_pos >= r.start && r.next_pos - r.start <= 25000)
            return r.next_pos + 1000;
        return -1;
    };

    constexpr size_t kBatchReadLimit = 262144;
    constexpr int kBatchBundleLimit = 128;

    if (bam_paths.size() == 1) {
        StreamingBamReader sr;
        int rc = 0;
        if (!sr.open(bam_paths[0], rc)) return rc;
        BamReadRec rec;
        int32_t active_cid = -1, cur_bundle_end = -1, open_pe_end = -1;
        std::string active_fa_seq;
        const std::string* active_fa_ptr = nullptr;
        std::vector<BamReadRec> batch_reads;
        int n_closed_bundles = 0;

        while (sr.next_read(rec, bam_l2g[0], umi_tag, cb_tag,
                            need_cells ? &cb_intern : nullptr,
                            need_cells ? &cb_names : nullptr)) {
            int32_t pb = next_pe_bound(rec);
            if (rec.ref_id != active_cid) {
                if (!batch_reads.empty()) solve_chrom_batch(active_cid, active_fa_ptr, batch_reads, global_locus_counter);
                active_cid = rec.ref_id;
                active_fa_seq.clear();
                active_fa_ptr = (fai.loaded && fai.fetch_chrom(ref_names[active_cid], active_fa_seq)) ? &active_fa_seq : nullptr;
                cur_bundle_end = rec.end;
                open_pe_end = pb;
                n_closed_bundles = 0;
            } else if (rec.bam_pos > cur_bundle_end + 50 && rec.bam_pos > open_pe_end) {
                ++n_closed_bundles;
                if (batch_reads.size() >= kBatchReadLimit || n_closed_bundles >= kBatchBundleLimit) {
                    solve_chrom_batch(active_cid, active_fa_ptr, batch_reads, global_locus_counter);
                    n_closed_bundles = 0;
                }
                cur_bundle_end = rec.end;
                open_pe_end = pb;
            } else {
                cur_bundle_end = std::max(cur_bundle_end, rec.end);
                if (pb > open_pe_end) open_pe_end = pb;
            }
            batch_reads.push_back(std::move(rec));
        }
        if (sr.err_code != 0) return sr.err_code;
        if (!batch_reads.empty() && active_cid >= 0)
            solve_chrom_batch(active_cid, active_fa_ptr, batch_reads, global_locus_counter);
    } else {
        std::vector<StreamingBamReader> readers(bam_paths.size());
        std::vector<BamReadRec> heads(bam_paths.size());
        std::vector<bool> alive(bam_paths.size(), false);
        for (size_t bi = 0; bi < bam_paths.size(); ++bi) {
            size_t orig_bi = bam_perm[bi];
            int rc = 0;
            if (!readers[bi].open(bam_paths[orig_bi], rc)) return rc;
            alive[bi] = readers[bi].next_read(heads[bi], bam_l2g[orig_bi], umi_tag, cb_tag,
                                              need_cells ? &cb_intern : nullptr,
                                              need_cells ? &cb_names : nullptr);
            if (readers[bi].err_code != 0) return readers[bi].err_code;
        }
        struct HeapNode { int32_t cid; int32_t start; size_t bi; };
        auto cmp = [](const HeapNode& a, const HeapNode& b) {
            if (a.cid != b.cid) return a.cid > b.cid;
            if (a.start != b.start) return a.start > b.start;
            return a.bi > b.bi;
        };
        std::priority_queue<HeapNode, std::vector<HeapNode>, decltype(cmp)> pq(cmp);
        for (size_t bi = 0; bi < bam_paths.size(); ++bi) if (alive[bi]) pq.push({heads[bi].ref_id, heads[bi].bam_pos, bi});

        int32_t active_cid = -1, cur_bundle_end = -1, open_pe_end = -1;
        std::string active_fa_seq;
        const std::string* active_fa_ptr = nullptr;
        std::vector<BamReadRec> batch_reads;
        int n_closed_bundles = 0;

        while (!pq.empty()) {
            auto top = pq.top(); pq.pop();
            size_t bi = top.bi;
            BamReadRec rec = std::move(heads[bi]);
            rec.bam_idx = static_cast<uint8_t>(std::min<size_t>(bi, 126));
            if (bi > 0 && rec.qname_hash != 0) rec.qname_hash ^= static_cast<uint64_t>(bi) * 0x9e3779b97f4a7c15ULL;
            alive[bi] = readers[bi].next_read(heads[bi], bam_l2g[bam_perm[bi]], umi_tag, cb_tag,
                                              need_cells ? &cb_intern : nullptr,
                                              need_cells ? &cb_names : nullptr);
            if (readers[bi].err_code != 0) return readers[bi].err_code;
            if (alive[bi]) pq.push({heads[bi].ref_id, heads[bi].bam_pos, bi});

            int32_t pb = next_pe_bound(rec);
            if (rec.ref_id != active_cid) {
                if (!batch_reads.empty() && active_cid >= 0)
                    solve_chrom_batch(active_cid, active_fa_ptr, batch_reads, global_locus_counter);
                active_cid = rec.ref_id;
                active_fa_seq.clear();
                active_fa_ptr = (fai.loaded && fai.fetch_chrom(ref_names[active_cid], active_fa_seq)) ? &active_fa_seq : nullptr;
                cur_bundle_end = rec.end;
                open_pe_end = pb;
                n_closed_bundles = 0;
            } else if (rec.bam_pos > cur_bundle_end + 50 && rec.bam_pos > open_pe_end) {
                ++n_closed_bundles;
                if (batch_reads.size() >= kBatchReadLimit || n_closed_bundles >= kBatchBundleLimit) {
                    solve_chrom_batch(active_cid, active_fa_ptr, batch_reads, global_locus_counter);
                    n_closed_bundles = 0;
                }
                cur_bundle_end = rec.end;
                open_pe_end = pb;
            } else {
                cur_bundle_end = std::max(cur_bundle_end, rec.end);
                if (pb > open_pe_end) open_pe_end = pb;
            }
            batch_reads.push_back(std::move(rec));
        }
        if (!batch_reads.empty() && active_cid >= 0)
            solve_chrom_batch(active_cid, active_fa_ptr, batch_reads, global_locus_counter);
    }

    // In strictly unstranded libraries, suppress unstranded single-exon shadows overlapping called multi-exon exons
    // and deduplicate overlapping '.' single-exon calls produced when phantom +/- bundles both lose their introns.
    if (cal.se_mode == 3 && cal.pe_mode == 3 && !all_txs.empty()) {
        std::unordered_map<std::string, std::vector<std::pair<int32_t, int32_t>>> me_exons_by_ch;
        for (const auto& tx : all_txs) {
            if (tx.exons.size() >= 2) {
                auto& v = me_exons_by_ch[tx.chrom];
                for (const auto& ex : tx.exons) v.push_back(ex);
            }
        }
        std::unordered_map<std::string, std::vector<int32_t>> me_pref_max;
        for (auto& kv : me_exons_by_ch) {
            auto& v = kv.second;
            std::sort(v.begin(), v.end());
            auto& pm = me_pref_max[kv.first];
            pm.resize(v.size());
            int32_t mx = INT32_MIN;
            for (size_t i = 0; i < v.size(); ++i) { mx = std::max(mx, v[i].second); pm[i] = mx; }
        }
        auto overlaps_me_exon = [&](const std::string& ch, int32_t s, int32_t e) -> bool {
            auto it = me_exons_by_ch.find(ch);
            if (it == me_exons_by_ch.end() || it->second.empty()) return false;
            const auto& v = it->second;
            const auto& pm = me_pref_max[ch];
            auto ub = std::upper_bound(v.begin(), v.end(), std::make_pair(e, INT32_MAX));
            if (ub == v.begin()) return false;
            size_t idx = static_cast<size_t>(ub - v.begin()) - 1;
            return pm[idx] >= s;
        };
        std::vector<uint8_t> keep(all_txs.size(), 1);
        std::vector<size_t> se_dot_idxs;
        for (size_t i = 0; i < all_txs.size(); ++i) {
            const auto& tx = all_txs[i];
            if (tx.exons.size() == 1 && tx.strand == '.') {
                if (overlaps_me_exon(tx.chrom, tx.exons[0].first, tx.exons[0].second)) {
                    keep[i] = 0;
                } else {
                    se_dot_idxs.push_back(i);
                }
            }
        }
        // Deduplicate overlapping '.' single-exon calls (e.g., paired phantom +/- copies of identical unstranded reads)
        std::sort(se_dot_idxs.begin(), se_dot_idxs.end(), [&](size_t a, size_t b) {
            if (all_txs[a].abundance != all_txs[b].abundance) return all_txs[a].abundance > all_txs[b].abundance;
            int32_t la = all_txs[a].exons[0].second - all_txs[a].exons[0].first;
            int32_t lb = all_txs[b].exons[0].second - all_txs[b].exons[0].first;
            if (la != lb) return la > lb;
            if (all_txs[a].chrom != all_txs[b].chrom) return all_txs[a].chrom < all_txs[b].chrom;
            if (all_txs[a].exons[0].first != all_txs[b].exons[0].first) return all_txs[a].exons[0].first < all_txs[b].exons[0].first;
            return all_txs[a].exons[0].second < all_txs[b].exons[0].second;
        });
        // O(N log N) disjoint-interval deduplication via std::set keyed by (start, end)
        std::unordered_map<std::string, std::set<std::pair<int32_t, int32_t>>> kept_se_by_ch;
        for (size_t idx : se_dot_idxs) {
            const auto& tx = all_txs[idx];
            auto& ks = kept_se_by_ch[tx.chrom];
            int32_t s = tx.exons[0].first, e = tx.exons[0].second;
            auto it = ks.lower_bound({s, INT32_MIN});
            bool dup = false;
            if (it != ks.end() && it->first <= e) dup = true;
            if (!dup && it != ks.begin()) {
                auto pit = std::prev(it);
                if (pit->second >= s) dup = true;
            }
            if (dup) keep[idx] = 0;
            else ks.insert({s, e});
        }
        std::vector<RefAssembledTx> filt;
        filt.reserve(all_txs.size());
        for (size_t i = 0; i < all_txs.size(); ++i) {
            if (keep[i]) filt.push_back(std::move(all_txs[i]));
        }
        all_txs = std::move(filt);
    }

    // Assign strictly unique sequential per-chromosome gene_id / transcript_id (zero collision across split loci)
    {
        std::unordered_map<std::string, int> chrom_gene_ctr;
        std::unordered_map<std::string, std::string> raw_gid_to_clean;
        std::unordered_map<std::string, int> clean_gid_tx_ctr;
        for (auto& tx : all_txs) {
            auto it = raw_gid_to_clean.find(tx.gene_id);
            std::string clean_gid;
            if (it == raw_gid_to_clean.end()) {
                int gnum = ++chrom_gene_ctr[tx.chrom];
                clean_gid = "WEFT." + tx.chrom + "." + std::to_string(gnum);
                raw_gid_to_clean[tx.gene_id] = clean_gid;
            } else {
                clean_gid = it->second;
            }
            int tnum = ++clean_gid_tx_ctr[clean_gid];
            tx.gene_id = clean_gid;
            tx.transcript_id = clean_gid + "." + std::to_string(tnum);
        }
    }

    std::vector<double> rpk(all_txs.size(), 0.0);
    double sum_rpk = 0.0;
    for (size_t i = 0; i < all_txs.size(); ++i) {
        double kb = 0.0;
        for (auto [a, b] : all_txs[i].exons) kb += static_cast<double>(b - a + 1);
        kb = std::max(kb / 1000.0, 0.05);
        rpk[i] = all_txs[i].abundance / kb;
        sum_rpk += rpk[i];
    }
    double tpm_scale = (sum_rpk > 1e-12) ? (1e6 / sum_rpk) : 0.0;
    for (size_t i = 0; i < all_txs.size(); ++i) all_txs[i].tpm = rpk[i] * tpm_scale;

    std::ofstream gtf(out_gtf);
    if (!gtf) return -3;
#ifndef WEFT_VERSION_STR
#define WEFT_VERSION_STR "0.9.2"
#endif
    gtf << "# WEFT v" WEFT_VERSION_STR " reference-guided isoform assembly\n";
    gtf << std::fixed << std::setprecision(3);
    for (const auto& tx : all_txs) {
        int32_t ts = tx.exons.front().first, te = tx.exons.back().second;
        gtf << tx.chrom << "\tWEFT\ttranscript\t" << ts << "\t" << te << "\t1000\t" << tx.strand << "\t.\t"
            << "gene_id \"" << tx.gene_id << "\"; transcript_id \"" << tx.transcript_id
            << "\"; cov \"" << tx.abundance << "\"; TPM \"" << tx.tpm
            << "\"; delta_mdl \"" << tx.delta_mdl
            << "\"; phasing_certified \"" << (tx.phasing_certified ? "true" : "false")
            << "\"; unphased_bridges \"" << tx.n_unphased
            << "\"; cross_cell_phased \"" << (tx.cross_cell_phased ? "true" : "false") << "\";\n";
        for (size_t j = 0; j < tx.exons.size(); ++j) {
            gtf << tx.chrom << "\tWEFT\texon\t" << tx.exons[j].first << "\t" << tx.exons[j].second
                << "\t1000\t" << tx.strand << "\t.\t"
                << "gene_id \"" << tx.gene_id << "\"; transcript_id \"" << tx.transcript_id
                << "\"; exon_number \"" << (j + 1) << "\";\n";
        }
    }
    gtf.close();

    if (!out_fasta.empty() && fai.loaded) {
        std::ofstream fa(out_fasta);
        if (!fa) return -3;
        std::map<std::string, std::vector<size_t>> by_ch;
        for (size_t i = 0; i < all_txs.size(); ++i) by_ch[all_txs[i].chrom].push_back(i);
        std::string cseq;
        for (const auto& [cn, idxs] : by_ch) {
            if (!fai.fetch_chrom(cn, cseq)) continue;
            for (size_t i : idxs) {
                const auto& tx = all_txs[i];
                std::string seq;
                for (auto [a, b] : tx.exons) {
                    int32_t s0 = std::max(0, a - 1);
                    int32_t e0 = std::min(static_cast<int32_t>(cseq.size()), b);
                    if (e0 > s0) seq.append(cseq, static_cast<size_t>(s0), static_cast<size_t>(e0 - s0));
                }
                if (tx.strand == '-') {
                    std::reverse(seq.begin(), seq.end());
                    for (char& ch : seq) ch = rc_base_c(ch);
                }
                fa << ">" << tx.transcript_id << " gene=" << tx.gene_id
                   << " cov=" << std::fixed << std::setprecision(2) << tx.abundance
                   << " unphased_bridges=" << tx.n_unphased << "\n" << seq << "\n";
            }
        }
    }

    if (!out_cell_matrix.empty()) {
        std::ofstream cm(out_cell_matrix);
        if (!cm) return -3;
        cm << "cell_barcode\ttranscript_id\tgene_id\tcount\n";
        cm << std::fixed << std::setprecision(3);
        for (const auto& tx : all_txs) {
            for (const auto& kv : tx.cell_counts) {
                if (kv.first >= 1 && kv.first <= cb_names.size() && kv.second > 1e-6) {
                    cm << cb_names[kv.first - 1] << "\t" << tx.transcript_id << "\t"
                       << tx.gene_id << "\t" << kv.second << "\n";
                }
            }
        }
    }

    if (out_n_tx) *out_n_tx = static_cast<int>(all_txs.size());
    return 0;
}

}  // namespace weft
