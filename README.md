# WEFT

[![Paper PDF](https://img.shields.io/badge/Paper-PDF-b31b1b.svg)](https://github.com/openevidence/weft/blob/main/paper/WEFT.pdf)

**v0.10.1** · Unified zero-tuning, flagship-scale *de novo* and reference-guided isoform transcriptome assembler.

https://github.com/user-attachments/assets/e8701945-349e-4106-9721-095df32704f9

*Explainer film (4:30, 1080p60) — recorded on v0.5.0. Full 1080p60 master MP4 is attached to the [v0.5.0 release](https://github.com/openevidence/weft/releases/tag/v0.5.0).*

WEFT (`weft-asm`) assembles full-length isoforms from short reads, long reads (PacBio Iso-Seq, ONT cDNA and direct RNA), hybrid short + long data, and UMI-tagged single-cell RNA-seq. One streaming C++20/OpenMP engine runs with a reference genome or fully *de novo*, with zero tuning knobs.

It can also write a per-cell isoform matrix (`--cell-matrix`) and annotate *de novo* transcripts against proteins with [PARALLAX](https://pypi.org/project/parallax-align/).

> The linked PDF describes the v0.2.0 architecture; this README reflects v0.10.1.

## Known issues (0.10.1)

- **Reverse-complement asymmetry (unstranded short-read and mirrored reference modes):** Stranded libraries (`forward` / `reverse`) are directional by design. Unstranded long-read *de novo* assembly is **100% reverse-complement symmetric up to strand** (0 differing contigs on MinION 50K FASTQ, full 838K MinION, and real human WTC11 ONT direct RNA 100K; 5/5 real datasets match bit-for-bit at the Pass-0 router). Community PRs #16 and #18 make unstranded single-end and paired-end short-read *de novo* k-mer assembly RC-symmetric. Remaining asymmetry: mirrored reference-guided (*S. pombe* 1M PE: 17 of 2,466 intron chains [99.31%] and 241 of 3,632 exon boundaries [93.36%] differ). PacBio HiFi long reads now route to the long-read layout engine alongside ONT.
- **Independent whole-genome null gaps (v0.8.1 open evaluation; order bugs fixed in v0.9.0):** Hybrid multi-BAM argument-order drift (5,870 genome-wide diffs on human WTC11 PE + PacBio) and real MinION `@SQ`-reversal drift (10/78 calls) are both **0** in v0.9.0. Remaining open null items from the v0.8.1 evaluation: an intron-only 200K human BAM emits 463 single-exon calls (0 multi-exon; vs StringTie 3.0.3 161, Scallop2 1.1.2 3); clumpy depth gradients emit 6/Mb (0/Mb smooth; vs StringTie 3.0.3 8/Mb); and three-size structureless reference-guided nulls give 1/0/0 calls (0/0/0 on uniform 500/2,000/8,000-read carpets in v0.9.0); the spurious 2–3-read junction null moves slightly from 757 → 767 false calls with a reference (581 → 586 without). The v0.9.0 parallel BGZF reader is stricter than v0.8.3's `gzread` path (rejecting non-standard later blocks with `FNAME` flags and malformed headers).

- **Shared 100-bp adapter null (`null_ad100_5k`, pre-existing in v0.9.4):** 5,000 random 1.2-kb inserts sharing identical 100-bp 5'/3' ends route to the k-mer engine and emit 512 short adapter-tip contigs (512 -> 512, unchanged); 5,000 plain random-DNA and 60-bp shared-adapter nulls emit 0.
- **Paired-end reads with UMIs (pre-existing in v0.9.4):** When multiple paired fragments share the same cell barcode and UMI with equal read length, tie-breaking uses the read-name hash, so renaming reads can alter assembled transcripts on paired UMI data (single-end UMI and non-UMI data are unaffected).

## What's new in v0.10.1

- **3.9× to 8.9× faster and 1.2× to 3.9× lower peak RAM across 12 long-read panels (five largest: 5.9× to 8.9× and 2.9× to 3.9×):** Replaces flat syncmer hashing, scalar extension DP, and string-heavy consensus buffers with compact 2-bit/lossless read packing, sparse radix-sorted syncmer tables, runtime-dispatched AVX2 banded DP and intersection kernels, wavefront consensus polishing, and speculative parallel consolidation (`weft_lr_sync.hpp`).
- **100% bit-identical outputs across every dataset and mode:** All 12 real and simulated long-read panels produce byte-for-byte identical FASTA assemblies to v0.10.0 (WTC11 PacBio 130s → 14.6s and 1.48 → 0.51 GB; WTC11 ONT dRNA 187s → 27.2s and 2.41 → 0.63 GB; full 1.13M-read MinION 537s → 91.2s and 11.64 → 3.24 GB).
- **Thread-count hygiene & container quota respect:** Restores the caller's OpenMP thread setting on return from `assemble_denovo` and honors Linux cgroup CPU quotas when `threads=0` across paired-end and short-read routes as well as long-read routes.
- **No new tuning constants & full portability:** No new tuning constants; the 22 tracked constants are unchanged. Non-OpenMP and scalar/arm64 builds match bit-for-bit, ASan/UBSan and TSan are clean, and 161/161 tests pass. Very small or all-noise inputs can use slightly more memory than v0.10.0, and all-N input runs slower.

## What's new in v0.10.0

- **New self-calibrating long-read *de novo* engine:** Replaces single-pass minimizer clustering with open-syncmer chaining, mutual-overlap anti-chimera clustering, ligation-chimera splitting, peak-sharpness isoform separation, a closed-form Poisson error floor, and quality-weighted consensus polishing.
- **Whole-genome *de novo* long-read sweep:** Beats RNA-Bloom 2.0.1 on all four open human and mouse datasets by 31% to 88% in exact 1-to-1 isoform F1 while cutting PacBio peak memory more than twofold (see table below).
- **Compact panels and honest MinION trade-offs:** Under `eval_denovo`, F1 rises on chr22 ONT (91.78 to 94.04) and MinION 25K FASTQ (16.13 to 16.78) with higher recall across all six MinION slices, while SIRV ONT (83.31 vs 85.95) and deeper 7-gene MinION slices trade precision and chimera calls for recall.
- **Unchanged reference-guided, hybrid, and short-read modes:** Reference-guided, hybrid, SIRV-Set 4, paired-end *de novo*, and low-error (≤ 1.5%) single-end (< 250 nt) *de novo* code paths are byte-identical to v0.9.5.
- **Null calibration & portability:** Ties or beats v0.9.5 on all structureless, shuffle, seed, role-swap, ligation-chimera, STR, full-length depth-gradient, and 20–200 read/gene truncation nulls (deep 1,000–4,000 read/gene noisy truncation trade-off noted below), compiles without OpenMP, and passes 157 tests.

## What's new in v0.9.5

- **Paired-end BAM pairing fast path & Clang C++17 portability:** Adds a zero-allocation 2-entry fast path, hoisted multi-fragment buffers, splice-compatible mate ranking ahead of `node_gap == 0` overlaps, and a plain-reference UMI loop for Clang C++17 builds. Holds 11-panel mean 49.57 (0/11 drops) and 15M-pair human PE at 9,497 matched intron chains (alternated wall times unchanged within run-to-run noise).
- **Short-read *de novo* C++ `k_overlap` binding & post-2-opt dust pruning:** Passes `dag.k_overlap` to `weft_solve_locus_c` (0/2,000 C++/Python *de novo* mismatches, down from 94/2,000), extends `< 2.0`-molecule post-2-opt pruning to *de novo* mode, and adds lexicographic unstranded sort tie-breaking (**chr22 PE** 59.01 → **59.20**, **dmel PE** 5.91 → **5.92**, **pombe PE** 32.60 → 32.58 with unchanged alternated wall time).
- **Community PRs #16, #17, and #18 (Kevin Rajan `@kvnloo`):** Exact RC symmetry for unstranded SE and paired-end FR/RF k-mer assembly plus canonical pure-cycle starts and contained-mate suffixing (reverse chr22 PE 54.73 → 59.01, trading precision 81.7 → 78.0% and chimeras 4.81 → 8.47%; SIRV PE 48.60 → 52.42).
- **Zero new internal constants (`20` open unchanged) & unchanged noisy long-read *de novo*:** `weft_denovo_lr.hpp` is untouched (bit-identical noisy LR *de novo* output to v0.9.4; accurate PacBio on the k-mer engine keeps identical contigs and scores), all 5 plain/60-bp *de novo* nulls remain 0 (`null_ad100_5k` 512 → 512), `q41` stays 767/586, and 135/135 tests pass.

## What's new in v0.9.4

- **0-diff multi-BAM swap invariance (`weft_bam_ref.hpp`):** Sorts multi-BAM inputs canonically by Pass-1 alignment content (filename- and order-independent), resolving the GRCh38-only WTC11 PE + ONT dRNA swap from 1 → 0 diffs both with `--ref` (32,886) and without (33,257), with 0 diffs on spike-in pairs too.
- **Calibrated read-span phasing & post-2-Opt dust pruning (`weft_core.cpp`, `core.py`):** Re-prunes `< 2.0`-molecule ghosts after 2-Opt in reference mode and requires non-PE multi-exon proposals shorter than `max_ch_bin_bp` to be observed end-to-end (preserving fragmented isoforms longer than that span; below it, 3–6% MinION subsamples dip ~1 F1).
- **Unstranded single-exon shadow cleanup (`weft_bam_ref.hpp`):** Clears `+`/`-` strands on unstranded bundles whose introns fail validation, suppresses `.` SEs overlapping called ME exons (keeping nested intronic SEs), and deduplicates overlapping `.` SEs in `O(N log N)`. Cuts 3,904–783 overlapping SEs (also dropping 7–65 annotated SEs; WTC11 cDNA SIRV4 Tx F1 42.94 → 45.84%).
- **New 11-panel & SIRV-Set 4 highs:** Lifts **11-panel mean 48.90 → 49.57** (0/11 intron-chain F1 panels down; mouse chr9 Tx F1 10.38 → 7.93 from antisense SE overlap; chr22 ONT 88.35 → 90.85, SIRV ONT 63.14 → 66.04, SIRV hybrid 62.36 → 63.40, SIRV PE 37.40 → 38.12, chr22 PE 54.67 → 54.87) and WTC11 SIRV-Set 4: CapTrap **83.72 → 87.80%**, Iso-Seq **84.13 → 86.18%**, ONT dRNA **74.02 → 75.81%** (cDNA tied 43.40%).
- **All 14 human open sets (8 threads):** Multi-exon precision rises on **all 14/14 sets** (+0.01 to +0.59 pp); PacBio Iso-Seq (13.878) and CapTrap (9.498) also gain WG F1, while 5 ONT sets trade -0.008 to -0.024 pp WG F1 for higher precision (cutting 3,904/1,138/783 overlapping SEs on unstranded ONT; annotated SE counts in `CHANGELOG.md`).
- **Nulls, *de novo* & tests:** `mouse_on_human` 30K drops 2,493 → 2,491, full-mm39 `human_on_mouse` 30K drops 481 → 479 (ME 419 → 417), `q41` stays 767/586, `dmel` intronic stays 5 → 5, all *de novo* LR/PE outputs byte-identical to v0.9.3, **109/109 tests** pass, 20 open constants unchanged.

## What's new in v0.9.3

- **Nanopore precision restored (reverts v0.9.1 `meps^3` relaxation):** Restores `eps_j = max(0.001, meps^2)` after independent cross-species and spike-in benchmarks showed `meps^3` traded precision for recall, removing 3 open constants (23 → 20).
- **Spike-in & cross-species specificity:** WTC11 ONT dRNA SIRV-Set 4 rises 70.23 → 74.02% (Pr 65.71 → 71.21%; cDNA SIRV-Set 4 returns 44.66 → 43.40%, Pr 54.76 → 51.11%), mouse-on-human 30K FPs drop 2,673 → 2,493, and full-mm39 human-on-mouse 30K drops 486 → 481.
- **Real MinION speed & depth caveat:** Full-depth 838K MinION rises 37.13 → 38.17 in 9.25 s (down from 16.40 s; peak RAM unchanged within run noise); on 15 random lower-depth subsamples, v0.9.2 scores higher on 12.
- **Monotone uncontradicted canonical intron admission & build hygiene:** Removes the `cnt < 1.99` cap and replaces `pd <= 1.001` with `pd <= cnt + 0.001` (monotone across `1.0, 1.33, 1.5, 2.0`), adds C++ header `depends` in `setup.py`, removes 3 unreachable `< 1` guards, and strengthens the 40K-read 20-bp-gap speed test.
- **Reference & Human 15M PE:** Lifts **11-panel mean 48.75 → 48.90** (SIRV ONT 62.73 → 63.14, SIRV hybrid 61.89 → 62.36, *D. melanogaster* 19.96 → 19.97; chr22 ONT returns to 88.35) and **Human 15M PE** 9,474 → 9,497 chains (98.68 → 99.81 s; peak RSS 2209 → 2227 MB).
- **All 14 human open sets (8 threads):** Precision rises on all 14/14 sets (+0.01 to +1.29 pp); all 4 Illumina PE sets and PacBio Iso-Seq (13.868) also gain F1, while the 5 ONT, 3 hybrid, and PacBio CapTrap sets trade -0.005 to -0.41 pp F1 back toward v0.9.0.
- **Parity, nulls & tests:** WTC11 PE + ONT dRNA swap with spike-ins has 0 diffs (32,983 ref / 33,352 no-ref; GRCh38-only stays 1 diff, 32,899 vs 32,900); `q41` stays 767/586 (vs 757/581 in v0.8.3); *de novo* LR/PE outputs byte-identical to v0.9.2; **105/105 tests** pass; 20 open constants tracked (details in `CHANGELOG.md`).

## What's new in v0.9.2

- **Ultra-short introns:** Removes the fixed 20-bp minimum intron cutoff across CIGAR `N` parsing, intronic segments, and calibration (motif snapping ≥ 4 bp), lifting Real *S. pombe* 69.74 → 69.79 and 11-panel mean 48.74 → 48.75.
- **Touching gene separation & faster gap merging:** Separates 0-bp touching same-strand genes without a 5-bp weld, and adds a lazy sorted block index cutting 40K-read 20-bp-gap time from 1.90 s to 0.07 s (3.30 → 0.35 s at 99-bp spacing, 2 threads).
- **Simulated ultra-short introns (15–19 bp):** Truth-CIGAR alignments jump 0 → 100%; with `minimap2 2.31`, `splice` writes deletions (0%), `splice:hq` gives 2.27%, `splice + --junc-bed` gives 54% (ONT) / 57% (HiFi), and `splice:hq + --junc-bed` reaches 100%.
- **Simulated touching & tight-gap suites:** Minimap2 120-gene touching/convergent suite lifts 43.52 → 74.15% ONT and 46.88 → 80.35% HiFi (same-strand touching genes 2 → 48 ONT, 1 → 48 HiFi of 60 in 30 pairs); tight-gap J=40 lifts truth-CIGAR ONT (89.01 → 91.04%) and shifts minimap2 (25.90 → 25.69% ONT, 27.95 → 27.76% HiFi).
- **Real human & bug-fix wins:** Across 14 matched human datasets, 9 are up, 2 tied, and 3 slightly down (WTC11 cDNA +10 chains; Iso-Seq +9, cutting 1–19 bp gaps 22 → 1 beside recovered TPRG1L); Human 15M PE lifts 7.51 → 7.52 (9,474 chains); fixes Python PE 2-opt, leading-`N` BAM sorting, 50K junction cap, and `# WEFT v0.9.2` GTF header.
- **Parity, tests & constants:** Genome-wide WTC11 PE + ONT swap has 0 structural diffs; `q41` nulls stay 767 / 586 (unchanged vs v0.9.1); *de novo* LR/PE outputs are byte-identical to v0.9.1; 104/104 tests pass; 23 open internal constants tracked (details in `CHANGELOG.md`).

## What's new in v0.9.1

- **Dinucleotide-flank boundary-indel splice error rate (`weft_bam_ref.hpp`):** Packs a zero-allocation boundary-indel flag into each read's intron record (`BamIntron`, preserving `BamReadRec` size) tracking any CIGAR insertion or deletion within the 2-bp splice-site dinucleotide flank (`w = 2` bp) of either splice boundary, and evaluates `eps_j = max(0.001, (1 - f_ind^2) * meps^3 + f_ind^2 * meps^2) * (ic ? 1 : 5)` in `local_channel_mdl_branch_test`.
- **Matched same-container human ONT, hybrid & PacBio gains (8 threads, `--ref GRCh38+SIRV4.fa`, v0.9.0 → v0.9.1):** Lifts **5 of 5** human ONT datasets (**WTC11 dRNA 7.29 → 7.56%** [+345 chains, Pr 65.21 → 64.43%, +5% calls], **WTC11 cDNA 9.68 → 9.74%** [+158], **A549 dRNA 7.94 → 8.36%** [+558, Pr 63.50 → 62.28%], **K562 dcDNA 8.32 → 8.74%** [+561], **HCT116 PCR-cDNA 4.08 → 4.32%** [+299, Pr 59.14 → 58.68%, +7% calls]), **3 of 3** human hybrids (**WTC11 PE+ONT dRNA 11.61 → 11.84%** [+358], **K562 PE+dcDNA 11.13 → 11.35%** [+364], **WTC11 PE+PacBio 15.32 → 15.33%** [+13]), and **WTC11 PacBio CapTrap 9.48 → 9.51%** (+43; WTC11 PacBio Iso-Seq 13.86 → 13.86%); **4 of 4** human Illumina PE datasets are 100% SHA-256 byte-identical to v0.9.0.
- **11-panel reference benchmarks, UMI compatibility & parity:** Recovers **chr22 ONT 88.35 → 88.65** and **mouse chr9 8.84 → 8.97** (base Pr 84.9 → 86.5%) and lifts **real MinION base Pr 75.6 → 79.5%**, while 11-panel mean F1 shifts **48.88 → 48.74** from minor F1 dips on high-depth real MinION (38.17 → 37.13, 80 → 87 calls, Pr 35.7 → 32.9%, wall 8.88 → 15.93 s), SIRV ONT (63.14 → 62.73), and SIRV hybrid (62.36 → 61.89); all short-read ref panels (*S. pombe*, *D. melanogaster*, *A. thaliana*, chr22 PE, SIRV PE), simulated compact suites, `q41` spurious 2–3-read junction nulls (767 with ref / 586 without, unchanged from v0.9.0 vs 757 / 581 in v0.8.3), and both LR and PE *de novo* outputs are 100% byte-identical to v0.9.0. Includes community PR #9 (pairwise path compatibility and case-insensitive UMI clustering in `umi.py`); **100/100 tests** pass; 22 open internal constants tracked.

## What's new in v0.8.3

- **Calibrated `k_cl = km` cross-locus deduplication & derived inter-anchor gap bound (`weft_denovo_lr.hpp`):** Replaces hardcoded cross-locus `k = 15` with calibrated `k_cl = km` and adds a geometric inter-anchor gap bound `max_anc_gap = max(150, ceil(3 * ln(1e4) / (1 - e)^k_cl))` (equal to its 150-bp floor below ~14% error) while keeping `v0.8.2`'s exact overlap span (`>= 0.85 * ql`), end overhang (`<= 110` bp), and `>= 5` anchor rules intact. At 3% error, doubles synthetic 400-bp mutually exclusive exon recovery (**20 → 40 / 40**, lifting >= 160-bp segments; 17 → 22 / 30 at 7% / 400 bp; unchanged at 12%) while preserving **60 / 60** short internal-promoter isoforms and lifting precision and F1 on 6 of 7 real MinION benchmarks (25K unchanged at 5.38) with zero sensitivity loss: **400K 13.23 → 16.33** (+3.10 F1, chimera 3.18% → 3.39%, 157 → 118 contigs), **200K 13.28 → 14.43** (0.00% chimera), **50K strat 25.82 → 26.45** (chimera 3.33% → 3.66%, 0 RC diffs), **100K 10.28 → 10.53** (Pr 45.5% → 57.1%, chimera 9.09% → 14.29% on 1/7 vs 1/11 contigs), **50K raw 10.50 → 10.61**, and **full 838K 24.67 → 24.80** (0.00% chimera, 238 → 195 contigs, -18 MB RAM, 0 RC diffs).
- **Preserved parity & honest trade-offs:** `chr22_ONT` (**91.78**, 136/136 contigs, 134/158 exact) and `SIRV_ONT` (**85.95**, 57/57 contigs, 52/69 exact) are unchanged; reference-guided and paired-end outputs are byte-identical to v0.8.2; `WTC11_dRNA_100K` moves 0.755 → 0.746 F1 (Pr 33.49% → 33.76%, exact 320 → 316, chimera 0.37% → 0.39%, 1,899 → 1,804 contigs, 0 RC diffs, 25.3s → 24.1s); **84/84 tests** pass.

## What's new in v0.8.2

- **Parallel 64-shard flat-CSR long-read index (`weft_denovo_lr.hpp`):** Replaces the single-threaded `unordered_map` inverted minimizer index with an 8-wave × 8-shard `splitmix64` flat-CSR index (`len == 0` empty sentinel, 64-bit Bresenham stride). Produces **100% byte-identical** long-read FASTAs to v0.8.1 across all six long-read benchmarks and across 1, 4, and 8 threads, while running **1.2×–3.4× faster** (`2.5×–3.4×` on real MinION & WTC11) with up to **596 MB lower peak RAM** (4 threads: full 838K MinION 415.5s → **158.9s**, 6,373 → **5,777 MB**; real human WTC11 ONT direct RNA 100K 78.3s → **23.3s**, 1,839 → **1,680 MB**; MinION 50K stratified 19.7s → **7.0s**, 712 → **525 MB**).
- **Reference-guided spliced-exon background masking, uncapped `p1_iv_us` & Pass-0 `seq_kmv_seen` dedup (`weft_bam_ref.hpp`, `weft_core.cpp`):** Masks full interior spans of long (`> 1 kb`) neighboring spliced exons in Pass 1 and scans outward for unspliced flanks, lifting *S. pombe* (69.69 → **69.74**), *D. melanogaster* (19.87 → **19.97**, Base Pr 94.8% → **94.9%**), and real MinION Base Pr (75.0% → **75.8%**, 392 → **359 MB** RAM) with exact empty-decoy `@SQ` background invariance (note: adding a read on a decoy contig shifts 1 of 78 calls on real MinION). Removes the Pass-1 `32,768`-intron cap and sorts `p1_iv_us` canonically (**0** `@SQ`-reversal flips on *D. melanogaster*, *S. pombe*, and *A. thaliana*; real MinION SIRV stays at 10 of 78 due to the 200,000-junction Pass-1 sample cap), and deduplicates exact sequences in Pass-0 `seq_kmv` (`80/80` tests).

## What's new in v0.8.1

- **Mirror-symmetric unstranded long-read *de novo* assembly (`weft_denovo_lr.hpp`, `weft_core.cpp`, zero new constants):** Orients unstranded long reads by flush 3' poly(A) vs 5' poly(T) tail evidence first (exact mirror image under RC) and lexical `min(s, rc(s))` only when untailed, emits each contig by tailed-read sense only when `|t_votes| * n_reads >= o_votes^2` (else majority original read orientation, else lexical tie-break, so a single 5' T-run artifact never flips a sense contig antisense), adds canonical `min(hash(r), hash(rc(r)))` Pass-0 routing, and makes placeholder-safe `Q <= 2` (`#`) masking symmetric at both read ends.
- **Verified RC invariance & real-transcriptome parity:** Cuts unstranded long-read RC diffs to **0** up to strand on MinION 50K (`0/90`), full 838K MinION (`0/238`, F1 21.72 → 24.67, 0.00% chimera, 209.1s, 6,480 MB), and real human WTC11 ONT direct RNA 100K (`ENCFF155CFF` vs GENCODE v46: `0/1,899`, F1 0.739 → 0.755 on a 0–100 scale, Sn 0.374% → 0.382%, Pr 32.85% → 33.49%, exact 326 → 320; these −2.6 to +3.0 F1 moves on MinION and 0.739 → 0.755 on WTC11 reflect unstranded orientation variance rather than algorithmic gains). Keeps `forward` and `reverse` modes byte-identical to v0.8.0 except on reads with `>= 20` leading `Q <= 2` bases (masked by the new symmetric two-ended mask), preserves sense orientation on real direct-RNA reads (0/11 antisense on MinION 100K, 4/1,860 antisense on WTC11 100K), and passes `Q30 == Q10 == FASTA` byte-identity (`76/76` tests).

## What's new in v0.8.0

- **100% zero-RNG architecture across every pipeline:** replaced Pass-1 reservoir sampling with exact length histograms (`weft_bam_ref.hpp`, `weft_core.cpp`), hash-randomized long-read minimizer indexing with canonical Bresenham length-stratified stride and zero-hash LR error calibration (`weft_denovo_lr.hpp`), and Monte Carlo cross-cell permutations with a finite-sample Beta stratified covariance test (`weft_core.cpp`, `cross_cell.py`, preserving full phasing power down to 6–8 cells). Eliminates all pseudo-random draws across WEFT (`0%` call flips across 6 Pass-0 hash salts on real MinION 50K & 100K) while nearly tripling full 838K real MinION direct-RNA *de novo* F1 (**8.50 → 21.72**, sensitivity 15.9% → **47.8%**, chimera 30.18% → **0.41%**) and lifting chr22 ONT *de novo* **91.78 → 92.15** (50K MinION scores **28.09** at **0.00%** chimera, within the `22.1–28.1` spread of equivalent strides).
- **Derived Beta-Binomial Cauchy-IRLS retained-intron null (`weft_bam_ref.hpp`):** replaces the fixed `0.05` retained-intron null with symmetric Cauchy IRLS over length-invariant per-base intronic depth (`ov_bp / ilen`) across all `>= 2`-read majority-spliced introns, floored by exact two-dinucleotide splice-error probability `(1 - (1 - e_lib)^2)^2`. Lifts 11-benchmark mean intron-chain F1 from 48.04 → **48.82** (+0.78 F1): Human chr22 ONT 87.05 → **88.65**, chr22 hybrid 85.67 → **86.66**, chr22 PE 53.16 → **53.44**, Lexogen SIRV PE 35.15 → **37.06**, SIRV hybrid 61.20 → **62.88**, SIRV ONT 60.71 → **62.61**, real MinION 38.45 → **38.79**, and real *S. pombe* 69.64 → **69.69** (minor dip on sparse mouse chr9 9.11 → 8.97).
- **Continuous 1-pseudo-error conjugate Beta error estimator (`weft_core.cpp`):** replaces the hard `err_den < 500` / `10,000`-observation switch with `(err_num + 1) / (err_den + 1 / eps_prior)` over `>= 10x` solid k-mers, reducing WEFT's open kept-cliff list from 6 rows down to **4**.

Full release history: [CHANGELOG.md](CHANGELOG.md).

## Install

```bash
pip install weft-asm

# Optional zero-reference protein annotation via PARALLAX
pip install "weft-asm[annotate]"
```

Building from source needs Python ≥ 3.10, a C++20 compiler, and `zlib` headers (`pip install .` in a clone).

## Quick start

```bash
# Reference-guided (short, long, or hybrid BAM/SAM/CRAM, passed together)
weft assemble --bam sample.bam --ref genome.fa -o isoforms.gtf --out-fasta isoforms.fa
weft assemble --bam short_pe.bam long_ont.bam --ref genome.fa -o hybrid.gtf

# Optional annotation guidance
weft assemble --bam sample.bam --ref genome.fa -G annotation.gtf -o isoforms.gtf

# 10x single-cell with cross-cell phasing and a cell-by-isoform matrix
weft assemble --bam scrna.bam --ref genome.fa --umi --cell-matrix cell_isoforms.tsv -o scrna_isoforms.gtf

# De novo from raw FASTQ (short PE, PacBio HiFi, or noisy ONT cDNA/direct RNA; handles U bases)
weft assemble -1 R1.fq.gz -2 R2.fq.gz --stranded reverse -t 16 -o denovo_transcripts.fa

# De novo plus PARALLAX protein annotation
weft assemble -1 R1.fq.gz -2 R2.fq.gz -o denovo.fa --annotate-db uniprot.fa --annotate-out annotations.tsv
```

```python
import weft

txs = weft.assemble_reference(
    ["short.bam", "ont.bam"], "hybrid.gtf", ref_fasta="genome.fa",
    guide_gtf="annotation.gtf", out_cell_matrix="cell_isoforms.tsv",
)
res = weft.assemble_denovo("R1.fq.gz", "denovo.fa", r2_paths="R2.fq.gz", threads=16)
hits = weft.annotate_with_parallax("denovo.fa", "proteome.fa", out_tsv="annotations.tsv")
```

## How it works

1. **Streaming reference engine.** Pass 1 reads the BAM once in constant memory to learn strandedness, splice motifs, background coverage, and read lengths. Pass 2 streams coordinate-sorted alignments in bounded batches and loads one chromosome of FASTA at a time.
2. **Splice consolidation.** Junctions merge by error-rate-calibrated Bayesian posteriors; optional `-G` guide introns and alternative TSS/TES detection refine each locus.
3. **One MDL core.** A fragment-length-aware compatibility kernel, Gamma-Poisson EM, and Fisher-Laplace model complexity choose the smallest isoform set that explains the reads.
4. **Single-cell phasing.** Native C++ joint EM links distant exons across cells, and an Empirical-Bayes per-cell EM writes `--cell-matrix`.
5. **Unified de novo engine.** Short reads stream in 64K chunks with HyperLogLog-sized k and a data-sized counting Bloom filter (≤ 4 GB); single-end long reads (PacBio HiFi and ONT) with ≥ 3 overlapping Pass-0 probe pairs and either `(median length ≥ 250 bp and (eps_df > 0.001 or median length ≥ 600 bp))` or `eps_df > 0.015` automatically route to canonical open-syncmer chaining (with period 2–6 STR filtering), mutual-overlap anti-chimera clustering (with divergent-fork nearest-length fallback and period 1–6 autocorrelation modeling), terminal-arm chimera splitting, unified same-chain peak-sharpness containment testing, a closed-form error-calibrated Poisson support floor, quality-weighted consensus polishing, and two-pass cross-locus ungapped consolidation.

## Benchmarks

Every run uses one binary with no dataset-specific tuning, head-to-head with StringTie 3.0.3, IsoQuant 4.2.0, RNA-Bloom 2.0.1, Trinity 2.16.5, and PARALLAX 0.2.0. Archived v0.9.5 raw results: [`benchmarks/all_benchmarks.json`](benchmarks/all_benchmarks.json); rerun with [`benchmarks/run_benchmarks.py`](benchmarks/run_benchmarks.py) (Figures 1–3 below show archived v0.2.0/v0.5.0 plates).

### Accuracy

![Head-to-head isoform accuracy benchmarks](figures/fig2_real_and_reference_benchmarks.png)

**Reference-guided and hybrid** (`gffcompare` intron-chain F1 / base precision / time / peak RAM; no `-G`):

| Dataset | WEFT v0.9.4 | **WEFT v0.9.5** | StringTie 3.0.3 | IsoQuant 4.2.0 |
|---|---:|---|---|---|
| Human chr22 ONT (158 isoforms, simulated) | 90.85 | **90.85** / **100.0%** / 0.31s / 189 MB | 75.01 / 99.5% / 0.12s | 76.92 / 99.5% / 5.31s |
| Human chr22 hybrid (simulated) | 86.66 | **86.66** / 99.1% / 0.48s / 212 MB | 63.89 / 98.9% / 0.24s | — |
| Human chr22 short PE (simulated) | 54.87 | **54.87** / 99.0% / 0.39s / 210 MB | 51.51 / 98.9% / 0.17s | — |
| Lexogen SIRV ONT (69 isoforms) | 66.04 | **66.04** / **100.0%** / 0.04s / 139 MB | 47.62 / 100.0% / 0.04s | 49.38 / 100.0% / 4.78s |
| Lexogen SIRV hybrid | 63.40 | **63.40** / **100.0%** / 0.41s / 150 MB | 42.09 / 100.0% / 0.09s | — |
| Lexogen SIRV short PE | 38.12 | **38.12** / **100.0%** / 0.20s / 145 MB | 29.71 / 99.8% / 0.05s | — |
| Real MinION direct RNA (SRR12961088, 838K reads) | 38.17 | **38.17** / 75.9% / 8.71s / 339 MB | 24.40 / 97.0% / 11.6s | 25.56 / 98.3% / 292.4s |
| Real *S. pombe* NovaSeq PE (SRR24726866, 1M pairs) | 69.79 | **69.79** / 89.9% / 3.04s / 220 MB | 65.20 / 79.8% / 2.74s | — |
| Real *D. melanogaster* HiSeq PE (DRR051048, 1M pairs) | 19.97 | 19.97 / 95.3% / 3.97s / 278 MB | **22.24** / 97.3% / 3.63s | — |
| Real *A. thaliana* HiSeq PE (DRR016125, 500K pairs) | 8.39 | 8.39 / 97.9% / 2.12s / 205 MB | **9.48** / 98.5% / 1.81s | — |
| Mouse chr9 4 Mb ultra-sparse ONT (IsoQuant test set) | 8.97 | 8.97 / 83.6% / 0.05s / 139 MB | 8.35 / 86.0% / 0.28s | **15.11** / 91.8% / 3.03s |

***De novo* paired-end short reads** (`eval_denovo`: ≥ 85% target coverage and ≥ 95% identity via `minimap2 -x asm20`; F1 / precision / chimera rate / time / peak RAM):

| Dataset | WEFT v0.9.4 (+PR#16–18) | **WEFT v0.9.5** | RNA-Bloom 2.0.1 | Trinity 2.16.5 |
|---|---:|---|---|---|
| Human chr22 (simulated, reverse) | 59.01 | 59.20 / **78.6%** / 8.55% / **1.20s** / **332 MB** | 57.35 / 75.6% / 7.6% / 8.29s / 4578 MB | **60.49** / 78.1% / **6.2%** / 22.47s / 813 MB |
| Lexogen SIRV (69 isoforms, reverse) | 52.42 | **52.42** / 56.0% / **22.00%** / **0.53s** / **296 MB** | 51.73 / **58.5%** / 24.5% / 5.69s / 2124 MB | 46.86 / 43.5% / 35.5% / 12.58s / 1083 MB |
| Real *S. pombe* NovaSeq (500K pairs, unstranded) | 32.60 | 32.58 / **89.7%** / **4.52%** / **33.44s** / **1624 MB** | **34.75** / 85.4% / 6.3% / 47.1s / 9423 MB | Timed out at > 900s (26% complete) |

**Whole-genome *de novo* long-read open benchmark (v0.10.1, bit-identical to v0.10.0, 8 threads, GENCODE v46 / GRCm39):** Exact 1-to-1 isoform F1 (`minimap2` open-tier scorer; WTC11 PacBio Iso-Seq, WTC11 ONT dRNA, and A549 ONT dRNA are 100,000-read slices; mESC PacBio is all 281,395 `SRR19451863` PacBio reads). Wall times and peak `VmHWM` RAM reflect paired same-container AB/BA means (v0.10.0 → v0.10.1); all reference-guided, hybrid, and paired-end *de novo* tables above are bit-identical to v0.9.5.

| Open Dataset (*de novo* LR) | WEFT v0.9.5 | WEFT v0.10.0 (paired) | **WEFT v0.10.1** | RNA-Bloom 2.0.1 |
|---|---:|---:|---:|---:|
| WTC11 PacBio Iso-Seq (100K) | 1.06 (29.9% Pr, 52s, 3.78 GB) | 3.72 (53.6% Pr, 129.5s, 1.48 GB) | **3.72** (53.6% Pr, 0.59% chim, **14.6s**, **0.51 GB**) | 2.68 (38.3% Pr, 0.24% chim) |
| WTC11 ONT dRNA (100K) | 0.34 (23.9% Pr, 22s, 1.61 GB) | 1.17 (23.1% Pr, 186.7s, 2.41 GB) | **1.17** (23.1% Pr, 0.21% chim, **27.2s**, **0.63 GB**) | 0.86 (15.2% Pr, 0.27% chim) |
| A549 ONT dRNA (100K) | 0.05 (4.1% Pr, 23s, 1.43 GB) | 0.54 (13.3% Pr, 140.5s, 2.15 GB) | **0.54** (13.3% Pr, 0.17% chim, **19.9s**, **0.56 GB**) | 0.28 (5.5% Pr, 0.07% chim) |
| mESC PacBio Iso-Seq (281K) | 2.49 (31.5% Pr, 140s, 6.88 GB) | 4.19 (45.9% Pr, 244.5s, 3.11 GB) | **4.19** (45.9% Pr, 1.34% chim, **30.5s**, **0.94 GB**) | 3.20 (38.0% Pr, 1.51% chim) |

**Compact *de novo* noisy long-read panel (paired v0.10.0 vs v0.10.1, bit-identical assemblies, 8 threads, zero reference genome):** Scored with the repository's shipped [`benchmarks/run_benchmarks.py`](benchmarks/run_benchmarks.py) `eval_denovo` (`minimap2 -c --secondary=no`, ≥ 85% coverage & ≥ 95% identity: F1 / precision / sensitivity / chimera rate / paired AB+BA wall time / peak `VmHWM` RAM; raw full MinION FASTQ contains 1,125,805 reads, of which 838K map to SIRV):

| Compact Dataset (*de novo* LR) | WEFT v0.9.5 F1 | WEFT v0.10.0 (paired) | **WEFT v0.10.1** |
|---|---:|---:|---:|
| Human chr22 ONT (158 isoforms, 5.5K reads, simulated) | 91.78 | 94.04 (95.1% Pr / 93.0% Sn / 1.23% chim / 7.0s / 463 MB) | **94.04** (95.1% Pr / 93.0% Sn / 1.23% chim / **1.6s** / **389 MB**) |
| Lexogen SIRV ONT (69 isoforms, 3.5K reads, simulated) | 85.95 | 83.31 (95.5% Pr / 73.9% Sn / 0.00% chim / 4.4s / 328 MB) | **83.31** (95.5% Pr / 73.9% Sn / 0.00% chim / **1.1s** / **251 MB**) |
| Real MinION direct RNA (SRR12961088, first 7,143 coord-sorted reads per SIRV contig) | 18.13 | 11.64 (8.0% Pr / 21.7% Sn / 37.61% chim / 72.6s / 980 MB) | **11.64** (8.0% Pr / 21.7% Sn / 37.61% chim / **8.3s** / **544 MB**) |
| Real MinION direct RNA (SRR12961088, 100K BAM prefix) | 10.53 | 9.39 (6.7% Pr / 15.9% Sn / 18.13% chim / 97.6s / 1617 MB) | **9.39** (6.7% Pr / 15.9% Sn / 18.13% chim / **12.0s** / **450 MB**) |
| Real MinION direct RNA (SRR12961088, 25K raw FASTQ) | 16.13 | 16.78 (10.0% Pr / 52.2% Sn / 27.50% chim / 16.5s / 563 MB) | **16.78** (10.0% Pr / 52.2% Sn / 27.50% chim / **3.1s** / **366 MB**) |
| Real MinION direct RNA (SRR12961088, 50K raw FASTQ) | 20.31 | 18.66 (11.4% Pr / 50.7% Sn / 22.18% chim / 27.7s / 711 MB) | **18.66** (11.4% Pr / 50.7% Sn / 22.18% chim / **4.8s** / **433 MB**) |
| Real MinION direct RNA (SRR12961088, 100K raw FASTQ) | 21.46 | 17.94 (10.7% Pr / 55.1% Sn / 15.39% chim / 45.5s / 1307 MB) | **17.94** (10.7% Pr / 55.1% Sn / 15.39% chim / **7.8s** / **523 MB**) |
| Real MinION direct RNA (SRR12961088, all 1.13M raw FASTQ) | 25.98 | 14.88 (8.4% Pr / 66.7% Sn / 12.60% chim / 536.7s / 11917 MB) | **14.88** (8.4% Pr / 66.7% Sn / 12.60% chim / **91.2s** / **3315 MB**) |
| Random 1.2-kb DNA & pure STR nulls (plain 500–8K, 60-bp, CAG/TTAGGG; 100-bp) | 0; 512 | 0 false tx on plain/60-bp/STR; 512 on 100-bp adapter | **0** false tx on plain/60-bp/STR; **512** on 100-bp adapter (dBG, unchanged) |

**Independent whole-genome open benchmark (v0.8.1, GENCODE v46 / RefSeq):** Across 12 real whole-genome reference-guided datasets, WEFT 0.8.1 vs the best incumbent is 2W / 1T / 9L (wins on WTC11 PacBio CCS 13.80% vs 13.60% StringTie 3 `-L` and CapTrap 9.40% vs 9.11%, ties mESC PacBio subreads `SRR19451863` 6.03% vs 5.99%, trails Scallop2 1.1.2 on 4/4 human Illumina PE 8.21–9.80% vs 10.35–12.92% and StringTie 3 `-L` on 5/5 ONT 4.07–9.61% vs 4.96–10.00%); trails StringTie 3 `--mix` on 3/3 human hybrids (0W / 0T / 3L, mean -0.70 pp) and runs 1.15–2.84× slower than StringTie 3 `-L`. On *de novo* assembly, WEFT 0.8.1 runs 7.0× faster on Manatee PacBio (`187.4s`, 22.7% complete BUSCO where RNA-Bloom timed out at 1,800s) but trails rnaSPAdes 4.3.0 and RNA-Bloom 2.0.1 on 3/3 human Illumina PE sets and trails RNA-Bloom 2.0.1 on 4/4 long-read sets (raw and equal-tail-trimmed `>= 13` nt A/T).

### Speed and memory

- **Human chr22 ONT:** 0.31s, 189 MB RAM (4 threads) — 17.4× faster and 7.9× less RAM than IsoQuant 4.2.0 (5.31s, 1,500 MB).
- **Lexogen SIRV ONT:** 0.04s, 139 MB RAM (4 threads) — 109.4× faster and 10.8× less RAM than IsoQuant 4.2.0 (4.78s, 1,500 MB), at F1 66.04 vs 49.38.
- **Real MinION direct RNA (838K reads):** 8.71s, 339 MB RAM (4 threads) — 33.6× faster than IsoQuant 4.2.0 (292.4s) at F1 38.17 vs 25.56.
- **Real *S. pombe* ref-guided (1M pairs):** 3.04s, 220 MB RAM (4 threads), F1 69.79 vs StringTie 65.20 (89.9% vs 79.8% base precision).
- **Real *S. pombe* *de novo* (500K pairs):** 33.44s, 1624 MB RAM (4 threads) — 1.3× faster and 5.8× less RAM than RNA-Bloom (47.1s, 9,423 MB), at 89.7% precision and 4.52% chimera.
- **Real *D. melanogaster* scaling (16 threads):** 248 MB at 2.1M alignments (6.6s), 465 MB at 8.6M (21.9s), and 1.6 GB at 34.3M — 4–10× less RAM than loading the whole BAM.
- **50M synthetic alignments (10 chroms, 25,000 genes):** 196.7 MB peak RSS in 29.7s, 25,000/25,000 genes recovered.

### Null calibration and invariants

![Paradigm comparison, null calibration, and UMI/bridge invariants](figures/fig1_paradigm_comparison_and_invariants.png)

*The five-paradigm comparison panels show the archived v0.2.0 architecture; all accuracy panels in Figures 2–3 are regenerated from v0.5.0 results.*

- **Zero false transcripts** on uniform unspliced background (0.2x–5x), 45% partial-chromosome carpets (1x–5x), empty-scaffold 5x nulls, 2% motif-random splice gaps, and 0.2%–2% GT-AG-targeted splice gaps (1x–5x, with and without `--ref`).
- **No false internal starts** under steep 3' coverage bias (half-life down to 346 bp across 1.5 kb internal exons).
- **Random DNA, shuffled junctions, and permuted barcodes** all give clean results; 161/161 tests pass.
- **C++ and Python solvers agree** on 600/600 random multi-seed graphs; every reference-guided mode runs the same C++ front-end.

<details><summary>Fixed internal constants</summary>

WEFT exposes zero tuning knobs (no coverage, FPKM/TPM, or k-mer flags). Every benchmark used the same binary and these fixed defaults (22 tracked open internal constants across reference and de novo paths); because fixed dimensionless defaults remain, we do not call WEFT "parameter-free".

**Core solver** (`weft_core.cpp`, `core.py`): FWER α = 0.01; bridge-swap threshold χ²(1, 0.99) = 6.635; NB dispersion φ (0.05 default; in UMI mode the front-end passes φ = 0.0, which the solver re-estimates empirically clamped to [0.02, 0.15] on branch-free loci or falls back to 0.05; single-exon background floor φ_bg ≥ 0.10); 3' decay cap γ ≤ 0.005 per bp; branching-fork structural weight 0.5 ln L (linear edges carry 0 bits); background jump cap 4 (eps floor 1e-3); dust path floor < 2.0 molecules; residual-flow proposal edge floor 2.0 (matching minimum transcript support), observed weight 0.15, step offset −0.5, uncapped O(V+E) multi-seed scan; locally bridged 2-opt scoped to observed spanning MEUs or the 96.9th-percentile paired-end insert length (top of 16 quantile bins), followed by a post-2-opt `< 2.0`-molecule dust prune in both reference and de novo modes; calibrated read-span phasing in non-PE reference loci with observed full-length `s->t` MEUs requires multi-exon proposals with `L_p <= max_ch_bin_bp` (reusing the 96.9th-percentile calibrated single-molecule read span; falling back to `>= 2`-node observed full-length proposals when DP is blocked) to be observed end-to-end; runtime guards: self-stopping CG bounded at `max(256, 4 * n_nodes)` (reference) or 256 (de novo), 120 EM steps, 6 Dinkelbach sweeps, suffix depth 12, diagonal NML guard above 64 isoforms, 2-opt skipped above 32 paths, bottom-16 backward pruning above 24 paths.

**Streaming reference front-end** (`weft_bam_ref.hpp`): 64-block OpenMP parallel BGZF inflate() batches (strict FLG == 0x04, ISIZE <= 65536, CRC32 verified, transparent gzread fallback); batch flush 262,144 reads or 128 closed bundles, using BAM mate bounds (≤ 25,000 bp + 1,000 bp read-length margin); local flanking background `max(Q25(left 10 kb unmasked bins), Q25(right 10 kb unmasked bins), 0) / 1000 + 1e-9` (with Pass-1 contiguous spliced-exon spans merged across gaps <= 50 bp and an outward unspliced flank scan when all 10 immediate bins are spliced-masked), where Q25 is a hand-picked lower quartile; mapping-probability weight `min(1/NH, 1 - 10^(-MAPQ/10))` (MAPQ ≥ 40 or 255 → 1.0); 16-bin per-channel fragment-length quantiles (tlen ≤ 2000; with < 10 pairs, fallback `max(r+20, 2r)`; minimum bin max(15, ·) bp; overlap threshold δ = min(5, max(1, ⌊L/2⌋)) bp, or 0.5 step when `k_overlap > 0`; without channel models, 10 bp rounding into ≤ 16 bins, a `1.5 * med_read_len_bp` floor for merged de novo PE, default 150 bp); `-G` snapping bonus `ln(max(tot_m, 20) + 128)`; minimum CIGAR `N` intron and intronic segment 1 bp (motif snapping ≥ 4 bp; no fixed 20-bp cutoff); intron support `cnt >= 1.99` (or `cnt >= 0.90` for `-G` guide introns, plus monotone uncontradicted canonical intron admission for `cnt >= 0.90`, `pd <= cnt + 0.001`, and ≥ 10 bp overhang in a validated spliced locus; tracked open), validated by `local_channel_mdl_branch_test` with splice-error rate `eps_j = max(0.001, meps^2)` (error floor `0.001` tracked open; 5× for non-canonical motifs, `n_branches` 16 vs 3, parent floor 0.25 × max count); locus `eps_hat = max(1e-3, mean_e^2)`; library-wide canonical motif set (≥ 1% frequency, smooth unconditional conjugate prior with +0.5 Jeffreys plus +2.0 GTAG / +0.2 GCAG and ATAC pseudo-counts, OOB log(0.5/128)); junction snapping radius 0 if err < 0.015 and canonical, else 1–8 bp (micro-snap ±4 bp when err ≥ 0.02); derived Pass-1 Beta-Binomial Cauchy-IRLS retained-intron null (`>= 2` spliced reads, `>= 16`-bp blocks, majority-spliced `u_depth < s` filter (uncapped, canonically sorted before IRLS), 0.5/10 Laplace prior, 6 iterations, Cauchy weight `1/(1+z^2)`, variance floor 1, dispersion range `0.05–2.0` for `den > 10`, inflation `1 + sqrt(max(0, phi_pre - 0.05))`, two-dinucleotide floor `(1 - (1 - e_lib)^2)^2`, upper cap 0.25; >= 2 full-span reads); island dip merge via monotonic Poisson zero-touch test exp(-d_min * (1 + gap / r_flank)) >= 0.01 (gap ≤ 50 bp, reusing FWER α = 0.01, where d_min counts read block ends within [-10, +2] bp of each gap edge; 0.005/0.02 shifts simulated compact PE 87.03/90.59) or ≥ 2 same-read/mate spanning bridges (gap limit 350 bp; bridge count 1–4 within 0.10); bundle gap 50 bp, mate cluster span ≤ 25,000 bp, unique bridge ≤ 4 hops; outer unspliced segment floor 1% of the locus peak junction; long-read alt-TSS/TES sharp peaks (unpaired, aligned ≥ 250 bp, span ≥ 300, ≥ 3 nodes, ≥ 5 hits, ≥ 40 bp exon, ≥ 45% within ±15 bp, symmetric length-scaled null `min(0.05, 30 / med_long_read_len_bp)`) or a leave-one-out Kirchhoff flow-excess test (`p0(u) = min(0.95, 1 - allow_loo * exp(-gamma_loo * L_u))`, where `allow_loo = max(0, 1 - max(sqrt(max(phi, 0.05)), Q75_loo_residual))` falls back to `1 - sqrt(0.05)` with a single calibrating exon, `gamma_loo` in [0, 0.005], abstaining without a calibrating exon); BAM header caps 512 MB text, 64 MB record, 2M references, 4096 bp names.

**Streaming de novo front-end** (`weft_core.cpp`): chunk size 65,536 reads; 14-bit HyperLogLog (16 KB) plus a 1/64-subsampled 21-mer solid sketch (8 MB) for a birthday-bound k ∈ [19, 31] (`(2 * G_solid)^2 / 0.001`, ≤ median length / 3); canonical 2-bit counting Bloom filter of 32 × raw bases (8 MB to 4 GB) above 5M bases (below 5M bases every k-mer counts as solid so `ext_fail` and the solid-fraction error prior stay inactive); long-read layout routing (`weft_core.cpp`, `weft_denovo_lr.hpp`, `weft_lr_aligner.hpp`, `weft_lr_consensus.hpp`, `weft_lr_layout.hpp`): 4,096-read exact-sequence-deduplicated content-hashed KMV sample dispatches single-end reads with ≥ 3 overlapping Pass-0 probe pairs and either `(median length ≥ 250 bp and (eps_df > 0.001 or median length ≥ 600 bp))` or `eps_df > 0.015` (covering PacBio HiFi, ONT, and noisy medium reads) to the open-syncmer chained layout engine (canonical open syncmers, low-complexity & period 2–6 tandem-repeat syncmer filter (`>= 5` distinct dinucleotides, `<= 70%` single base, `< 6`-bp homopolymer, `<= 1` mismatch at lag 2..6); strand-aware union-find read clustering with `>= 60%` mutual-overlap anti-chimera bridging (skipping length-ineligible partners before counting toward the 64-read seed cap, plus up to 10 nearest-length fallback candidates triggered strictly on genuine `>= 180-nt` divergent exon forks), `>= min(180, 0.75*L)` core span, Y-fork/repeat guards, period 1–6 autocorrelation in chance-match modeling, and poly(A)/poly(T) orientation agreement; terminal-arm chimera splitting with anchored junction trimming and `>= 4`-read / `>= 10%` tandem preservation; closed-form error-calibrated Poisson support floor (`n >= 2` for `N < 10`, `n >= max(3, mu + 4*sqrt(mu) + 1)` with `mu = N * clamp(0.25 * eps^2, 0.002, 0.02)` for `N >= 10`); unified same-chain splice-graph path grouping with peak-sharpness vs. monotone-degradation Binomial LLR containment test [half-width `delta = max(25, 2*D)`, `>= 70%` peak concentration, Bonferroni FWER `alpha = 0.01`] across both unspliced and spliced chains; quality-weighted consensus polishing; two-pass cross-locus ungapped consolidation (step-4 indexed / step-1 queried 13-mers, `< D` length tolerance + contiguous unmatched k-mer bubble guard `< max(35, D + 15)`, Pass 1 support-descending duplicate + `< 10%` cross-gene chimera suppression, Pass 2 length-descending fragment absorption; Karlin-Altschul `KA_SIG = 11` + `min_rate` guard on structural-gap fall-through extensions); and Linux cgroup-aware `threads=0` auto-threading with RAII OpenMP thread restoration); placeholder-safe symmetric 5'/3' `Q <= 2` (`#`) tail mask to `N` (`>= 20` consecutive terminal bases flanking `>= 20` bp with some base `>= Q10`); work-bounded repeat-hub split `> 4,096` unitigs (`in >= 2 && out >= 2` or `in >= 3 || out >= 3`, retaining hub unitigs `>= 150` bp); continuous 1-pseudo-error conjugate Beta error estimator `(err_num + 1) / (err_den + 1 / eps_prior)` over `>= 10x` solid k-mers (`ext_fail` + minor solid branches); progress stderr log at `>= 100,000` reads; Poisson E[C | C ≥ 2] error correction gated at `n_solid_dist > 0` and mean ≥ 3.0 (10 fixed-point iterations); dead-end tips ≤ 2k + 4; read-anchored gap bridge (≥ 2 reads, window k + 45 bp); paired-end overlap ≥ 13 bp (≥ 2 pairs); reverse-complement dedup at ≥ 75% of 32 sampled interior k-mers; minimum contig max(100, 2k) bp.

**Duplicates, UMIs, and cross-cell phasing** (`umi.py`, `cross_cell.py`, `weft_core.cpp`): duplicate shrinkage τ = max(5 m_med, 10); UMI space cap 4^min(L, 12); phasing needs ≥ 5 cells with ≥ 1.0 UMI per side; exact stratified permutation enumeration when `prod(m_s!) <= 40,320` (C++) or `<= 5,040` (Python) and Kazi-Aoual (1995) 4th-moment stratified permutation variance + Beta tail `I_(1-R^2)(b, a)` above that (zero RNG); Bonferroni p ≤ 0.01 / n_bridges; depth strata of `min(16, max(4, n_v/8))` cells (merged if the tail is < 4); nested conditional multinomial EM (25 iterations, Jeffreys +0.5 smoothing, 1e-4 pseudo-count); BIC gate `0.5 * (D_p - 1) * (D_s - 1) * ln(tot_q)`; joint Poisson-Multinomial EM (30 iterations, ≤ 5 starts, 0.01/1e-4 pseudo-counts); transition weight ≥ 0.10; `--cell-matrix` Gamma concentration κ = 2.0 with 15 MAP-EM iterations (so every expressed cell gets a tiny nonzero weight on every isoform of a locus, not exact zeros).

</details>

## Limitations

- **Community PRs #16, #17, and #18 (Kevin Rajan `@kvnloo`):** PR #16 makes unstranded SE k-mer assembly RC-symmetric (PE *de novo* byte-identical; unstranded Illumina SE full-length recalls 39 → 41 at 93.23 → 93.38% Pr with +1,942 mostly partial contigs; shared-antisense strand flip occurs at >= 15 opposite-strand short reads inside a shared element while staying RC-symmetric; PacBio k-mer precision 95.23 → 94.46%). PR #17 lifts reverse-stranded PE *de novo* (chr22 54.73 → 59.01, trading Pr 81.7 → 78.0% and chim 4.81 → 8.47%; SIRV 48.60 → 52.42). PR #18 infers FR/RF mate orientation in Pass 4 for paired-end RC symmetry.
- **Nanopore splice-error precision (resolved in v0.9.3):** v0.9.3 reverts v0.9.1's boundary-indel `meps^3` relaxation back to `max(0.001, meps^2)`, restoring WTC11 ONT direct-RNA SIRV-Set 4 F1 to 74.02% (precision 71.21%; cDNA SIRV-Set 4 returns 44.66 → 43.40%, Pr 54.76 → 51.11%), cutting cross-species false calls (`mouse_on_human` 30K: 2,673 → 2,493; full-mm39 `human_on_mouse` 30K: 486 → 481), and restoring full-depth real MinION to 38.17 F1 in 9.25 s. In v0.9.4, canonical Pass-1 alignment-content BAM ordering also resolves the GRCh38-only WTC11 PE + ONT direct-RNA swap to 0 structural differences both with `--ref` (32,886 == 32,886) and without (33,257 == 33,257).
- **Real MinION 100K raw prefix & unstranded long-read strand convention:** on the 100,000-read SIRV1-heavy raw prefix of `SRR12961088`, v0.8.1 recovers 4 of 69 SIRV isoforms vs v0.7.0's 5 of 69 (1 isoform difference: F1 10.28, precision 45.5%, sensitivity 5.8%, chimera 9.09% vs v0.8.0's 8.99 and v0.7.0's 12.05), while full 838K MinION moves to 24.67 F1 at 0.00% chimera and real human WTC11 ONT direct RNA 100K scores 0.755 on a 0–100 F1 scale (vs 0.739 in v0.8.0, exact 326 → 320; both shifts reflect orientation variance on untailed reads). In unstranded long-read *de novo* mode (`--stranded unstranded` / default API), each contig is reported in the sense orientation of its poly(A)/poly(T)-tailed reads only when `|t_votes| * n_reads >= o_votes^2`, otherwise in the majority original orientation of its supporting reads (reverse-complemented input yields the reverse-complemented contig), with lexical `min(s, rc(s))` only on exact ties.
- **Sparse unguided short reads:** trails StringTie on *D. melanogaster* (19.97 vs 22.24) and *A. thaliana* (8.39 vs 9.48), and IsoQuant on sparse mouse chr9 ONT (8.97 vs 15.11), at higher precision. In v0.9.3, reverting v0.9.1's Nanopore `meps^3` relaxation (for ONT/hybrid/PacBio sets) together with monotone canonical intron admission (for Illumina PE sets) raises precision across all 14 human open-tier sets (+0.01 to +1.29 pp) and lifts 11-panel mean F1 to 48.90 (full-depth real MinION 38.17 in 9.25 s, SIRV ONT 63.14, SIRV hybrid 62.36), while trading recall on the 5 human ONT, 3 hybrid, and PacBio CapTrap sets (-0.005 to -0.41 pp F1), WTC11 ONT cDNA SIRV-Set 4 (44.66 → 43.40%), and chr22 ONT (88.65 → 88.35).
- **v0.6.0 trade-offs & recurrent two-read junctions:** chain-rule locus admission lifts SIRV ONT (59.46 → 60.71), *D. melanogaster* (+0.75), *A. thaliana* (+0.73), and all six unseen holdouts, with minor dips on real MinION ref-guided (38.79 → 38.45) and mouse chr9 ONT (9.39 → 9.11); it also admits 2–4× more recurrent two-read spurious GT-AG junctions in sparse background (while keeping single-read, uniform, rising-depth, and partial-carpet nulls at 0). Short-read chr22 *de novo* lifts to 54.09 (still below v0.4.0's 57.23), and canonical unitig ordering shifts simulated SIRV reverse-stranded *de novo* by 1 transcript (49.50 → 48.60) while keeping real *S. pombe* at 32.67 with 463 MB lower peak RAM. In short-read *de novo* mode, gene-family loci up to 4,096 unitigs are solved whole (tested 100–400-member families sharing a 300-bp repeat recovered 103/200 to 122/400 exact transcripts and a 1,200-member family solved whole as one locus at 64/1,200 exact in 612 s), whereas oversized repeat-tangled loci exceeding 4,096 unitigs (such as 1,300+ members or raw adapter/telomere hairballs) are split across internal repeat hubs and returned as separate ~500-bp fragments rather than full-length spanning transcripts (retaining hub unitigs >= 150 bp). Single-end shotgun reads exceeding ~60% of transcript length can still trigger the long-read router, and when no k-mer reaches `10x` coverage (`err_den == 0`), the Poisson solid-fraction prior `eps_prior` still counts unique 1× background k-mers as error.
- **Long-read *de novo* limits (updated in v0.10.1):** Holds single-end long reads in RAM (0.51 GB for 100K WTC11 PacBio Iso-Seq, 0.56 to 0.63 GB for 100K human ONT dRNA, 0.94 GB for 281K mESC PacBio; very small or all-noise inputs can use slightly more memory than v0.10.0, and all-N input runs slower). Single-end reads ≥ 250 nt covering > 60% of the transcript (including PacBio HiFi), as well as noisy (< 250 nt, > 1.5% error) single-end reads, route to this layout engine rather than the exact k-mer graph; paralogues up to ~8–10% diverged (at 5% read error) can merge, and very short (< 60 nt) or homologous swapped exons can lose boundary bases or collapse. Splicing differences smaller than the error-calibrated scale D (which can rise on panels dominated by small skips) are merged, and raw error rates ≥ 18% degrade assembly; use `--bam` when a reference genome is available. On 5'-truncation nulls at 20–200 reads/gene (as well as full-length reads up to 10,000× and ≤ 2%-error reads), v0.10.0 ties or beats v0.9.5 across every regime (180 genes: uniform extras 66 → 0, 0.75L-capped exponential 16 → 1, uncapped exponential 16 → 13 at 5% and 4 → 2 at 1%), whereas noisy (5–10% error) heavily 5'-truncated single-isoform genes at ultra-high depth (1,000–4,000 reads/gene) emit extra 2-read fragment contigs due to the 64-partner seed cap (1–2 extras at 1,000 reads/gene over 8 genes and 14–22 extras at 4,000 reads/gene over 5 genes vs 0–1 in v0.9.5, while preserving all full-length genes). Contained fragments require a sharp internal start/end peak (two nearby contained starts within 60–80 nt, heavily truncated alt-TSS cohorts, read-through fusions, or recombinant isoforms sharing ≤ 200 nt in the middle below 10% of both parents can be suppressed). Pure tandem repeats of period ≥ 7 are not filtered by the period 1–6 STR filter; trim long shared sequencing adapters/primers (≥ 60 bp identical ends) before *de novo* assembly.
- **Clumpy unspliced background:** when a chromosome has sharp 1-kb coverage spikes (~5× over local flanks), WEFT calls ~68 single-exon transcripts per Mb because local spikes look like real single-exon genes.
- **Guided (`-G`) numbers:** guided scores on *A. thaliana* and mouse chr9 used the evaluation annotation itself as the guide; StringTie `-G` on the same files is higher.
- **Hybrid multi-BAM argument order (resolved in v0.9.0):** passing multiple library types in any order (`[short.bam, long.bam]` vs `[long.bam, short.bam]`, or all 6 permutations of 3 BAMs) now produces 0 transcript differences across chr22 hybrid (0/166), SIRV hybrid (0/70), and genome-wide human WTC11 PE + PacBio (0/49,612; down from 5,870 in v0.8.1–v0.8.3) (resolved to 0 differences on WTC11 PE + ONT direct-RNA both with spike-ins [32,966 ref / 33,340 no-ref] and GRCh38-only [32,886 ref / 33,257 no-ref] in v0.9.4 via canonical Pass-1 content-based BAM ordering).
- **Very high-copy repeats (short-read *de novo*):** exact k-mer de Bruijn assembly without a reference cannot resolve repeats longer than the paired-end insert.

## Citation

```bibtex
@software{tarashansky2026weft,
  author  = {Tarashansky, Alexander},
  title   = {WEFT: Unified Zero-Tuning De Novo and Reference-Guided Isoform Transcriptome Assembly},
  version = {0.10.1},
  year    = {2026},
  url     = {https://github.com/openevidence/weft}
}
```

See also [`CITATION.cff`](CITATION.cff).

## License

MIT License — Copyright (c) 2026 Alexander Tarashansky, OpenEvidence. See [`LICENSE`](LICENSE).
