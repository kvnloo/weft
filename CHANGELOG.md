## v0.7.0 — 2026-12-19

- **64-shard lock-free OpenMP *de novo* engine with 40-byte `KmerEntry` union (`weft_core.cpp`):** parallelized Pass 1 (64-slice Bloom filter, 8,192-read sub-batches), Pass 2 (64-shard `ShardedKmerTable` with single lookup per solid k-mer), Pass 2b (direct 4-predecessor low-RAM branch pruning), and Pass 4 (parallel gap-bridge and PE-link scanning), plus `union { out_cnt[4]; trans_uid[4]; }` (shrinking `KmerEntry` from 48 to 40 bytes) and canonical unitig ID sorting (`(start_km, end_km, seq)`). Real *S. pombe* 500K PE *de novo* drops from 68.44s / 2,092 MB to **22.64s / 1629 MB** (3.0× faster and 463 MB less RAM than v0.6.0; 2.1× faster and 5.8× less RAM than RNA-Bloom; flat RAM from 1 to 64 threads: 1,616 → 1,668 MB), Human chr22 reverse lifts 53.91 → **54.09** (402 → 341 MB), and both short-read and noisy long-read *de novo* outputs are 100% byte-identical across random FASTQ row shuffling and 1–32 OpenMP threads. Honest trade-offs: canonical ordering shifts simulated Lexogen SIRV reverse-stranded *de novo* by 1 transcript (49.50 → 48.60; 0.60 → 0.81s, 196 → 299 MB on tiny 69-isoform input); SIRV unstranded (40.44) and chr22 unstranded (59.25) are preserved.
- **High-coverage local extension error estimator (`weft_core.cpp`):** counts non-solid single-read extensions off high-coverage (`>= 20x`) k-mers (`ext_fail`, excluding read ends and `N` breaks) alongside minor solid branches whenever `err_den >= 500`, accurately recovering true error rates from 0.5% to 3.0% (0 extra false contigs across 0.5–1.7% error at 40×) while remaining immune to 90% unique 1× background and eliminating the `0.05` hard cliff in the low-coverage (`err_den < 500`) fallback.
- **Placeholder-safe Illumina RTA `Q <= 2` 3' tail masking & work-bounded mega-component decomposition (`weft_core.cpp`):** masks contiguous ≥ 20 bp 3' Phred `Q <= 2` (`#`) tails to `N` only when preceded by ≥ 20 bp containing at least one base ≥ Q10 (leaving placeholder all-`#`/all-`!` FASTQs and Nanopore interior bases untouched while keeping paired mates in sync); solves single- and multi-member gene families up to 4,096 unitigs intact (including 100–400-member and 1,200-member families sharing a 300-bp repeat) and decomposes intractable repeat/adapter/telomere hairballs (> 4,096 unitigs) into fragments while retaining hub unitigs ≥ 150 bp. Fixes a > 59.6-minute hang on raw *Nyctotherus ovalis* MiSeq RNA-seq (`SRR10314929`, 1.73M pairs → **92.01s**, 27,092 transcripts, 7.70 GB RAM, flat from 32 to 64 threads: 7,885 → 7,889 MB) with flushed pass-level stderr progress logs (≥ 100K reads).
- **Finite-transcript binomial dovetail router (`weft_denovo_lr.hpp`):** tests staggered dovetails against `p0 = 0.50` (`z <= -3.0`), keeping shotgun fragment libraries (read length ≤ ~60% of transcript length) on the k-mer engine while routing all whole-molecule ONT/direct-RNA libraries cleanly to the long-read engine.
- **Open swept cliff constants remaining:** 6 open rows on the constant-cliff list (3 reference-mode rows: splice-jitter widening, global bulk NB dispersion `phi_disp = 0.05`, retained-intron null `0.05`; plus 3 v0.7.0 work-bound/test rows: 4,096-unitig locus decomposition bound, 500/10,000-observation error-estimator switch, and `p0 = 0.50` / `z <= -3.0` dispatch test), alongside 11 swept cliff constants in `weft_denovo_lr.hpp`.
- 65/65 tests pass (ASan+UBSan clean on both engines).

## v0.6.0 — 2026-12-19

- **Native error-tolerant noisy long-read *de novo* assembly (`src/weft/csrc/weft_denovo_lr.hpp`):** single-end reads routed via a depth-free pairwise banded edit-rate probe on a 4,096-read content-hashed KMV sample (`eps_df > 0.015`, invariant to library depth and free of any hard read-length step) now assemble natively *de novo* in pure C++20/OpenMP via terminal polyA/polyT trimming, canonical minimizers (`w = 5`, `k_m` in `{11, 12, 13}`), mutual-overlap locus clustering, splice-gap-aware isoform partitioning, piecewise anchor-banded Needleman-Wunsch consensus polishing, spanning-read chimera filtering, indexed O(M) cross-locus deduplication, and FWER gating (100% deterministic across thread counts and input read-order shuffling). Achieves 91.78 F1 (100.0% precision, 84.8% sensitivity, 0.00% chimera, 134/158 isoform-exact, 2.29s, 240 MB) on Human GRCh38 chr22 ONT, 85.00 F1 (100.0% precision, 73.9% sensitivity, 0.00% chimera, 49/69 isoform-exact, 1.02s, 130 MB) on Lexogen SIRV ONT, 25.78 F1 on 50K stratified MinION direct RNA reads and 8.50 F1 on all 838K primary SRR12961088 reads through the public API.
- **Exact chain-rule locus existence law (`weft_core.cpp`, `core.py`):** unified multi-exon and single-exon locus admission via `P(y) = P(W_total | mu_bg) * P(y | W_total)` (0 on uniform, rising-depth, partial-carpet, and single-read GT-AG nulls; exact C++/Python parity). Lifts Lexogen SIRV ONT 59.46 → 60.71 (+1.25), *D. melanogaster* 19.12 → 19.87 (+0.75), *A. thaliana* 7.66 → 8.39 (+0.73), and *S. pombe* 69.32 → 69.64 (+0.32), with small trade-offs on real MinION ref-guided (38.79 → 38.45) and sparse mouse chr9 ONT (9.39 → 9.11).
- **Direct-RNA `U` reverse-complement fix & clean C++20 extension build:** fixed `revcomp_str` (`weft_core.cpp`) to map `U`/`u` → `A` under `stranded="reverse"` and completed the `PyModuleDef` initializer so `-Wall -Wextra -Werror -DWEFT_PYTHON_EXTENSION` compiles with zero warnings.
- 61/61 tests pass (including noisy ONT multi-isoform resolution, lone chimera rejection, variable 20–150 A polyA tails, single dominant gene, moderate-depth & 490/510-bp depth-free routing, byte-identical read-order shuffle invariance, 0.2x → 5.0x rising-depth background null, and depth-preserving Poisson cross-cell null).

## v0.5.2 — 2026-12-19

- **Data-driven leave-one-out Kirchhoff alt-TSS/TES allowance:** replaced the fixed 0.65 flow-excess allowance with each locus's empirical upper-quartile leave-one-out residual dispersion (floored by technical CV `sqrt(max(phi, 0.05))`). Human chr22 short PE intron-chain F1 rises 51.39 → 53.16 (ahead of StringTie 3.0.3 at 51.51), Lexogen SIRV PE 28.58 → 35.15, and real 838K MinION direct RNA 37.19 → 38.79.
- **Length-scaled symmetric long-read sharp-peak null:** replaced the asymmetric 0.05 (start) / 0.03 (end) null rates with `min(0.05, 30 / med_long_read_len_bp)` measured in Pass 1. Human chr22 ONT rises 85.80 → 87.05 and chr22 hybrid 84.21 → 85.67, with a trade-off on Lexogen SIRV ONT (61.24 → 59.46, still +10.08 ahead of IsoQuant 4.2.0).
- **Smooth unconditional conjugate splice-motif prior:** removed the discontinuous `tot_m < 20` step (+20/+2 fallback) and `-5.5` out-of-bounds literal in favor of continuous weak pseudo-counts (+2.0 GTAG, +0.2 GCAG/ATAC) over the 256 dinucleotide-pair space.
- 53/53 tests pass (adding short-read alt-TES + 3'-bias, long-read alt-TSS peak-null, and with/without `--ref` 3-bp NAGNAG preservation guards).

## v0.5.1 — 2026-12-18

- Clipped chimeric read fragments to post-validation `[comp_min, comp_max)` bounds (#2, @birnayt).
- Preserved paired-end mates when one mate splits across rejected splice gaps (#6, @birnayt).
- Fixed mate-unmapped R2 strand inversion across Pass 1 binning, auto-calibration, and Pass 2 (#5, @birnayt).
- Fixed de novo paired-end gap-bridge mate orientation for RF and unstranded libraries (#4, @birnayt).
- Fixed cross-cell bridge abundance conservation, endpoint retention, bridge-skipping MEU exclusion, and deterministic tie-breaking (#3, @birnayt).

## v0.5.0 — 2026-12-17

- **Partition-of-unity fragment-length kernel and multi-channel hybrid separation:** a per-channel 16-bin empirical fragment-length kernel and channel-separated long-read flows. Human chr22 hybrid 75.98 → 84.81 (StringTie: 63.89); chr22 ONT 84.55 → 85.80 at 100.0% base precision; SIRV ONT 56.37 → 61.24 (locus sensitivity 83.3% → 94.4%); SIRV hybrid 58.33 → 59.98.
- **Consistent Gamma-Poisson NB EM and active Fisher-Laplace NML:** matched NB pricing weights; the overriding BIC floor is gone.
- **Validated-bundle singleton junction admission and strand-specific Q25 background:** mouse chr9 sparse ONT 3.01 → 9.25 (StringTie `-L`: 8.35); *S. pombe* PE 67.57 → 68.03 (locus sensitivity 27.6% → 36.7%); *D. melanogaster* 16.81 → 17.97; *A. thaliana* 5.67 → 7.21; real MinION 33.13 → 33.77.
- **Joint Poisson-Multinomial EM cross-cell phasing:** 100% exact on sparse 2×2 bridges at 2–5 UMIs per cell (from 0%), plus an Empirical-Bayes `--cell-matrix`.
- **Streaming and chimera split:** 50M alignments in 156.0 MB peak RSS; 4,000-gene BAM with one chimeric read 7.08 s → 0.61 s.
- Phred MAPQ/NH weighting of multi-mapped reads. 44/44 tests pass.

## v0.4.0 — 2026-12-17

- Constant-memory calibration pass and a coordinate-streamed, locus-by-locus BAM engine: 50M alignments in 196.7 MB peak RSS (114× less RAM) and a real 34.3M-alignment *D. melanogaster* run in 1.6 GB.
- On-demand `.fai` FASTA access and post-validation connected-component locus splitting (4,000 genes + 1 chimera: 256 transcripts in 210 s → 4,000/4,000 in 7.1 s).
- Continuous local flanking background: 1,000/1,000 single-exon genes (from 37/1,000) with 0 null false positives.
- Streaming chunked de novo assembly with a data-sized counting Bloom filter and U → T direct-RNA support.
- Native C++20 10x cross-cell phasing, `--cell-matrix`, and `-G` guide GTF. 37/37 tests pass.

## v0.3.0 — 2026-12-16

- Error-rate-calibrated splice-jitter merging, intronic overhang stub guard, leave-one-out Kirchhoff alt-TSS/TES, and exact Shannon branch-only structural MDL.
- Real 838k MinION direct RNA +11.38 intron-chain F1 to 33.59 in 6.81 s (IsoQuant 25.56; StringTie `-L` 24.40). Real *S. pombe* PE 66.10 vs StringTie 65.20; SIRV PE 30.93 vs 29.71; human chr22 PE 36.47 → 48.43; hybrid 73.93. 29/29 tests pass.

## v0.2.0 — 2026-12-16

- First release: one zero-tuning de novo and reference-guided assembler with a C++20/OpenMP BGZF/BAM front-end (25/25 tests).
- chr22 ONT 83.5 intron-chain F1 at 16.4× the speed and 7.6× less RAM than IsoQuant; de novo chr22 58.6, beating RNA-Bloom at 9.9× the speed and 16.6× less RAM.

## Known limitations in detail

Measured on v0.5.0.

- **Versus v0.4.0:** intron-chain F1 improves or ties on all 11 reference-guided benchmarks (chr22 hybrid +8.83, 75.98 → 84.81; mouse chr9 ONT +6.24, 3.01 → 9.25, passing StringTie's 8.35; SIRV ONT +4.87; *A. thaliana* +1.54; *D. melanogaster* +1.16; *S. pombe* locus sensitivity +9.1 pp).
- **Sparse unguided runs:** *D. melanogaster* 17.97 vs StringTie 22.24, *A. thaliana* 7.21 vs 9.48, and mouse chr9 ONT 9.25 vs IsoQuant 15.11. WEFT keeps higher intron-chain precision there (62.2% on *D. melanogaster*, 36.3% on *A. thaliana*, 99.4% intron precision) and 0 null false positives, at lower sensitivity.
- **Hybrid vs ONT:** chr22 hybrid (84.81, 86.7% intron-chain sensitivity) sits 0.99 below chr22 ONT (85.80, 86.1%), mainly from MAPQ = 1 paralogous short-read alignments outside the 35-gene panel and a 4 bp noisy ONT jitter offset. SIRV hybrid (59.98) sits 1.26 below SIRV ONT (61.24).
- **De novo:** the exact geometric kernel and consistent NB EM lowered simulated chr22 de novo F1 from 57.23 to 53.91 (80.6% precision, 4.85% chimeras), while SIRV (49.50 vs 49.86; chimeras 20.0% → 22.45%) and real *S. pombe* (32.60 vs 32.61, 89.7% precision) stayed nearly flat.
- **Real MinION SRR12961088:** locus sensitivity 77.8% → 66.7% and base precision 78.1% → 76.3%, while intron-chain F1 rose 33.13 → 33.77 and emitted mRNAs fell 95 → 85.
- **Runtime:** 1.3–2.7× slower than v0.4.0 on several runs (*S. pombe* 3.77 s → 7.70 s, *D. melanogaster* 6.61 s → 13.59 s, *A. thaliana* 2.97 s → 7.68 s, synthetic 50M 29.7 s → 62.4 s, chr22 de novo 1.64 s → 3.13 s, *S. pombe* de novo 102.7 s → 159.0 s). v0.5.0 was measured on a different host instance, and peak RAM on the 50M run dropped 196.7 MB → 156.0 MB.
- **Cross-cell null rate:** calibrated to nominal α = 1% (7/1,200 = 0.58% across 6 depth-heterogeneous modes, including 0/200 on Pareto-depth independent cell-specific proportions), not literally 0%.
- **Noisy long-read de novo:** > 5% error raw ONT/PacBio needs overlap-consensus graphs rather than exact k-mers; WEFT detects and rejects these inputs and points to `--bam`. Short reads and HiFi/CCS assemble de novo.
- **Shared repeats:** very large gene families sharing an identical internal repeat collapse into one high-degree de Bruijn component without paired-end mates.
- **Phasing identifiability:** cross-cell phasing assumes molecule-level isoform proportions covary across cells; independently co-regulated exons without physical linkage can also covary.
- **Clumpy background:** null calibration holds for locally uniform background; isolated 1 kb intronic piles that stand out sharply from their ±10 kb flanks look like single-exon genes (~68 single-exon calls per Mb on a clumpy 0.5x null).
