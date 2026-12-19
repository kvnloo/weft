# WEFT

[![Paper PDF](https://img.shields.io/badge/Paper-PDF-b31b1b.svg)](https://github.com/openevidence/weft/blob/main/paper/WEFT.pdf)

**v0.5.2** · Unified zero-tuning, flagship-scale *de novo* and reference-guided isoform transcriptome assembler.

https://github.com/user-attachments/assets/e8701945-349e-4106-9721-095df32704f9

*Explainer film (4:30, 1080p60) — recorded on v0.5.0. Full 1080p60 master MP4 is attached to the [v0.5.0 release](https://github.com/openevidence/weft/releases/tag/v0.5.0).*

WEFT (`weft-asm`) assembles full-length isoforms from short reads, long reads (PacBio Iso-Seq, ONT cDNA and direct RNA), hybrid short + long data, and UMI-tagged single-cell RNA-seq. One streaming C++20/OpenMP engine runs with a reference genome or fully *de novo*, with zero tuning knobs.

It can also write a per-cell isoform matrix (`--cell-matrix`) and annotate *de novo* transcripts against proteins with [PARALLAX](https://pypi.org/project/parallax-align/).

> The linked PDF describes the v0.2.0 architecture; this README reflects v0.5.2.

## What's new in v0.5.2

- **Data-driven alt-TSS/TES calibration:** replaces the fixed 0.65 Kirchhoff allowance with empirical leave-one-out residual dispersion and replaces the asymmetric 0.05/0.03 sharp-peak nulls with a length-scaled symmetric rate (`min(0.05, 30 / L_lr)`).
- **Stronger reference-guided accuracy:** human chr22 short PE reaches 53.16 intron-chain F1 (ahead of StringTie 3.0.3 at 51.51), chr22 ONT 87.05, chr22 hybrid 85.67, SIRV PE 35.15, and real 838K MinION direct RNA 38.79 (with an honest −1.78 trade-off on simulated SIRV ONT: 61.24 → 59.46).
- **Smooth splice-motif prior:** removes the discontinuous 20-junction step in favor of a smooth unconditional conjugate prior over the 256 dinucleotide-pair space.
- **v0.5.1 fixes included:** post-validation chimeric fragment clipping, split-mate retention, mate-unmapped R2 strand handling, RF/unstranded de novo gap-bridge orientation, and cross-cell bridge abundance conservation.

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

# De novo from raw FASTQ (short reads or HiFi; handles U bases)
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
5. **Streaming de novo engine.** Reads stream in 64K chunks; k comes from a HyperLogLog cardinality sketch, and a counting Bloom filter is sized to the data (≤ 4 GB).

## Benchmarks

Every run uses one binary with no dataset-specific tuning, head-to-head with StringTie 3.0.3, IsoQuant 4.2.0, RNA-Bloom 2.0.1, Trinity 2.16.5, and PARALLAX 0.2.0. Raw results: [`benchmarks/all_benchmarks.json`](benchmarks/all_benchmarks.json); rerun with [`benchmarks/run_benchmarks.py`](benchmarks/run_benchmarks.py).

### Accuracy

![Head-to-head isoform accuracy benchmarks](figures/fig2_real_and_reference_benchmarks.png)

**Reference-guided and hybrid** (`gffcompare` intron-chain F1 / base precision / time / peak RAM; no `-G`):

| Dataset | WEFT v0.5.0 | **WEFT v0.5.2** | StringTie 3.0.3 | IsoQuant 4.2.0 |
|---|---:|---|---|---|
| Human chr22 ONT (158 isoforms, simulated) | 85.80 | **87.05** / **100.0%** / 0.51s / 106 MB | 75.01 / 99.5% / 0.12s | 76.92 / 99.5% / 5.31s |
| Human chr22 hybrid (simulated) | 84.81 | **85.67** / 99.1% / 0.74s / 137 MB | 63.89 / 98.9% / 0.24s | — |
| Human chr22 short PE (simulated) | 50.50 | **53.16** / 99.0% / 0.61s / 134 MB | 51.51 / 98.9% / 0.17s | — |
| Lexogen SIRV ONT (69 isoforms) | 61.24 | **59.46** / **100.0%** / 0.22s / 57 MB | 47.62 / 100.0% / 0.04s | 49.38 / 100.0% / 4.78s |
| Lexogen SIRV hybrid | 59.98 | **61.20** / **100.0%** / 0.60s / 65 MB | 42.09 / 100.0% / 0.09s | — |
| Lexogen SIRV short PE | 32.70 | **35.15** / **100.0%** / 0.35s / 64 MB | 29.71 / 99.8% / 0.05s | — |
| Real MinION direct RNA (SRR12961088, 838K reads) | 33.77 | **38.79** / 75.7% / 18.74s / 307 MB | 24.40 / 97.0% / 11.6s | 25.56 / 98.3% / 292.4s |
| Real *S. pombe* NovaSeq PE (SRR24726866, 1M pairs) | 68.03 | **69.32** / **90.0%** / 4.40s / 146 MB | 65.20 / 79.8% / 2.74s | — |
| Real *D. melanogaster* HiSeq PE (DRR051048, 1M pairs) | 17.97 | 19.12 / 94.9% / 7.03s / 195 MB | **22.24** / 97.3% / 3.63s | — |
| Real *A. thaliana* HiSeq PE (DRR016125, 500K pairs) | 7.21 | 7.66 / 97.9% / 3.09s / 125 MB | **9.48** / 98.5% / 1.81s | — |
| Mouse chr9 4 Mb ultra-sparse ONT (IsoQuant test set) | 9.25 | 9.39 / 90.4% / 0.36s / 61 MB | 8.35 / 86.0% / 0.28s | **15.11** / 91.8% / 3.03s |

***De novo* paired-end** (F1 / precision / chimera rate / time / peak RAM):

| Dataset | WEFT v0.4.0 | **WEFT v0.5.0** | RNA-Bloom 2.0.1 | Trinity 2.16.5 |
|---|---:|---|---|---|
| Human chr22 (simulated) | 57.23 | 53.91 / **80.6%** / **4.85%** / **3.13s** / **334 MB** | 57.35 / 75.6% / 7.6% / 8.29s / 4578 MB | **60.49** / 78.1% / 6.2% / 22.47s / 813 MB |
| Lexogen SIRV (69 isoforms) | 49.86 | 49.50 / 55.1% / **22.45%** / **1.29s** / **126 MB** | **51.73** / 58.5% / 24.5% / 5.69s / 2124 MB | 46.86 / 43.5% / 35.5% / 12.58s / 1083 MB |
| Real *S. pombe* NovaSeq (500K pairs) | 32.61 | 32.60 / **89.7%** / **4.50%** / 159.0s / **2024 MB** | **34.75** / 85.4% / 6.3% / 47.1s / 9423 MB | Timed out at > 900s (26% complete) |

### Speed and memory

![Systems scaling and zero-reference PARALLAX annotation](figures/fig3_systems_scaling_and_parallax_bridge.png)

- **Human chr22 ONT:** 10.4× faster and 14.1× less RAM than IsoQuant (106 MB vs 1,497 MB), with higher intron-chain F1 (87.05 vs 76.92).
- **SIRV ONT:** 21.7× faster and 26.3× less RAM than IsoQuant (57 MB vs 1,497 MB); F1 59.46 vs 49.38.
- **Real 838K-read MinION direct RNA:** 15.6× faster than IsoQuant (18.74 s at 307 MB vs 292.4 s), and ahead of StringTie and IsoQuant on F1 (38.79 vs 24.40 / 25.56).
- **Real *S. pombe* PE:** locus sensitivity rises from 27.6% to 36.7% (StringTie: 37.7%) at 89.2% base precision (StringTie: 79.8%).
- **Real *S. pombe* de novo:** 4.7× less RAM than RNA-Bloom (2,024 MB vs 9,423 MB) with higher precision (89.7% vs 85.4%); Trinity timed out after 15 minutes.
- **PARALLAX annotation:** the 300 longest *S. pombe* de novo transcripts (v0.2.0 output) vs 500 proteins took 99.4 s on one NVIDIA H100, annotating 154 transcripts across 96 proteins, 81 at 100.0% amino-acid identity.

### Scale and stress tests

| Stress test | WEFT v0.4.0 | **WEFT v0.5.0** |
|---|---|---|
| Synthetic 50M alignments (10 chromosomes, 25,000 genes) | 196.7 MB peak RSS, 29.7s | **156.0 MB** peak RSS, 62.4s, 25,000/25,000 transcripts |
| Intron-poor genome (1,000 single-exon genes, 600k reads) | 1,000/1,000 in 0.62s | **1,000/1,000** in 0.85s (100.7 MB; nulls stay at 0 false positives) |
| 4,000-gene BAM + 1 chromosome-spanning chimeric read | 4,000/4,000 in 7.08s | **4,000/4,000** in **0.61s** (118.5 MB; 11.6× faster) |
| Sparse 10x 2×2 unspanned bridge (200 cells) | 0% pass | **100%** exact at U = 2–5 (10% at U = 1); 7/1,200 = 0.58% false positives at nominal α = 1% |
| Real *D. melanogaster* PE scaling (2.1M → 8.6M alignments) | 247.9 MB → 464.5 MB (1.6 GB at 34.3M) | Same bounded streaming design (259.2 MB at 1M pairs) |
| Direct-RNA FASTQ (U bases) / noisy 10% ONT de novo | Assembles / `ValueError` | **Assembles (U → T)** / depth-gated `ValueError` (sparse HiFi accepted) |

### Null calibration and invariants

![Paradigm comparison, null calibration, and UMI/bridge invariants](figures/fig1_paradigm_comparison_and_invariants.png)

*The five-paradigm comparison panels show the archived v0.2.0 architecture; all accuracy panels in Figures 2–3 are regenerated from v0.5.0 results.*

- **Zero false transcripts** on uniform unspliced background (0.2x–5x), 45% partial-chromosome carpets (1x–5x), empty-scaffold 5x nulls, 2% motif-random splice gaps, and 0.2%–2% GT-AG-targeted splice gaps (1x–5x, with and without `--ref`).
- **No false internal starts** under steep 3' coverage bias (half-life down to 346 bp across 1.5 kb internal exons).
- **Random DNA, shuffled junctions, and permuted barcodes** all give clean results; 53/53 tests pass.
- **C++ and Python solvers agree** on 600/600 random multi-seed graphs; every reference-guided mode runs the same C++ front-end.

<details><summary>Fixed internal constants</summary>

WEFT exposes zero tuning knobs (no coverage, FPKM/TPM, or k-mer flags). Every benchmark used the same binary and these fixed defaults; because fixed dimensionless defaults remain, we do not call WEFT "parameter-free".

**Core solver** (`weft_core.cpp`, `core.py`): FWER α = 0.01; bridge-swap threshold χ²(1, 0.99) = 6.635; bulk NB dispersion φ = 0.05 (0.0 Poisson for UMI-collapsed molecules; single-exon background floor φ_bg ≥ 0.10); 3' decay cap γ ≤ 0.005 per bp; branching-fork structural weight 0.5 ln L (linear edges carry 0 bits); background jump cap 4 (eps floor 1e-3); dust path floor < 2.0 molecules; residual-flow proposal edge floor 0.5, observed weight 0.15, step offset −0.5; runtime guards: self-stopping CG bounded at `max(256, 4 * n_nodes)` (reference) or 256 (de novo), 120 EM steps, 6 Dinkelbach sweeps, suffix depth 12, diagonal NML guard above 64 isoforms, 2-opt skipped above 32 paths, bottom-16 backward pruning above 24 paths.

**Streaming reference front-end** (`weft_bam_ref.hpp`): batch flush 262,144 reads or 128 closed bundles, using BAM mate bounds (≤ 25,000 bp + 1,000 bp read-length margin); local flanking background `max(Q25(left 10 kb unmasked bins), Q25(right 10 kb unmasked bins), 0) / 1000 + 1e-9`, where Q25 is a hand-picked lower quartile; mapping-probability weight `min(1/NH, 1 - 10^(-MAPQ/10))` (MAPQ ≥ 40 or 255 → 1.0); 16-bin per-channel fragment-length quantiles (tlen ≤ 2000; with < 10 pairs, fallback `max(r+20, 2r)`; minimum bin max(15, ·) bp; overlap threshold δ = min(5, max(1, ⌊L/2⌋)) bp, or 0.5 step when `k_overlap > 0`; without channel models, 10 bp rounding into ≤ 16 bins, a `1.5 * med_read_len_bp` floor for merged de novo PE, default 150 bp); `-G` snapping bonus `ln(max(tot_m, 20) + 128)`; minimum intron 20 bp; minimum intronic segment 20 bp; intron support `cnt >= 1.99` (or `cnt >= 0.90` for `-G` guide introns, plus singleton admission for `0.90 <= cnt < 1.99`, `pd <= 1.001`, ≥ 10 bp overhang in a validated spliced locus), validated by `local_channel_mdl_branch_test` with `eps_j = max(1e-3, meps^2)` (5× for non-canonical motifs, `n_branches` 16 vs 3, parent floor 0.25 × max count); locus `eps_hat = max(1e-3, mean_e^2)`; library-wide canonical motif set (≥ 1% frequency, smooth unconditional conjugate prior with +0.5 Jeffreys plus +2.0 GTAG / +0.2 GCAG and ATAC pseudo-counts, OOB log(0.5/128)); junction snapping radius 0 if err < 0.015 and canonical, else 1–8 bp (micro-snap ±4 bp when err ≥ 0.02); retained-intron error rate 0.05 (≥ 2 full-span reads); island dip and bundle gap 50 bp (mate dip bridge ≤ 350 bp, mate cluster span ≤ 25,000 bp, unique bridge ≤ 4 hops); outer unspliced segment floor 1% of the locus peak junction; long-read alt-TSS/TES sharp peaks (unpaired, aligned ≥ 250 bp, span ≥ 300, ≥ 3 nodes, ≥ 5 hits, ≥ 40 bp exon, ≥ 45% within ±15 bp, symmetric length-scaled null `min(0.05, 30 / med_long_read_len_bp)`) or a leave-one-out Kirchhoff flow-excess test (`p0(u) = min(0.95, 1 - allow_loo * exp(-gamma_loo * L_u))`, where `allow_loo = max(0, 1 - max(sqrt(max(phi, 0.05)), Q75_loo_residual))` falls back to `1 - sqrt(0.05)` with a single calibrating exon, `gamma_loo` in [0, 0.005], abstaining without a calibrating exon); BAM header caps 512 MB text, 64 MB record, 2M references, 4096 bp names.

**Streaming de novo front-end** (`weft_core.cpp`): chunk size 65,536 reads; 14-bit HyperLogLog (16 KB) plus a 1/64-subsampled 21-mer solid sketch (8 MB) for a birthday-bound k ∈ [19, 31] (`(2 * G_solid)^2 / 0.001`, ≤ median length / 3); canonical 2-bit counting Bloom filter of 32 × raw bases (8 MB to 4 GB) above 5M bases; noisy long-read guard `med_len >= 500 && sub_solid_distinct >= 10 && mean_solid_obs >= 2.0 && sub_obs_total >= 500 && eps > 0.05 -> ValueError`; Poisson E[C | C ≥ 2] error correction gated at ≥ 100 solid k-mers and mean ≥ 3.0 (10 fixed-point iterations); dead-end tips ≤ 2k + 4; read-anchored gap bridge (≥ 2 reads, window k + 45 bp); paired-end overlap ≥ 13 bp (≥ 2 pairs); reverse-complement dedup at ≥ 75% of 32 sampled interior k-mers; minimum contig max(100, 2k) bp.

**Duplicates, UMIs, and cross-cell phasing** (`umi.py`, `cross_cell.py`, `weft_core.cpp`): duplicate shrinkage τ = max(5 m_med, 10); UMI space cap 4^min(L, 12); phasing needs ≥ 5 cells with ≥ 1.0 UMI per side; adaptive permutations `min(50000, max(400, ceil(10 / alpha_bonf)))`; Bonferroni p ≤ 0.01 / n_bridges; permutation strata of `min(16, max(4, n_v/8))` cells (merged if the tail is < 4); nested conditional multinomial EM (25 iterations, Jeffreys +0.5 smoothing, 1e-4 pseudo-count); BIC gate `0.5 * (D_p - 1) * (D_s - 1) * ln(tot_q)`; joint Poisson-Multinomial EM (30 iterations, ≤ 5 starts, 0.01/1e-4 pseudo-counts); transition weight ≥ 0.10; `--cell-matrix` Gamma concentration κ = 2.0 with 15 MAP-EM iterations (so every expressed cell gets a tiny nonzero weight on every isoform of a locus, not exact zeros).

</details>

## Limitations

- **Sparse unguided short reads:** trails StringTie on *D. melanogaster* (19.12 vs 22.24) and *A. thaliana* (7.66 vs 9.48), and IsoQuant on sparse mouse ONT (9.39 vs 15.11), at higher precision.
- **v0.5.x trade-offs:** the length-scaled symmetric peak null in v0.5.2 lowers simulated Lexogen SIRV ONT F1 from 61.24 to 59.46 (−1.78, still +10.08 ahead of IsoQuant) while lifting human chr22 ONT (+1.25) and hybrid (+1.46); simulated chr22 de novo F1 remains 53.91 vs 57.23 in v0.4.0.
- **Noisy long reads de novo:** raw reads with > 5% error are rejected; use `--bam` reference-guided mode instead.
- **Shared repeats:** large single-end gene families sharing an identical internal repeat collapse in de novo mode; paired-end reads mitigate this.
- **Phasing and nulls:** cross-cell phasing is calibrated to α = 1% (0.58% measured), not zero, and sharply clumped intronic piles can be called as single-exon genes.

Every measured trade-off is listed in [CHANGELOG.md](CHANGELOG.md#known-limitations-in-detail).

## Citation

```bibtex
@software{tarashansky2026weft,
  author  = {Tarashansky, Alexander},
  title   = {WEFT: Unified Zero-Tuning De Novo and Reference-Guided Isoform Transcriptome Assembly},
  version = {0.5.2},
  year    = {2026},
  url     = {https://github.com/openevidence/weft}
}
```

See also [`CITATION.cff`](CITATION.cff).

## License

MIT License — Copyright (c) 2026 Alexander Tarashansky, OpenEvidence. See [`LICENSE`](LICENSE).
