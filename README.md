# K562 ChIP-seq on T2T-CHM13v2.0 (centromere-aware)

Paired-end ChIP-seq (e.g. H3K36me2, H3K9me3) with an optional *Drosophila* S2
spike-in (`--spikeIN s2`) and/or EpiCypher K-MetStat barcoded nucleosomes
(`--spikeIN kmetstat`), aligned to premade CHM13v2.0 and BDGP6 bowtie2 indexes. Then: a QC
table, bigWigs, and figures and DESeq2 statistics per centromere unit: the
active HOR array of each chromosome (from your BED) and every other CenSat
satellite feature, e.g. `chr3|active_hor(S01/1C3H1L)` or `chr9|hsat3`.

With `--CHM13 1` (CHM13 cells) the pipeline adds the CDRs and a positional
single-copy k-mer analysis; see [CHM13 samples](#chm13-samples---chm13-1).
With `--genome rpe1` it aligns to the diploid T2T-RPE1 genome instead; see
[RPE1 genome](#rpe1-genome---genome-rpe1).

![pipeline](pipeline_overview.svg)

## Project layout

Run the pipeline from a project folder that holds the sample sheet and a
`FastqFiles/` folder with every FASTQ. All output folders are created in the
project folder, next to `FastqFiles/`.

```
MyProject/                  <- run the pipeline from here
├── samples.tsv             fastq_1 / fastq_2 = file names only
├── FastqFiles/             all *.fastq.gz
│   ├── ChIP1_R1_001.fastq.gz
│   └── ...
│   (created by the pipeline:)
├── trimmed/  bam/  bigwig/  qc/  figures/  regions/  diff/  reference/  logs/
├── SampleFiles/DomainCalling/  DomainCalls/    with --domains 1
├── by_antibody/<antibody>/  every result of one antibody (links), see "Results per antibody"
├── pipeline.log
└── test_run/               everything from --test, same structure
```

`FASTQ_DIR` and `OUTDIR` in `config.sh` are relative to the project folder.
Their defaults are `FastqFiles` and `.`.

`SAMPLE_SHEET` (default `samples.tsv`) is looked for in this order:

1. the project folder;
2. the folder of the config;
3. the pipeline folder.

So `MyProject/ChIP_T2T_pipeline/samples.tsv`, run with
`bash ChIP_T2T_pipeline/run_pipeline.sh` from `MyProject/`, works too. The log
line `Sample sheet:` shows which file was used.

## Quick start

```bash
cd MyProject
P=/path/to/ChIP_T2T_pipeline
# 1. edit $P/config.sh (conda envs, threads, index and BED paths, REF_CONDITION) and samples.tsv
# 2. check the design and that every FASTQ is in FastqFiles/
bash $P/run_pipeline.sh --dry-run
# 3. quick end-to-end test: 100k read pairs per sample, written to test_run/
bash $P/run_pipeline.sh --test
# ... or a sample sheet somewhere else, and a real run on ~50M read pairs per sample
bash $P/run_pipeline.sh --samplefile sheets/cutrun.tsv --subsample 50M --spikeIN kmetstat
# 4. run everything (no spike-in)
nohup bash $P/run_pipeline.sh > run.log 2>&1 &
# ... or with the Drosophila S2 spike-in
nohup bash $P/run_pipeline.sh --spikeIN s2 > run.log 2>&1 &
# ... or K-MetStat for the histone marks and S2 for the rest (e.g. CENP-A)
nohup bash $P/run_pipeline.sh --spikeIN kmetstat+s2 > run.log 2>&1 &
# 5. broad domains on a finished run (or add --domains 1 to a full run)
bash $P/run_pipeline.sh --steps domains
```

`--dry-run` lists any FASTQ that isn't in `FastqFiles/`. A run that includes the
`preprocess` step stops before doing anything if a FASTQ is missing.

`--spikeIN` picks the spike-in: `none` (the default), `s2`, `kmetstat` or `kmetstat+s2`.

- **`none`:** everything is normalized to sequencing depth only:
  - CPM bigWigs;
  - `log2ratio.readCount` tracks;
  - DESeq2 library-size factors.

  No fly alignment is done, and the spike-in columns of the QC table are `NA`.
- **`s2`:** pairs that don't align to human are aligned to `DM_INDEX`. This adds the spike-in bigWigs and log2 tracks. DESeq2 then runs twice, with library-size and with spike-in size factors, into `diff/<set>/library/` and `diff/<set>/spikein/`, each with the same tables and figures.
- **`kmetstat`:** the EpiCypher SNAP K-MetStat barcodes (`KMETSTAT_BARCODES`) are counted in the FASTQs. Each ChIP is normalized with the barcode reads of its antibody's **target nucleosome**, e.g. H3K9me3 for a K9me3 ChIP (see [K-MetStat spike-in](#k-metstat-spike-in---spikein-kmetstat)). The outputs are the same as with `s2`. Every antibody needs a target nucleosome, otherwise the run stops at the start.
- **`kmetstat+s2`:** both spike-ins are processed for every sample and both are reported in the QC table. An antibody with a target nucleosome uses K-MetStat as long as every one of its ChIPs has at least `MIN_KMETSTAT_READS` target barcode reads (default 1000); otherwise the whole antibody falls back to S2, with a warning, so its conditions stay on one spike-in scale. Antibodies without a target nucleosome (e.g. CENP-A, which is not in the panel) use S2.

You can also set `SPIKEIN="s2"` (or another mode) in `config.sh`; the command-line option takes priority. You can switch modes in the same `OUTDIR`: the spike-in counts are redone and the plots and DESeq2 follow the new mode. Note that switching to a mode with `s2` re-runs the human alignment, because the reads that didn't align to human weren't kept. Switching to a mode with `kmetstat` counts the barcodes, so run it `--from preprocess` (finished alignments are kept) with the FASTQs still in `FastqFiles/`.

`--test` subsamples every FASTQ pair with `seqtk sample -s 11` (same seed for R1
and R2, so mates stay paired) to `TEST_READS` pairs. It writes to `test_run/`
inside the project folder, so test and real results never mix. It needs `seqtk` in `CONDA_ENV`. With 100k
reads the spike-in warnings and the statistics are expected to be weak; the
point is to check that every step runs.

`--samplefile FILE` reads the sample sheet from `FILE`, relative to the project
folder (or an absolute path). Without it, `SAMPLE_SHEET` from `config.sh` is used.

`--subsample X` analyses about `X` read pairs per sample, e.g. `50M`, `500K` or
`50000000`. Each pair of FASTQs is counted and the same fraction is kept from R1 and
R2 (`seqtk sample -s TEST_SEED`, so mates stay paired). A sample with fewer pairs is
kept whole. One sample is subsampled at a time, and its subsampled FASTQs are deleted
once they are trimmed (and their K-MetStat barcodes counted), so the disk only holds
one at a time. The results go to `<OUTDIR>/subsample_<X>` (e.g. `results/subsample_50M`).
That folder is not cleared, so a rerun continues where it stopped, and
`qc/<name>.subsample.txt` records the pairs before, the fraction and the target.
`--subsample` can't be combined with `--test`.

## Reference and annotations (config.sh)

The genome is chosen with `--genome chm13|rpe1` (or `GENOME` in config.sh; default `chm13`).
Each genome sets its own `HS_INDEX`, `HOR_BED`, `CENSAT_BED`, `CENSAT_URL`, `CDR_BED` and
`KMER_DB`; the defaults below are for `chm13` (`rpe1` uses no CenSat). For `rpe1` see
[RPE1 genome](#rpe1-genome---genome-rpe1).

| setting | default |
|---|---|
| `GENOME` | `chm13` (`--genome` overrides) |
| `HS_INDEX` | `/home/ec2-user/Genomes/HumanT2Tv2_bowtie2/chm13v2.0/chm13v2.0` |
| `DM_INDEX` | `/home/ec2-user/Genomes/BDGP6/BDGP6` (used only with `--spikeIN s2` or `kmetstat+s2`) |
| `KMETSTAT_BARCODES` | the 32 K-MetStat barcodes as `mark:barcode` (with `kmetstat`); check them against your panel lot |
| `KMETSTAT_TARGETS` | empty; `antibody=mark` for antibody names that aren't a panel mark (with `kmetstat`) |
| `HOR_BED` | `/home/ec2-user/data/BedFiles_T2T/T2T_HOR.bed` (active HOR arrays) |
| `CDR_BED` | `/home/ec2-user/data/BedFiles_T2T/T2T_CDR_Modified.bed` (used with `--CHM13 1` or `--CDR 1`) |
| `CENSAT_BED` | `/home/ec2-user/data/BedFiles_T2T/chm13v2.0_censat_v2.1.bed` (downloaded if missing) |

The HOR and CDR BEDs need chrom, start and end in columns 1–3, using the same
chromosome names as `HS_INDEX`. The reference step warns if some don't match, and stops
if none do.

How the region sets are combined:

- Intervals on one chromosome are merged into one unit per chromosome.
- The HOR family in the unit name (e.g. `S1C1/5/19H1L`) comes from CenSat.
- CenSat supplies every other satellite class. Its own active HOR is replaced by `HOR_BED`.
- **HSat4 and HSat5** have no class of their own in CenSat v2.1. They are listed in its mixed
  `censat` class with the family in brackets, e.g. `censat_X_2(HSat4)`. The pipeline turns
  them into `hsat4` and `hsat5` units, e.g. `chrX|hsat4`, in the HSat group.
- Units below `MIN_ARRAY_BP` (10 kb) are dropped, except those of `KEEP_CLASSES`
  (`hsat4 hsat5`), which are kept at any size. These are small: in CHM13, 0.24 Mb of HSat4 on
  chr16, 19 and X, and 0.16 Mb of HSat5 in 1–7 kb pieces on 14 chromosomes. Expect few reads
  and noisy values, most of all for HSat5.
- Heatmaps draw CenSat pieces of at least `HEATMAP_MIN_BP` (50 kb), and of at least
  `MIN_ARRAY_BP` for `KEEP_CLASSES`. That shows the longer HSat4 arrays. No HSat5 piece is long enough,
  so HSat5 is only in the boxplots, tables and DESeq2 figures.

- With `--CDR 1` or `--CHM13 1`, `CDR_BED` adds a third set. The CDRs were mapped
  in CHM13 cells and sit elsewhere in other cell lines, so they are left out by
  default. Use `--CDR 1` to include them anyway, e.g. to compare with CHM13. This
  set overlaps the HOR set (a CDR lies inside its HOR array), so each set is
  counted separately.

If the CDR setting or `KEEP_CLASSES` changes between runs, or the regions are from before v1.2, the regions are rebuilt automatically,
even with `--from plots` or `--steps diff`. Heatmap matrices, boxplot summaries and featureCounts tables made
from the old regions are deleted and redone.

Run part of it, or redo a step:

```bash
bash $P/run_pipeline.sh --steps qc,bigwig      # only these steps
bash $P/run_pipeline.sh --from plots           # plots and everything after
bash $P/run_pipeline.sh --steps plots --force  # redo even if outputs exist
```

Every step skips outputs that already exist, so a crashed run continues where it stopped.

## Sample sheet (`samples.tsv`)

Tab-separated. Columns are matched by header name, in any order.

| column | meaning |
|---|---|
| `name` | unique sample name (letters, digits, `.`, `_`, `-`) |
| `fastq_1`, `fastq_2` | FASTQ file names in `FastqFiles/` (e.g. `ChIP1_R1_001.fastq.gz`); an absolute path is used as is |
| `antibody` | `input` / `Input` for inputs, otherwise the target, e.g. `K36me2` |
| `condition` | `Control`, `KO`, `T1`, ... (each is compared to `REF_CONDITION`; case-sensitive) |
| `replicate` | `1`, `2`, ... |
| `input` *(optional)* | explicit input name; overrides automatic pairing. `-` = no input |
| `assay` *(optional)* | `chip` (default) or `cutrun` (`CUT&RUN`, `cut_and_run` and `CnR` work too). Decides how duplicates are handled, see below |
| `input_fastq_1`, `input_fastq_2` *(optional)* | the FASTQs of this ChIP's input, in `FastqFiles/`. `-` (or empty, for `cutrun`) = no input |
| `spikein` *(optional)* | `none`, `s2`, `kmetstat` or `kmetstat+s2`: the spike-in of this sample, as `--spikeIN` but per row. Empty = `--spikeIN` (or `SPIKEIN` in `config.sh`) |

`antibody` `IgG` (any case) marks an **IgG control**. It is aligned like any other
sample and shown in the QC table, the fingerprint, the correlation / PCA and next to
the ChIPs of the same assay in the coverage heatmaps. It is never used as an input:
no log2(ChIP/IgG) tracks and no DESeq2 on it.

**Inputs** can be given in three ways:

1. **Input rows** (as in v1.0): rows with antibody `Input`. Each ChIP is paired with the
   input of the **same condition, assay and replicate**. If that doesn't exist, it falls
   back to the first input of the same condition and assay.
2. **Input columns**: `input_fastq_1` / `input_fastq_2` on the ChIP row. An input used
   by several ChIPs (same two files) is processed once. It is named from the `input`
   column if given, otherwise from the file name (`CtrlIn1_R1_001.fastq.gz` → `CtrlIn1`).
   Its condition, replicate and assay come from the ChIP row; one input can't be used by
   two conditions.
3. **No input**: `-` in `input` or in the input columns. This is the normal case for
   CUT&RUN; a `cutrun` row without any input is run without one. A `chip` row without an
   input stops the run unless it says `-` explicitly.

Per antibody, all samples must have the same assay and the same `spikein`, and either
all ChIPs have an input or none do; otherwise the run stops at the start. Name a CUT&RUN antibody differently
from a ChIP one (e.g. `K27me3_CnR`). Sample sheets from v1.0 (no `assay`, input rows)
work unchanged.

Example with inline inputs, a CUT&RUN antibody without input and an IgG:

```
name        fastq_1               fastq_2               antibody  condition  replicate  assay   input_fastq_1             input_fastq_2
Ctrl_K9_1   K9_1_R1.fastq.gz      K9_1_R2.fastq.gz      K9me3     control    1          chip    CtrlIn1_R1.fastq.gz       CtrlIn1_R2.fastq.gz
NSDi_K9_1   NK9_1_R1.fastq.gz     NK9_1_R2.fastq.gz     K9me3     NSDi       1          chip    NIn1_R1.fastq.gz          NIn1_R2.fastq.gz
Ctrl_CA_1   CA_1_R1.fastq.gz      CA_1_R2.fastq.gz      CENPA     control    1          chip    CtrlIn1_R1.fastq.gz       CtrlIn1_R2.fastq.gz
Ctrl_K27_1  K27_1_R1.fastq.gz     K27_1_R2.fastq.gz     K27me3    control    1          cutrun  -                         -
NSDi_K27_1  NK27_1_R1.fastq.gz    NK27_1_R2.fastq.gz    K27me3    NSDi       1          cutrun  -                         -
Ctrl_IgG_1  IgG_1_R1.fastq.gz     IgG_1_R2.fastq.gz     IgG       control    1          cutrun  -                         -
```

(`CtrlIn1` is shared by `Ctrl_K9_1` and `Ctrl_CA_1` and processed once.) `--dry-run`
prints the resulting design: every sample with its assay and input.

**Spike-in per sample.** With a `spikein` column, `--spikeIN` only fills the empty
cells, so one run can mix ChIPs with S2, CUT&RUN with K-MetStat and antibodies without
a spike-in. Only the samples that need it get the S2 alignment or the barcode count. An
input carries every spike-in its ChIPs use (needed for the input correction). Antibodies
with `none` get CPM tracks and library-size DESeq2 only; their spike-in DESeq2 is
skipped, and the spike-in tracks and figures leave them out (a CPM boxplot is added so
they still appear). The spike factors of all spiked ChIPs share one geometric mean.
`--dry-run` lists the spike-in of each sample.

**Assay and duplicates.** Every sample is aligned with `bowtie2 --dovetail` (CUT&RUN
fragments can be shorter than the reads, so mates overhang each other) and duplicates
are **marked**, not removed. The analysis BAM then drops them for `chip` and keeps them
for `cutrun`, where identical fragments are expected from MNase cutting at the same
sites. The human and S2 fragment counts follow the same rule; K-MetStat barcodes are
counted in the reads before alignment, so they always include duplicates.
`pct_duplicate` in the QC table is reported for both.

## Steps and outputs (in the project folder)

| step | what it does | main outputs |
|---|---|---|
| `reference` | checks `HS_INDEX` / `DM_INDEX`, lists human contigs (chrY dropped), checks BED chromosome names | `reference/hs_contigs.txt` |
| `preprocess` | [`--test` / `--subsample`: seqtk] → [`kmetstat`: barcode counts] → cutadapt → bowtie2 `--dovetail` to human → markdup (marked); [`s2`: pairs not aligned to human → bowtie2 to BDGP6 → markdup]; analysis BAM (proper pairs, all MAPQ, chrY dropped, duplicates dropped for `chip`, kept for `cutrun`); human/spike-in counts | `bam/<name>.{dedup,all,spikein}.bam` (see "BAM files"), `qc/<name>.kmetstat.tsv` |
| `qc` | QC table, scale factors, QC figure, K-MetStat specificity | `qc/qc_summary.tsv`, `qc/scale_factors.tsv`, `qc/qc_overview.png`, `qc/kmetstat_specificity.tsv` |
| `bigwig` | CPM, spike-in and log2(ChIP/input) bigWigs per read set (no log2 tracks for ChIPs without an input) | `bigwig/<set>/<name>.*.bw` |
| `regions` | HOR BED + CenSat (+ CDR BED with `--CHM13 1`) → units, pieces and heatmap groups | `regions/censat_units.tsv`, `regions/heatmap/*.bed` |
| `plots` | fingerprint, correlation + PCA, deepTools heatmaps/profiles, boxplots | `figures/<set>/...` |
| `diff` | featureCounts fragments per unit → DESeq2, every condition vs reference, per antibody | `diff/<set>/counts.tsv`, `diff/<set>/<norm>/...` |
| `domains` *(only with `--domains 1`)* | Domain_Calling (histoneHMM) per antibody, assay and condition, see [Domain calling](#domain-calling---domains-1) | `SampleFiles/DomainCalling/*.tsv`, `DomainCalls/FinalDomains/...` |
| `split` *(always last, unless `--split 0`)* | links the results of each antibody into a folder of its own, see [Results per antibody](#results-per-antibody-by_antibody) | `by_antibody/<antibody>/...` |

### QC table (`qc/qc_summary.tsv`)

The table has one row per sample with these columns:

- `assay` (`chip` / `cutrun`), `spikein` (the sample's spike-in) and `input` (`-` = none)

- `raw_pairs` and `pct_pairs_kept` (after trimming)
- `pct_aligned` (bowtie2 overall)
- `pct_duplicate` (markdup)
- `fragments_all` and `fragments_unique` (human; MAPQ ≥ `MIN_MAPQ`) and `pct_unique`
- `spikein_fragments` and `pct_spikein` (S2)
- `kmetstat_reads` (all barcode reads, R1 + R2), `kmetstat_target_reads` (the target nucleosome's, ChIPs only) and `pct_kmetstat` (barcode reads as % of all reads)
- `spike_type` (`s2` or `kmetstat`), `input_correction` (`yes`, or `no` for a ChIP without an input or whose input has no spike-in reads) and `spike_factor` (ChIPs only)

`qc/qc_overview.png` shows the same metrics as bars.

### bigWigs (`bigwig/<set>/`)

All tracks are in bins of `BIN_SIZE` (1 kb).

| file | samples | scaling | what 0 means | use it for |
|---|---|---|---|---|
| `<name>.CPM.bw` | all (ChIPs, inputs, IgG) | counts per million | no reads | raw signal, checking inputs. Hides global changes |
| `<name>.spikein.bw` | ChIPs, if spike-in | coverage × `spike_factor`, the factor DESeq2 uses in `diff/<set>/spikein/` | no reads | **KO vs control in a genome browser**, with the same y-axis range for all samples |
| `<name>.log2ratio.readCount.bw` | ChIPs with an input | log2(ChIP/input), equal total reads | genome average, so for a broad mark the background is negative | quick enrichment check. Hides global changes |
| `<name>.log2ratio.centered.bw` | ChIPs with an input | log2(ChIP/input), with the ChIP scaled so its own background equals the input. Used by the heatmaps and boxplots | **background** (1 = 2× background) | **enrichment within one sample**. Hides global changes |
| `<name>.log2ratio.spikein.bw` | ChIPs with an input, if spike-in | log2(ChIP × `spike_factor` / input CPM). Used by the boxplots | no special meaning | comparing samples only, see the caution below |

**Caution, `log2ratio.spikein`:** the ChIP is on the scale of raw coverage and the input on the
much smaller CPM scale, and 1 is added to both before the log. In most bins that 1 outweighs the
input, so the track behaves mostly like log2 of `spikein.bw`, except where the input is very high
(e.g. collapsed repeats). For KO vs control, use `spikein.bw` and `diff/<set>/spikein/`. DESeq2 and
the other tracks are not affected.

How the centered track is made (per ChIP). Both available methods use the same
published principle: scale the ChIP to the input using only background regions,
so that log2(ChIP/input) = 0 in background.

- **`BG_METHOD=ses` (default): deepTools SES,** `bamCompare --scaleFactorsMethod SES`.
  Signal extraction scaling (Diaz et al. 2012, *Stat Appl Genet Mol Biol* 11(3);
  deepTools: Ramírez et al. 2016, *Nucleic Acids Res* 44:W160) takes the scale
  factor from the part of the genome where the ChIP has the least signal.
  - It samples `SES_SAMPLES` (100,000) regions of `SES_SAMPLE_LENGTH` (10 kb),
    about a third of the genome. The deepTools default is 100,000 × 1 kb, which
    holds too few reads for a low-depth library such as your 8-million-read
    Ctrl R2.
  - If SES still fails for a sample, that sample falls back to NCIS-style
    scaling with a warning.
- **`BG_METHOD=ncis`: NCIS-style,** the same principle as NCIS (Liang & Keleş
  2012, *BMC Bioinformatics* 13:199): the ratio of summed ChIP to input counts in
  low-signal windows. Computed by [scripts/center_log2.py](scripts/center_log2.py),
  then applied with `bamCompare`.

`qc/background_offsets.tsv` lists the NCIS-style background level of every
sample (always computed; the DESeq2 enrichment panel uses it). Its
`track_method` column says which method made each centered track.

The NCIS-style steps:

1. **Windows:** the 1 kb bins of the ChIP and input CPM tracks are summed into
   `BG_WINDOW` (50 kb) windows. The even-numbered and odd-numbered bins of each
   window are kept apart.
2. **Well-mappable windows:** input CPM ≥ `BG_MIN_INPUT_FRAC` (0.5) × the median.
   This drops unmappable and low-coverage regions. `chrM` and `chrY` are left out
   (`BG_SKIP_CHROMS`).
3. **Background windows:** the `BG_QUANTILE` (20%) of those with the lowest ChIP
   CPM, chosen on the even bins.
4. **Offset:** log2(sum of ChIP CPM / sum of input CPM) over the background
   windows, measured on the odd bins.
5. **Track:** `bamCompare --operation log2 --pseudocount 1 --scaleFactors s:1`,
   with s = 2^−offset × cpm_ChIP / cpm_input. The ChIP is scaled to the input's
   raw-count level in the background **before** the pseudocount is added, so
   background bins come out around 0.

Why it's done this way:

- **Ratio of sums, not a median of per-bin ratios:** in 1 kb background bins many
  ChIP read counts are 0. The ratio there is set by the pseudocount and the input
  depth (e.g. exactly log2(1/3)), not by the ChIP background.
- **Different bins for choosing and measuring:** choosing the windows with the
  fewest ChIP reads on the same counts would also pick low noise, and bias the
  offset down, more so for shallow samples.
- **Scaling in bamCompare, not subtracting from the readCount track:** at 1 kb, the
  readCount track's background is floored by the pseudocount (around −1.5). With a
  true background of around log2 −4, subtracting the offset would push the
  background to about +3.

The residual: single 1 kb background bins hold only a few reads, so their log2
values scatter around 0 and average slightly below it. That is counting noise,
not an offset; it averages out over arrays, units and the boxplots.

Synthetic tests (NCIS-style):

- **Equal background, different depth:** two ChIPs had the same true background
  (log2 −1.87) but different depth, and in the shallow one 45% of background bins
  had 0 reads. The offset came out as −1.87 for both.
- **Deep background:** with a true background of log2 −4.5, the offset came out
  as −4.56. The centered track then averaged −0.46 in background, +2.6 in
  moderately marked regions and +5.0 in domains. Subtracting the offset instead
  gave +3.05 in background.

The offsets are listed in `qc/background_offsets.tsv`. A strongly negative
offset (e.g. −4: ChIP coverage in background is 1/16 of input) is expected for a
broad mark with a good IP. Differences between samples reflect real differences in how much of
the ChIP signal is background. Centered tracks remember how they were made
(`<bw>.factor`) and are rebuilt when the method or its settings change.

Which track to use:

- **Signal within a sample** (is the HOR above background?): use `centered`.
- **KO vs control:** `centered` removes global differences, just like
  readCount does. Use `spikein.bw` and the spike-in DESeq2 results
  (`diff/<set>/spikein/`) for that comparison.

### Figures (`figures/<set>/`)

Every figure is written as both `.png` and `.pdf`, including the R figures in
`qc/`, `figures/<set>/boxplots/` and `diff/`.

- `fingerprint`: ChIP enrichment QC.
- `correlation_spearman`: sample similarity, all samples, based on CPM over CenSat units.
- `pca`: the same CPM values, ChIPs only (inputs left out, so they don't dominate the first component).
- `heatmap_log2ratio_centered`, `profile_log2ratio_centered`: `<ChIP>.log2ratio.centered.bw` across the arrays (0 = background).
  - Rows are grouped as Active HOR, Inactive HOR, HSat and Other satellite, plus CDR first with `--CDR 1` or `--CHM13 1`.
  - Each array is scaled to `HEATMAP_BODY`, with `HEATMAP_FLANK` shown on each side.
- `heatmap_coverage_CPM_<antibody>`, `profile_coverage_CPM_<antibody>`: always made, **one per antibody**. Coverage across the arrays, one column per sample: that antibody's ChIPs (`<ChIP>.CPM.bw`), then the inputs those ChIPs are paired with (`<input>.CPM.bw`, labelled "(CPM)").
- `heatmap_coverage_spikein_<antibody>`, `profile_coverage_spikein_<antibody>`: with `--spikeIN s2`. The same, but with `<ChIP>.spikein.bw` for the ChIPs.

With `--spikeIN s2` you therefore get `log2ratio_centered` (all ChIPs) plus
`coverage_CPM_<antibody>` and `coverage_spikein_<antibody>` for each antibody. Cached matrices and
summaries are rebuilt automatically when a bigWig they were made from is newer.
- Boxplots in `boxplots/`, one set per track:
  - `log2ratio.centered`: 0 = background.
  - the coverage track (`CPM`, or `spikein` with a spike-in).
  - `log2ratio.spikein`, only with `--spikeIN s2`.

  Each set contains:
  - `<track>_<antibody>_by_class.png`: one point per unit, grouped by satellite class and condition.
  - `<track>_<antibody>_hor_cdr_by_chrom.png`: the active HOR array of each chromosome (and its CDR with `--CDR 1` or `--CHM13 1`), with replicates and condition means.
  - `<track>_per_unit.tsv`: the values behind both plots.

### Differential analysis (`diff/<set>/<norm>/`)

Fragments are counted with featureCounts on the read-set BAMs (`-p --countReadPairs -B -C`):

- **One run per region set** (active HOR, CenSat, and CDR with `--CDR 1` or `--CHM13 1`), each over all samples at once.
- **Units are SAF meta-features.** Every piece of a unit is summed.
- **Boundaries:** a fragment that overlaps two units of the same set is credited to the one it overlaps most (`--largestOverlap`).
- **Overlapping sets:** a fragment in a CDR also counts for that chromosome's HOR.
- **Files:** the raw tables and summaries are `diff/<set>/featureCounts_<region set>.txt(.summary)`. The merged unit × sample matrix is `diff/<set>/counts.tsv`.

For every antibody and each condition compared with `REF_CONDITION`:

- `*_array.tsv`, `*_class.tsv`: DESeq2 results, plus an input check (`input_log2FC`).
- `*_heatmap.png`: log2FC for chromosome × satellite class (`*` marks FDR < `DIFF_ALPHA`).
- `*_forest.png`: log2FC with 95% CI for the active HOR array of each chromosome, one row per chromosome. All other units are in the tables and the class heatmap.
- `*_lfc_by_class.png`: two stacked boxplots per satellite class, one point per unit.
  - **Top:** enrichment over input in the reference condition, log2(ChIP CPM / input CPM) minus the sample's background offset from `qc/background_offsets.tsv`, so 0 = background.
  - **Bottom:** the DESeq2 log2FC.
  - Point colour is the DESeq2 call and point size the mean normalized count. A large log2FC on a small, weakly enriched HSat unit can be told apart from a change on a well-covered, enriched HOR array.
- `*_MA.png`: log2FC against mean normalized count, coloured by class group (Active HOR, CDR, Inactive HOR, HSat, Other satellite); filled points are significant. Units with fewer reads show a wider log2FC spread.
- The `*_array.tsv` and `*_class.tsv` tables also contain `log2_enrich_ref` and `log2_enrich_trt`, the per-unit enrichment in each condition.
- `*_class_interaction.{tsv,png,pdf}`: **redistribution between region classes**, a class × condition interaction.
  - **What it reports:** for every pair of class groups A and B (Active HOR, Inactive HOR, HSat, Other satellite; with the CDR set, CDR and "Active HOR (outside CDR)" instead of Active HOR), the log2 ratio of ratios = log2FC(A) − log2FC(B), with a 95% CI and BH-adjusted p-value.
  - **How:** a quasibinomial GLM on the per-sample split of fragments between A and B.
  - **Independent of normalization:** each sample's scale factor cancels in A/B, so the table is identical in `library/` and `spikein/`. It answers "where did the mark change more?" separately from "how much did it change globally?", which the spike-in answers.
  - **Reading it:** > 0 means the mark rises more, or drops less, in A than in B. For example, with a global K36me2 loss, "Active HOR vs HSat = +1" means HSat lost twice as much as the active HOR.
  - **Simulated test:** a 4× global loss, plus 2× extra in HSat and 2× less at the CDR, was recovered as HOR vs HSat +0.96, CDR vs HOR(outside) +0.94, and Inactive vs Active HOR −0.02.
  - † marks a HOR family shared between chromosomes.
  - ‡ marks units where the input differs between conditions.
- `*_size_factors.tsv`, `summary.tsv`.

DESeq2 statistics need at least 2 replicates per condition. With fewer, the log2FC is descriptive only.

## Normalization

Scale factors are computed once, in the `qc` step (`qc/scale_factors.tsv`). Every later step uses them:

```
cpm_factor   = 1e6 / human fragments (per read set)                                  always
raw_i        = 1 / ChIP_spike_i  ×  r_input / median(r_inputs),   r = Input_spike / Input_hs   with a spike-in
spike_factor = raw_i / geometric mean(raw over all ChIPs)
```

| `spike_type` | `ChIP_spike` | `Input_spike` |
|---|---|---|
| `s2` | S2 fragments of the ChIP | S2 fragments of its input |
| `kmetstat` | barcode reads of the antibody's target nucleosome | all barcode reads of its input |

With `kmetstat+s2` each type has its own median over the inputs. The `spike_type` column
says which one each ChIP used: `kmetstat`, or `s2` for an antibody without a target
nucleosome or one that fell back because a ChIP had fewer than `MIN_KMETSTAT_READS` target
barcode reads. With `kmetstat` alone there is no fallback: a low count only gives a warning.

A ChIP **without an input** (CUT&RUN) gets `raw_i = 1 / ChIP_spike_i`, without input
correction (`input_correction = no` in the QC table). It still goes into the geometric
mean with the other ChIPs. For such ChIPs the pipeline:

- makes `CPM.bw` and `spikein.bw`, but no `log2ratio.*` tracks;
- leaves them out of the centered log2 heatmap and the log2 boxplots, while the CPM and
  spike-in coverage heatmaps and the spike-in boxplots include them (with any IgG of the
  same assay next to them);
- runs DESeq2 and the interaction test as usual; the per-class figure shows only the
  log2 fold change (no enrichment panel), and `summary.tsv` says `spike-in (no input)`.

This is the standard CUT&RUN normalization: the spike-in reads are the only reference,
so it relies on the same amount of spike-in going into each sample. K-MetStat suits it
best, because the barcoded nucleosomes go in with the chromatin.

Without a spike-in (`--spikeIN none`), only `cpm_factor` exists. The bigWigs,
log2 tracks, plots and DESeq2 then all use depth normalization.

`spike_factor` scales each ChIP by its spike-in reads. It is corrected by the
input's spike-in fraction (fly fragments or barcode reads per human fragment),
which measures how much spike-in each sample really received. The correction
assumes the ChIP and its input come from the same chromatin and spike-in mix. The factors are rescaled so their geometric mean over all ChIPs is 1.
That only changes the overall scale, not the ratios between samples, so
`spikein.bw` values sit on the scale of raw coverage. (Before, it was "per million
spike-in reads", about 100× the CPM tracks.) Spike-in bigWigs remember the factor
they were made with (`<bw>.factor`) and are rebuilt automatically when it changes.
The same factor is used for:

- the spike-in bigWig;
- the spike-in log2 ratio track (input scaled by its CPM factor);
- the DESeq2 size factors (`1 / spike_factor`).

So all of these outputs agree with each other. Spike-in normalization keeps
global changes between conditions. Depth (CPM / readCount) normalization hides them.

DESeq2 normalizations (`DIFF_NORM`):

| `DIFF_NORM` | runs |
|---|---|
| `auto` (default) | `library` always, plus `spikein` with a spike-in when every ChIP has spike-in reads. If not, a warning gives the reason |
| `both` | `library` and `spikein`; stops if spike-in isn't possible |
| `library` / `spikein` | only that one |

Each normalization writes the same tables and figures to `diff/<set>/<norm>/`, so
the two can be compared side by side. A change seen with `library` but not with
`spikein` (or the other way round) is a sign of a global shift in the mark between
conditions.

The spike-in reads come from a sequential alignment. Each sample is first
aligned to human. Only the pairs that don't align concordantly to human are then
aligned to BDGP6. A read from sequence conserved between human and fly is
therefore never counted as both. `Input_hs` and `ChIP_dm` are counted the same
way: unique (MAPQ ≥ `MIN_MAPQ`), deduplicated fragments.

### K-MetStat spike-in (`--spikeIN kmetstat`)

The SNAP K-MetStat panel holds 16 nucleosomes (unmodified, and H3K4, H3K9,
H3K27, H3K36 and H4K20 me1/me2/me3), each with two DNA barcodes. In the
`preprocess` step every barcode in `KMETSTAT_BARCODES` is counted in the R1 and
R2 FASTQs as given, as in EpiCypher's grep method, and saved in
`qc/<name>.kmetstat.tsv` (mark, barcode, R1, R2, total). The counts are kept;
delete that file to recount a sample. In `--test` mode the subsampled FASTQs are
counted. The barcoded DNA is synthetic and doesn't align to CHM13.

- **ChIP:** the spike-in count is the reads of the antibody's target nucleosome
  only (both barcodes). Reads of the other nucleosomes come from off-target
  binding and would add noise. The target is the panel mark that matches the
  antibody name (`K9me3`, `H3K9me3` and `h3k9me3` all give `H3K9me3`), or the one
  set in `KMETSTAT_TARGETS`. The run log lists the target per antibody.
- **Input:** all barcode reads, because the input holds the whole panel. This
  gives the input correction.
- **Specificity:** `qc/kmetstat_specificity.tsv` gives, per ChIP, the reads of
  every nucleosome as % of the target's. EpiCypher considers an antibody
  specific when every off-target nucleosome stays below 20%.

A warning is printed when a ChIP has fewer than `MIN_KMETSTAT_READS` target
barcode reads.

## Domain calling (`--domains 1`)

The `domains` step calls broad domains with the separate **Domain_Calling** pipeline
(histoneHMM on phase-shifted 50 kb bins), run from `DOMAIN_PIPELINE`
(`/home/ec2-user/Programs/Pipelines/Domain_Calling_v1.0`). It is off by default and runs last:

```bash
bash $P/run_pipeline.sh --domains 1                              # full run + domains
bash $P/run_pipeline.sh --steps domains                          # only domains, on existing BAMs
DOMAIN_ANTIBODIES="K9me2 K27me2" bash $P/run_pipeline.sh --steps domains   # only these antibodies
```

Add the `--samplefile` of your run if it isn't `samples.tsv`. With `--dry-run` the groups
and their samples are listed.

**Sample files.** The step writes one Domain_Calling sample file per antibody, assay and
condition, `SampleFiles/DomainCalling/<antibody>_<assay>_<condition>.tsv`, and runs
Domain_Calling once for each, e.g. `K9me3_cutrun_control.tsv`:

```
bam                                  sample                replicate
<project>/bam/Ctrl_K9_1.all.bam      K9me3_cutrun_control  1
<project>/bam/Ctrl_K9_2.all.bam      K9me3_cutrun_control  2
```

They are rewritten from the sample sheet on every run, so edit the sample sheet, not these.
Inputs and IgG are left out (histoneHMM works on one sample at a time, without a control).

**Reads.** `<name>.all.bam` at MAPQ ≥ `DOMAIN_MIN_MAPQ` (0: every read). Domain_Calling's own
default of 10 removes most reads in centromeric repeats, which then look like they have no
domain. With 0, a domain inside an array shared by several chromosomes can't be assigned to
one of them with certainty. Duplicates are as in `all.bam`: dropped for `chip`, kept for
`cutrun` (Domain_Calling gets `--keep-dups`). chrY is left out when `DROP_CHRY=1`. With
`--CHM13 1` the `all` read set is used, not `kmer`.

**Outputs** (`DomainCalls/`):

| file | content |
|---|---|
| `FinalDomains/<name>.all.domains.bed` | domains of one sample |
| `FinalDomains/Consensus/<group>.consensus.bed` | regions in a domain in at least 2 replicates of the group (with one replicate: that replicate's domains) |
| `<name>.all/` | per-sample tables, posterior bedGraph for IGV, histoneHMM fits and logs |
| `domain_config.sh` | the settings used: Domain_Calling's `config.sh` plus the MAPQ and chromosome overrides |

| setting (`config.sh`) | default | |
|---|---|---|
| `DOMAINS` | 0 | 1 = always run the step; `--domains 0` or `1` overrides |
| `DOMAIN_PIPELINE` | `/home/ec2-user/Programs/Pipelines/Domain_Calling_v1.0` | folder with `run_domain_calling.sh` |
| `DOMAIN_MIN_MAPQ` | 0 | smallest MAPQ counted |
| `DOMAIN_ANTIBODIES` | empty (every ChIP) | antibodies to call, space-separated |

All other settings (bin size, `MIN_SUPPORT`, `CONSENSUS_MIN_REPS`, parallel jobs, conda envs)
are in Domain_Calling's own `config.sh`. After editing that file, rerun with
`--steps domains --force`.

Things to know:

- It is meant for **broad marks** (K9me2/3, K27me2/3, K36me2). K27ac peaks and CENP-A are
  too narrow for 50 kb bins; leave them out with `DOMAIN_ANTIBODIES`.
- No input, copy-number or spike-in correction: compare where domains are and how large
  they are between conditions, not how strong the mark is.
- Existing results are kept. A group is redone when one of its BAMs, `DOMAIN_MIN_MAPQ` or
  `DROP_CHRY` changed, and its consensus when its list of replicates changed.
- If a group fails, the others still run and the step ends with an error naming the failed
  ones (`logs/domains.<group>.log`). A replicate without any domain also counts as failed.

## Results per antibody (`by_antibody/`)

After the other steps, the `split` step puts the results of each antibody in a folder of
its own, with the same layout as the project folder. It runs at the end of every run, also
with `--steps` or `--from`, so it always matches the results. `--split 0` (or `SPLIT=0` in
`config.sh`) turns it off; `--steps split` runs only this step on a finished run.

```
by_antibody/
├── K9me3/
│   ├── samples.tsv        the samples in this folder: ChIPs, their inputs, IgG
│   ├── bam/  bigwig/  trimmed/  logs/       files of these samples
│   ├── qc/                per-sample QC files, plus qc_summary.tsv etc. cut to these samples
│   ├── figures/<set>/     heatmap_coverage_*_K9me3, boxplots/*_K9me3_*, tables cut
│   ├── diff/<set>/        K9me3_* DESeq2 results, counts.tsv and summary.tsv cut
│   ├── DomainCalls/  SampleFiles/DomainCalling/   with --domains 1
│   └── all_antibodies -> ../all_antibodies
└── all_antibodies/        files of several antibodies at once
```

Which samples belong to an antibody:

- its ChIPs;
- the inputs those ChIPs are paired with. An input used by two antibodies is in both folders;
- the IgG samples of the same assay (as in the coverage heatmaps).

How each file is placed:

- **Files of one sample or one antibody** (named after it: BAMs, bigWigs, per-sample QC and logs,
  `*_<antibody>*` figures, DESeq2 results and domain calls) are **symlinks** to the originals.
  They take no extra space, and the originals stay where the pipeline needs them to resume.
  The links are relative, so the project folder can be moved or copied as a whole.
- **Tables over several antibodies** are written as small real files cut to that antibody's
  samples: rows for `qc_summary.tsv`, `scale_factors.tsv`, `sample_meta.tsv`,
  `background_offsets.tsv`, `kmetstat_specificity.tsv` and `fingerprint_metrics.tsv`;
  columns for `counts.tsv`, `*_per_unit.tsv` and `summary_*.tab`; the antibody's rows of the
  DESeq2 `summary.tsv`.
- **Everything else** is linked into `by_antibody/all_antibodies/`: figures of all samples
  (fingerprint, correlation, PCA, the `log2ratio_centered` heatmap of all ChIPs), their
  matrices, `featureCounts_*.txt`, `regions/`, `reference/` and `pipeline.log`.

Things to know:

- The folder is rebuilt on every run, so don't put files of your own in it. The step stops if
  `by_antibody/` exists but wasn't made by it (it looks for `by_antibody/.made_by_split`).
- To hand over real files rather than links, copy with links followed:
  `cp -rL by_antibody/K9me3 /destination/` or `rsync -aL by_antibody/K9me3/ /destination/`.
- The folder name is `SPLIT_DIR` in `config.sh` (default `by_antibody`); it is made inside the
  output folder, so `--test` and `--subsample` runs get their own.

## BAM files (`bam/`)

| file | what it holds | used for |
|---|---|---|
| `<name>.dedup.bam` | Everything bowtie2 wrote for the human alignment, with duplicates **marked** (flag 1024, not removed): concordant pairs at any MAPQ on every contig (including chrY and chrM) and the unaligned pairs. **Deleted by default** once `all.bam` and the QC counts exist (`KEEP_DEDUP=0`) | the source the analysis BAM is cut from. Keep it (`KEEP_DEDUP=1`) to rebuild `all.bam` with other filters, or after changing a sample's assay, without re-aligning |
| `<name>.all.bam` | The **analysis BAM**: `<name>.dedup.bam` filtered to proper pairs (`-f 2`), without unmapped, secondary or QC-fail reads, and without duplicates for `chip` (`-F 1804`) but with them for `cutrun` (`-F 780`), on the kept human contigs only (chrY dropped). Every MAPQ is kept. `all.bam.assay` records which; when the assay in the sample sheet changes, `all.bam` is cut again from `dedup.bam` | every later step: bigWigs, plotFingerprint, featureCounts / DESeq2, and the human fragment count (MAPQ ≥ `MIN_MAPQ`) for the QC table and spike-in factors |
| `<name>.spikein.bam` | `--spikeIN s2` or `kmetstat+s2` only: the pairs that didn't align to human, aligned to BDGP6, duplicates marked (counted as for `all.bam`) | the fly fragment count for `spike_factor` |
| `<name>.kmer.bam` | `--CHM13 1` only: the pairs of `all.bam` where either mate contains a single-copy 51-mer | the positional `kmer` read set (its own bigWigs, figures, DESeq2) |

The analysis keeps every MAPQ because nearly every read inside an active HOR
array has MAPQ 0–1. bowtie2 places each multimapping read at one of its best
hits at random. How to read that:

- Totals per array or HOR family are meaningful.
- The shape of the signal inside an array is not, because random placement
  spreads reads evenly across it.

There is no MAPQ-filtered BAM. `fragments_unique` and `pct_unique` in the QC
table come from the MAPQ ≥ `MIN_MAPQ` count made on `all.bam` during `preprocess`.

A rerun doesn't need `dedup.bam`. While `all.bam` exists, the human alignment is
skipped. It is redone only with `--force`, when `all.bam` is missing too, or when
switching to `--spikeIN s2` (the spike-in alignment needs the pairs that didn't
align to human). The output
folders are still named after the read set (`bigwig/all/`, `figures/all/`,
`diff/all/`), so earlier runs stay in place.

The active HOR families shared between chromosomes are S1C1/5/19H1L (chr1, 5,
19), S2C13/21H1L (chr13, 21) and S2C14/22H1L (chr14, 22). Reads can't be
assigned reliably between those chromosomes; this is why plots mark them with †.

## CHM13 samples (`--CHM13 1`)

Use this when the cells are CHM13, the cell line the reference was built from.
Reads then match the reference exactly, which allows two extra analyses. Both
stay off by default (`--CHM13 0`, e.g. K562).

```bash
bash ChIP_T2T_pipeline/run_pipeline.sh --CHM13 1
```

### 1. Positional read set `kmer`

A read that contains a 51-mer occurring exactly once in CHM13 can only come from
that one place, even inside an active HOR array. (In K562 that guarantee doesn't
hold, because its arrays differ from CHM13.)

- **k-mer database** (`reference` step): `meryl count k=51` on the human index,
  then `meryl equal-to 1`. The result is stored at `KMER_DB`, built once and
  reused by later projects. It needs about `KMER_MEMORY` (64) GB of RAM.
  Canonical k-mers are used, so a k-mer whose reverse complement occurs elsewhere
  doesn't count as single-copy. The FASTA is taken from `CHM13_FASTA` or
  extracted from `HS_INDEX` with `bowtie2-inspect`.
- **Filter** (`preprocess` step): every read of `all.bam` is checked with
  `meryl-lookup -include`. A pair goes into `bam/<name>.kmer.bam` when either mate
  contains a single-copy k-mer; the other mate is anchored by the pair. Reads with
  a sequencing error in every single-copy k-mer they cover are dropped, which only
  makes the set more conservative.
- **Separate analysis:** `kmer` is a second read set. Every later step runs on it
  separately, into `bigwig/kmer/`, `figures/kmer/` and `diff/kmer/`. That covers
  the CPM, centered, readCount and spike-in bigWigs, the heatmaps, boxplots,
  featureCounts / DESeq2 and the forest plot. Its CPM factors use the k-mer
  fragment count. The spike-in factor is the same as for `all`, because it is
  per cell.
- **QC table:** gains `fragments_kmer` and `pct_kmer`, the share of fragments in
  `all.bam` that are positional.

How to read it: in `kmer`, the shape of the signal inside an array is real,
because no read is placed at random. Coverage is sparse wherever the array has no
single-copy k-mers, so compare it with the `all` results, which give the
array-level totals.

### 2. CDR

`CDR_BED` is added as a region set: CDR units, a CDR heatmap group, CDR boxplots,
the CDR panel in `*_hor_cdr_by_chrom.png` and CDR rows in DESeq2. The CDRs were
mapped in CHM13 cells, so they fit CHM13 data best. For other cells, `--CDR 1`
adds the same CDR analysis on its own (without the k-mer read set). Read it as
"the CHM13 CDR coordinates", not as that cell line's own CDRs.

Extra requirements: `meryl` and `meryl-lookup` (meryl ≥ 1.3) in `CONDA_ENV`,
which the pipeline checks at start-up.

## RPE1 genome (`--genome rpe1`)

```bash
bash ChIP_T2T_pipeline/run_pipeline.sh --genome rpe1 --samplefile samples_RPE.tsv
```

Aligns to the diploid T2T-RPE1 bowtie2 index
`/home/ec2-user/Genomes/T2T_RPE1/T2T_RPE1_whole_genome_diploid` (`HS_INDEX`), built from
the NCBI assemblies GCA_050656345.1 (haplotype 1) and GCA_050656315.1 (haplotype 2), so
every chromosome is there twice, as two GenBank contigs (`CM…1`).

**Haplotypes are merged per chromosome.** Where the two copies are identical, a read
aligns equally well to both. It gets MAPQ 0–1 and lands on one copy at random. So:

- BAMs, bigWigs and domains keep the haplotype contigs. The coordinates stay correct, and
  each copy carries about half of the signal in its identical regions.
- The reference step writes `reference/contig_chrom.tsv` (contig → chromosome). It takes
  the "chromosome N" from each contig's FASTA description, kept in the index
  (`CM…1 Homo sapiens isolate RPE-1 chromosome 1, …` → `chr1`). For other names:
  - `CONTIG_MAP` names your own two-column map file (contig, chromosome).
  - Otherwise `HAPLOTYPE_SUFFIX` is cut off the name (`chr1_MATERNAL` → `chr1`).
- In the regions step both copies form **one unit**, e.g. `chr1|active_hor(S1C1/5/19H1L)`,
  with the pieces of both haplotypes. Tables, boxplots and DESeq2 therefore have one row per
  chromosome, as with CHM13. The deepTools heatmaps draw both copies, next to each other.
- The input spike-in ratio counts all human fragments, not those with MAPQ ≥ `MIN_MAPQ`.
  On a diploid genome most fragments in identical regions have MAPQ 0–1.
  `fragments_unique` / `pct_unique` in the QC table are therefore much lower than on CHM13,
  and say little.
- Domain calling uses the contigs of chr1–22 and X (both copies).

**Annotations: active HOR only, no CenSat.** No CenSat annotation exists for RPE1v1.1, so
with `--genome rpe1` the regions are the active HOR array of each chromosome (both copies),
e.g. `chr1|active_hor(S1C1/5/19H1L)`. There are no inactive HOR, HSat, bSat or other
satellite units, and the heatmaps have only the Active HOR group. `CENSAT_BED` is not used.
With `--genome chm13` nothing changes.

`HOR_BED` for RPE1 is made once with the script in this pipeline:

```bash
bash ChIP_T2T_pipeline/scripts/make_rpe1_hor_bed.sh   # -> /home/ec2-user/Genomes/T2T_RPE1/RPE1v1.1_active_HOR.CM.bed
```

The script works in three steps:

1. It downloads the authors' live-HOR annotation (HumAS-HMMER, both haplotypes), from
   [GiuntaLab/RPE1](https://github.com/GiuntaLab/RPE1),
   `RPE1v1.1_FunctionalGenomics/Figure_2/data/stv_processed_with_mer_colors.tsv`.
2. It renames the contigs from the study names (`chr1_hap1`) to the GenBank accessions of
   the index (`CM116096.1`). The renaming uses the UCSC alias tables of GCA_050656345.1
   (hap1) and GCA_050656315.1 (hap2).
3. It merges HOR monomers less than 50 kb apart into arrays: 62 intervals on 46 contigs.
   Column 4 holds the HOR family, i.e. the family covering the most bp of that array.

In other `HOR_BED` files, column 4 is optional. Without it, the unit is named
`active_hor` with no family.

**Not for RPE1:** `--CHM13 1` (stops with an error). `--CDR 1` only works with an RPE1
`CDR_BED`.

**One output folder holds one genome.** The reference step writes `reference/genome.txt`.
The pipeline refuses to run another genome in that folder, so CHM13 and RPE1 BAMs never
mix. Folders from before this option count as `chm13`.

## Requirements

| env | tools |
|---|---|
| (path) | featureCounts (subread ≥ 2.0.2) at `$FEATURECOUNTS`, default `/home/ec2-user/Programs/subread-2.0.3-Linux-x86_64/bin/featureCounts` |
| `CONDA_ENV` | bowtie2 (+ bowtie2-inspect), samtools (≥ 1.12), seqtk (for `--test`), meryl + meryl-lookup (for `--CHM13 1`), deepTools (bamCoverage, bamCompare, multiBigwigSummary, computeMatrix, plotHeatmap, plotProfile, plotFingerprint, plotCorrelation, plotPCA) |
| `R_ENV` (default `r_env`) | R with ggplot2 and DESeq2. Every R script (QC figure, boxplots, DESeq2) runs here. The pipeline checks this env at start-up |
| (path) | cutadapt at `$CUTADAPT` |
| (path) | with `--domains 1`: Domain_Calling at `$DOMAIN_PIPELINE`; its own config names its envs (samtools and python3; R with histoneHMM) |

## Changelog

### v1.3

- New step `split`, the last step of every run: the results of each antibody (BAMs, bigWigs,
  QC, figures, DESeq2, domains) are linked into `by_antibody/<antibody>/`, with the tables of
  several antibodies cut to its samples and the shared figures in `by_antibody/all_antibodies/`.
  See [Results per antibody](#results-per-antibody-by_antibody). New option `--split 0|1` and
  settings `SPLIT` and `SPLIT_DIR`.
- New option `--genome chm13|rpe1` (setting `GENOME`, default `chm13`): align to the diploid
  T2T-RPE1 genome instead of CHM13. The two haplotype copies of each chromosome are merged
  into one unit in the regions, so tables, boxplots and DESeq2 have one row per chromosome.
  RPE1 has no CenSat, so its regions are the active HOR arrays only; its `HOR_BED` is made with
  `scripts/make_rpe1_hor_bed.sh`. One output folder holds one genome. See
  [RPE1 genome](#rpe1-genome---genome-rpe1). CHM13 runs are unchanged.
- README: the bigWig table now says what 0 means in each track and what to use it for, with a
  caution about `log2ratio.spikein`. No change to the tracks.

### v1.2

- New step `domains` (`--domains 1`, `--steps domains` or `DOMAINS=1`; off by default):
  broad domains with the Domain_Calling pipeline (`DOMAIN_PIPELINE`), run on `all.bam`. One
  sample file per antibody, assay and condition is written to `SampleFiles/DomainCalling/`;
  results are in `DomainCalls/`.
- New settings `DOMAINS`, `DOMAIN_PIPELINE`, `DOMAIN_MIN_MAPQ` (0, so centromeric repeats are
  included) and `DOMAIN_ANTIBODIES`.
- **HSat4 and HSat5 are now their own classes** (`hsat4`, `hsat5`). Before, they were counted in
  the mixed `censat` class, because CenSat v2.1 names them `censat_<chr>_<n>(HSat4)`. They are
  kept at any size (new setting `KEEP_CLASSES`) and belong to the HSat group, so the `censat`
  units and the "HSat" and "Other satellite" groups change slightly. Regions from earlier
  versions are rebuilt automatically; run `--from regions` to update plots and DESeq2.
- Fixed: the `domains` step stopped with `DOMAIN_MEMBERS[$g]: unbound variable` on bash 4.2
  (Amazon Linux 2). Copies of v1.2 from before this fix need a `git pull`.

### v1.1

- `--samplefile FILE`: sample sheet at a given path (relative to the project folder).
- `--subsample X` (e.g. `50M`): about X read pairs per sample, the same fraction of R1
  and R2 with `seqtk` (seed `TEST_SEED`), one sample at a time; the subsampled FASTQs are
  deleted after trimming. Output in `<OUTDIR>/subsample_<X>`. Not with `--test`.
- New sample-sheet column `assay` (`chip` default, `cutrun`): bowtie2 now uses
  `--dovetail` for every sample, and duplicates are marked rather than removed during
  alignment; `all.bam` and the human / S2 counts drop them for `chip` and keep them for
  `cutrun`. One assay per antibody.
- New columns `input_fastq_1` / `input_fastq_2`: the input FASTQs given on each ChIP row;
  a shared input is processed once. `-` = no input. Input rows still work.
- ChIPs without an input (CUT&RUN): spike factor `1 / spike-in` without input correction,
  no log2(ChIP/input) tracks, no enrichment panel in DESeq2; CPM and spike-in coverage,
  DESeq2 and the interaction test as before.
- IgG samples (`antibody` IgG) as their own role: aligned, in QC, fingerprint, PCA and
  the coverage heatmaps of their assay; never used as an input.
- New column `spikein` (`none`, `s2`, `kmetstat`, `kmetstat+s2`): the spike-in per
  sample, one per antibody; `--spikeIN` fills the empty cells. S2 alignment and barcode
  counting only for the samples that use them; antibodies without a spike-in stay on
  CPM / library size.
- `kmetstat+s2`: an antibody uses K-MetStat only if every one of its ChIPs has at least
  `MIN_KMETSTAT_READS` target barcode reads; otherwise the whole antibody falls back to
  S2 (warning in the log). Both spike-ins are still reported in the QC table.
- QC table gains `assay`, `spikein` and `input_correction`; `qc/sample_meta.tsv` gains
  `assay` and `spikein`.
- **Upgrading:** alignments from v1.0 lack `--dovetail` and have the duplicates removed.
  ChIP samples keep working (a warning says so); `cutrun` samples stop with a message to
  delete `bam/<name>.*` and rerun `preprocess`.

### v1.0

- First release: preprocessing, QC, bigWigs, CenSat / active HOR / CDR regions,
  plots and DESeq2 per centromere unit; optional S2 spike-in; `--CHM13 1`
  single-copy k-mer read set.
- K-MetStat spike-in (`--spikeIN kmetstat`, `kmetstat+s2`): barcodes counted in the
  FASTQs, ChIPs normalized with their antibody's target nucleosome, inputs with all
  barcodes (input correction), specificity table `qc/kmetstat_specificity.tsv`.
  `kmetstat+s2` uses S2 for antibodies without a target nucleosome (e.g. CENP-A).
  New QC columns: `kmetstat_reads`, `kmetstat_target_reads`, `pct_kmetstat`,
  `spike_type`; `qc/scale_factors.tsv` gains `spike_type`.
