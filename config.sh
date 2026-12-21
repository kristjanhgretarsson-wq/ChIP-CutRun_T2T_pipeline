# =============================================================================
# config.sh - settings for run_pipeline.sh
#
# Sourced by bash: KEY="value", no spaces around "=". Relative paths are
# resolved from the project folder, i.e. the folder the pipeline is run from:
#   <project>/samples.tsv, <project>/FastqFiles/, outputs in <project>/
# Any setting can also be overridden from the environment, e.g.
#   THREADS=8 bash /path/to/ChIP_T2T_pipeline/run_pipeline.sh
# =============================================================================

# ---- Inputs & output --------------------------------------------------------
SAMPLE_SHEET="${SAMPLE_SHEET:-samples.tsv}"   # fastq_1 / fastq_2 = file names in FASTQ_DIR; --samplefile overrides
FASTQ_DIR="${FASTQ_DIR:-FastqFiles}"          # every FASTQ lives here
OUTDIR="${OUTDIR:-.}"                         # "." = output folders next to FastqFiles/
THREADS="${THREADS:-$(nproc 2>/dev/null || echo 4)}"
FORCE="${FORCE:-0}"                       # 1 = redo the selected steps even if outputs exist

# ---- Conda ------------------------------------------------------------------
CONDA_BASE="${CONDA_BASE:-$HOME/miniconda3}"
CONDA_ENV="${CONDA_ENV:-BioChannelKristjan}"   # bowtie2, samtools, deepTools
R_ENV="${R_ENV:-r_env}"                        # every R script runs here: R + ggplot2 + DESeq2
CUTADAPT="${CUTADAPT:-$HOME/miniconda3/envs/cutadapt/bin/cutadapt}"
FEATURECOUNTS="${FEATURECOUNTS:-/home/ec2-user/Programs/subread-2.0.3-Linux-x86_64/bin/featureCounts}"

# ---- Conditions -------------------------------------------------------------
# Every other condition in the sample sheet (T1, T2, ...) is compared to this one.
REF_CONDITION="${REF_CONDITION:-control}"

# ---- Test mode (run_pipeline.sh --test) -------------------------------------
# Subsamples every FASTQ pair with seqtk and writes to "<OUTDIR>_test".
TEST_READS="${TEST_READS:-100000}"        # read pairs kept per sample
TEST_SEED=11                              # seqtk seed (--test, --subsample); same for R1 and R2 keeps mates paired

# ---- Genome and reference (premade bowtie2 indexes) --------------------------
# chm13 (default): T2T-CHM13v2.0, haploid.
# rpe1: T2T-RPE1, diploid - a maternal and a paternal copy of every chromosome. Reads in
#   regions where both copies are identical align equally well to both (MAPQ 0-1, one copy
#   at random), so the two copies are merged per chromosome: every CenSat / HOR unit is
#   "chr1|..." with the pieces of both haplotypes in it (tables, boxplots, DESeq2).
#   BAMs, bigWigs and domains keep the haplotype contigs.
# Each genome sets its own defaults for the index and the annotation BEDs; any of them can
# still be set in the environment. The command-line option --genome chm13|rpe1 overrides this.
# One output folder holds one genome: the pipeline refuses to mix them.
GENOME="${GENOME:-chm13}"; GENOME="${GENOME,,}"
case "$GENOME" in
    rpe1)
        HS_INDEX="${HS_INDEX:-/home/ec2-user/Genomes/T2T_RPE1/T2T_RPE1_whole_genome_diploid}"
        # Annotations on RPE1 coordinates, with the chromosome names of HS_INDEX (no defaults yet)
        # HOR_BED: active HOR arrays (required); column 4 = HOR family, e.g. S1C1/5/19H1L.
        # Make it once with: bash ChIP_T2T_pipeline/scripts/make_rpe1_hor_bed.sh
        HOR_BED="${HOR_BED:-/home/ec2-user/Genomes/T2T_RPE1/RPE1v1.1_active_HOR.CM.bed}"
        # No CenSat for rpe1 (none exists for RPE1v1.1): the regions are the active HOR arrays
        # only (no inactive HOR, HSat, bSat, ...), with the HOR family from column 4 of HOR_BED
        CENSAT_BED=""; CENSAT_URL=""
        CDR_BED="${CDR_BED:-}"            # only with --CDR 1
        KMER_DB="${KMER_DB:-}"            # --CHM13 1 is for CHM13 cells on chm13 only
        # Built from the NCBI assemblies GCA_050656345.1 (hap1) + GCA_050656315.1 (hap2), so
        # the contigs are GenBank accessions ("CM...1 Homo sapiens isolate RPE-1 chromosome 1,
        # ..."). The two copies are merged by the "chromosome <N>" of each contig's FASTA
        # description (reference/contig_chrom.tsv: contig -> chr<N>), written by the reference step.
        DIPLOID=1
        # Optional: your own contig -> chromosome map instead (two columns, tab or space:
        # CM...1  chr1), e.g. the MAP_FILE of an earlier RPE1 alignment script
        CONTIG_MAP="${CONTIG_MAP:-}"
        # Contigs without such a description: cut this suffix (regex) off the name instead,
        # e.g. chr1_MATERNAL / chr1_PATERNAL -> chr1. Contigs matching neither stay as they are.
        HAPLOTYPE_SUFFIX="${HAPLOTYPE_SUFFIX-_(MATERNAL|PATERNAL|maternal|paternal|MAT|PAT|mat|pat|hap[12]|haplotype[12]|h[12])}"
        ;;
    *)  # chm13 (other names are refused by run_pipeline.sh)
        HS_INDEX="${HS_INDEX:-/home/ec2-user/Genomes/HumanT2Tv2_bowtie2/chm13v2.0/chm13v2.0}"
        HOR_BED="${HOR_BED:-/home/ec2-user/data/BedFiles_T2T/T2T_HOR.bed}"
        CENSAT_BED="${CENSAT_BED:-/home/ec2-user/data/BedFiles_T2T/chm13v2.0_censat_v2.1.bed}"
        CENSAT_URL="${CENSAT_URL:-https://s3-us-west-2.amazonaws.com/human-pangenomics/T2T/CHM13/assemblies/annotation/chm13v2.0_censat_v2.1.bed}"
        CDR_BED="${CDR_BED:-/home/ec2-user/data/BedFiles_T2T/T2T_CDR_Modified.bed}"
        KMER_DB="${KMER_DB:-/home/ec2-user/Genomes/HumanT2Tv2_bowtie2/chm13v2.0/chm13v2.0.k51.single.meryl}"
        DIPLOID=0
        HAPLOTYPE_SUFFIX="${HAPLOTYPE_SUFFIX-}"
        ;;
esac
DROP_CHRY="${DROP_CHRY:-1}"               # 1 = leave chrY out of all read sets (K562 is female)

# ---- Spike-in ---------------------------------------------------------------
# none (default): depth normalization only.  s2: Drosophila S2 spike-in - pairs
# that do not align concordantly to human are aligned to DM_INDEX.
# kmetstat: EpiCypher SNAP K-MetStat panel (barcoded nucleosomes) - the barcodes are
# counted in the FASTQs; a ChIP is normalized with the reads of its antibody's target
# nucleosome, an input with all barcode reads.
# kmetstat+s2: K-MetStat for antibodies with a target nucleosome, S2 for the others
# (e.g. CENP-A, which is not in the panel).
# The command-line option --spikeIN none|s2|kmetstat|kmetstat+s2 overrides this.
SPIKEIN="${SPIKEIN:-none}"
DM_INDEX="${DM_INDEX:-/home/ec2-user/Genomes/BDGP6/BDGP6}"           # used with s2
MIN_SPIKE_READS=50000                     # warn below this many unique spike-in fragments

# K-MetStat panel as mark:barcode, two barcodes (A, B) per nucleosome. Each barcode is
# counted in R1 and R2 as given (EpiCypher's grep method). Check the list against the
# barcode sheet of your panel lot.
KMETSTAT_BARCODES="
Unmodified:TTCGCGCGTAACGACGTACCGT Unmodified:CGCGATACGACCGCGTTACGCG
H3K4me1:CGACGTTAACGCGTTTCGTACG    H3K4me1:CGCGACTATCGCGCGTAACGCG
H3K4me2:CCGTACGTCGTGTCGAACGACG    H3K4me2:CGATACGCGTTGGTACGCGTAA
H3K4me3:TAGTTCGCGACACCGTTCGTCG    H3K4me3:TCGACGCGTAAACGGTACGTCG
H3K9me1:TTATCGCGTCGCGACGGACGTA    H3K9me1:CGATCGTACGATAGCGTACCGA
H3K9me2:CGCATATCGCGTCGTACGACCG    H3K9me2:ACGTTCGACCGCGGTCGTACGA
H3K9me3:ACGATTCGACGATCGTCGACGA    H3K9me3:CGATAGTCGCGTCGCACGATCG
H3K27me1:CGCCGATTACGTGTCGCGCGTA   H3K27me1:ATCGTACCGCGCGTATCGGTCG
H3K27me2:CGTTCGAACGTTCGTCGACGAT   H3K27me2:TCGCGATTACGATGTCGCGCGA
H3K27me3:ACGCGAATCGTCGACGCGTATA   H3K27me3:CGCGATATCACTCGACGCGATA
H3K36me1:CGCGAAATTCGTATACGCGTCG   H3K36me1:CGCGATCGGTATCGGTACGCGC
H3K36me2:GTGATATCGCGTTAACGTCGCG   H3K36me2:TATCGCGCGAAACGACCGTTCG
H3K36me3:CCGCGCGTAATGCGCGACGTTA   H3K36me3:CCGCGATACGACTCGTTCGTCG
H4K20me1:GTCGCGAACTATCGTCGATTCG   H4K20me1:CCGCGCGTATAGTCCGAGCGTA
H4K20me2:CGATACGCCGATCGATCGTCGG   H4K20me2:CCGCGCGATAAGACGCGTAACG
H4K20me3:CGATTCGACGGTCGCGACCGTA   H4K20me3:TTTCGACGCGTCGATTCGGCGA
"
# Target nucleosome per antibody, as antibody=mark, for sample-sheet antibody names that
# are not a panel mark. Names such as K9me3, H3K9me3 or h3k36me2 are matched on their own.
KMETSTAT_TARGETS=""                       # e.g. "K9-ab1=H3K9me3 NSD2ab=H3K36me2"
MIN_KMETSTAT_READS=1000                   # warn below this many target barcode reads in a ChIP;
                                          # kmetstat+s2: below it in any ChIP of an antibody,
                                          # that whole antibody uses S2 instead

# ---- CHM13 samples (--CHM13 1) ------------------------------------------------
# 0 (default): cells are not CHM13 (e.g. K562). 1: cells are CHM13, so reads match
# the reference exactly and a read containing a 51-mer that occurs once in CHM13 is
# placed correctly. Adds the "kmer" read set (bam/<name>.kmer.bam: pairs where either
# mate contains such a k-mer) with its own bigWigs, figures and DESeq2, and the CDR.
# The command-line option --CHM13 0|1 overrides this.
CHM13="${CHM13:-0}"
KMER_K=51
# meryl database of single-copy canonical k-mers in the human index; built once if
# missing (needs ~KMER_MEMORY GB RAM and some disk), then shared between projects.
# KMER_DB: set per genome at the top (Genome and reference)
KMER_MEMORY="${KMER_MEMORY:-64}"
CHM13_FASTA="${CHM13_FASTA:-}"            # FASTA of HS_INDEX; empty = extract with bowtie2-inspect

# ---- Region annotations -------------------------------------------------------
# BED files need chrom, start, end in columns 1-3 (chromosome names as in HS_INDEX).
# The paths are set per genome at the top (Genome and reference):
#   HOR_BED     active HOR arrays
#   CDR_BED     CDRs: used with --CHM13 1 or --CDR 1 (defined from CHM13 methylation;
#               elsewhere in other cells)
#   CENSAT_BED  CenSat: every other satellite class (inactive HOR, HSat1-5, bSat, ...) and
#               the HOR family names; downloaded from CENSAT_URL if missing. Not used with
#               --genome rpe1: active HOR only, with the HOR family from column 4 of HOR_BED
# 1 = include the CDR in regions, plots and DESeq2 even for non-CHM13 cells (--CDR 0|1 overrides)
CDR="${CDR:-0}"

# ---- Trimming (cutadapt) ----------------------------------------------------
ADAPTER_R1="AGATCGGAAGAGC"                # TruSeq; Nextera/Tn5: CTGTCTCTTATACACATCT
ADAPTER_R2="AGATCGGAAGAGC"
TWO_COLOR="${TWO_COLOR:-1}"               # 1 = NextSeq/NovaSeq poly-G aware trimming
MIN_LEN=36

# ---- Alignment & filtering --------------------------------------------------
MAX_FRAG=1000                             # bowtie2 -X
MIN_MAPQ=20                               # only for counts: spike-in factors, % unique in QC
SAM_EXCLUDE=1804                          # unmapped, mate unmapped, secondary, QC-fail, duplicate
                                          # (duplicate, 1024, is not excluded for cutrun samples)
# All analysis uses <name>.all.bam: every proper pair at any MAPQ, so reads inside
# active HOR arrays (MAPQ 0-1) are kept, each at one best hit chosen at random.
# <name>.dedup.bam (full alignment incl. chrY/chrM/unaligned, duplicates marked) is only needed to cut
# all.bam: 0 = delete it once all.bam and the QC counts exist (saves the most disk),
# 1 = keep it, e.g. to rebuild all.bam with other filters or another assay without re-aligning.
KEEP_DEDUP="${KEEP_DEDUP:-0}"

# ---- bigWigs ----------------------------------------------------------------
BIN_SIZE="${BIN_SIZE:-1000}"
# Background-centered log2 track (log2ratio.centered, used by heatmaps and boxplots):
# the ChIP is scaled to the input on background regions, so 0 = background.
#   ses  : deepTools SES (Diaz et al. 2012, Stat Appl Genet Mol Biol 11(3)), sampling
#          SES_SAMPLES regions of SES_SAMPLE_LENGTH bp (larger than the deepTools default
#          of 100000 x 1 kb so low-depth libraries work); falls back to ncis if it fails
#   ncis : NCIS-style (Liang & Keles 2012, BMC Bioinformatics 13:199), see below
BG_METHOD="${BG_METHOD:-ses}"
SES_SAMPLE_LENGTH=10000
SES_SAMPLES=100000
# NCIS-style background (always computed; offsets in qc/background_offsets.tsv, used for
# the DESeq2 enrichment panel and as the SES fallback):
# 0 = log2(ChIP CPM / input CPM) summed over the BG_QUANTILE lowest-ChIP-CPM windows of
# BG_WINDOW bp, among windows whose input CPM is >= BG_MIN_INPUT_FRAC x the median (mappable).
# Windows are chosen on half the bins and measured on the other half (no selection bias).
BG_WINDOW=50000
BG_QUANTILE=0.2
BG_MIN_INPUT_FRAC=0.5
BG_SKIP_CHROMS="chrM chrY"

# ---- Regions ----------------------------------------------------------------
EXCLUDE_CLASSES="${EXCLUDE_CLASSES:-ct}"  # CenSat classes to skip (ct = centromeric transition)
MIN_ARRAY_BP=10000                        # smallest CenSat unit kept for boxplots / DESeq2
# CenSat classes that are kept however small: every unit in tables, boxplots and DESeq2, and
# pieces >= MIN_ARRAY_BP in heatmaps. HSat4/5 arrays are short (HSat5: 1-7 kb each).
KEEP_CLASSES="${KEEP_CLASSES-hsat4 hsat5}"
HEATMAP_MIN_BP=50000                      # smallest CenSat piece drawn in heatmaps (HOR/CDR: all)

# ---- Figures ----------------------------------------------------------------
HEATMAP_BODY=1000000                      # scaled array length in deepTools heatmaps (bp)
HEATMAP_FLANK=500000                      # flank shown on each side (bp)
HEATMAP_BIN=10000
HEATMAP_ZLIM=2                            # colour range for log2 ChIP/input heatmaps (+-)

# ---- Differential analysis (DESeq2 per CenSat unit) --------------------------
# auto: library always, plus spikein with --spikeIN s2 (each in diff/<set>/<norm>/, same
#       analysis and figures) | both | library | spikein
DIFF_NORM="${DIFF_NORM:-auto}"
DIFF_ALPHA=0.05

# ---- Domain calling (step domains, off by default) ----------------------------
# 1 = run the Domain_Calling pipeline (histoneHMM) as the last step; --domains 0|1 overrides.
DOMAINS="${DOMAINS:-0}"
DOMAIN_PIPELINE="${DOMAIN_PIPELINE:-/home/ec2-user/Programs/Pipelines/Domain_Calling_v1.0}"
# Reads of all.bam with at least this MAPQ. 0 = all, so centromeric repeats (active HOR:
# MAPQ 0-1) can be in domains; 10 = Domain_Calling's own default, which empties them.
DOMAIN_MIN_MAPQ="${DOMAIN_MIN_MAPQ:-0}"
# Antibodies to call domains for, space-separated sample-sheet names; empty = every ChIP.
# Meant for broad marks, so leave out e.g. K27ac or CENP-A: "K9me2 K27me2"
DOMAIN_ANTIBODIES="${DOMAIN_ANTIBODIES:-}"
# Every other setting (bins, posterior, consensus, jobs, conda envs): $DOMAIN_PIPELINE/config.sh

# ---- Results per antibody (step split, last step of every run) -----------------
# 1 = after every run, link each antibody's files into SPLIT_DIR/<antibody>/ (bam, bigwig,
# qc, figures, diff, DomainCalls, ...), cut the shared tables to its samples, and put the
# files of several antibodies in SPLIT_DIR/all_antibodies/. --split 0|1 overrides.
SPLIT="${SPLIT:-1}"
SPLIT_DIR="${SPLIT_DIR:-by_antibody}"   # inside the output folder; rebuilt on every run
