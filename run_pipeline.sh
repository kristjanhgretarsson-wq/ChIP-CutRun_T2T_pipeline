#!/usr/bin/env bash
# =============================================================================
# run_pipeline.sh - K562 ChIP-seq on T2T-CHM13v2.0 (or diploid T2T-RPE1), centromere-aware
#
#   reference   checks the premade bowtie2 indexes (CHM13v2.0 or RPE1, BDGP6) and region BEDs
#   preprocess  [seqtk] -> cutadapt -> bowtie2 -> markdup -> analysis BAM (all MAPQ), spike-in
#   qc          QC table, scale factors, QC figure
#   bigwig      CPM, spike-in and log2(ChIP/input) bigWigs
#   regions     CenSat units and heatmap region groups
#   plots       fingerprint, correlation/PCA, deepTools heatmaps, boxplots
#   diff        DESeq2 per CenSat unit, heatmap + forest plots
#   domains     broad domains per antibody, assay and condition (Domain_Calling); only with
#               --domains 1 or when named in --steps / --from
#   split       links the results of each antibody into by_antibody/<antibody>/ (always
#               last, after any steps; --split 0 turns it off)
#
# Usage:
#   cd <project>            # the folder that holds samples.tsv and FastqFiles/
#   bash /path/to/ChIP_T2T_pipeline/run_pipeline.sh [-c config.sh] [--samplefile FILE]
#        [--genome chm13|rpe1] [--spikeIN none|s2|kmetstat|kmetstat+s2] [--CHM13 0|1] [--CDR 0|1]
#        [--domains 0|1] [--split 0|1] [--steps qc,bigwig] [--from bigwig] [--force] [--test | --subsample X]
#
#   Project layout (everything is relative to the folder the pipeline is run from):
#     samples.tsv         fastq_1 / fastq_2 hold file names only (columns: see README)
#     FastqFiles/         all FASTQ files (FASTQ_DIR)
#     trimmed/ bam/ bigwig/ qc/ figures/ regions/ diff/ logs/ ...   created here
#
#   -c, --config FILE   config file (default: config.sh next to this script)
#   --samplefile FILE   sample sheet to use (a relative path starts in the project
#                       folder); default SAMPLE_SHEET, looked for in the project folder,
#                       next to the config, then in the pipeline folder
#   --genome NAME       chm13 (default): T2T-CHM13v2.0. rpe1: diploid T2T-RPE1
#                       (HS_INDEX, HOR_BED, CENSAT_BED per genome in config.sh); the two
#                       haplotype copies of each chromosome are merged into one unit.
#                       One output folder holds one genome.
#   --spikeIN TYPE      none (default): depth (CPM / readCount) normalization only
#                       s2: Drosophila S2 spike-in - reads not aligning to human are
#                       aligned to DM_INDEX and spike-in normalization is added
#                       kmetstat: EpiCypher K-MetStat barcoded nucleosomes, counted in
#                       the FASTQs; ChIPs use their antibody's target nucleosome
#                       kmetstat+s2: K-MetStat where the antibody has a target, else S2
#   --CHM13 0|1         0 (default): cells are not CHM13 (e.g. K562); array-level analysis
#                       1: cells are CHM13, the reference itself. Adds a second read set,
#                       "kmer" (pairs with a single-copy 51-mer, i.e. placed uniquely), with
#                       its own bigWigs, figures and DESeq2, and adds the CDR (CDR_BED)
#                       to the regions, heatmaps and boxplots
#   --CDR 0|1           1: include the CDR (CDR_BED) in regions, plots and DESeq2 even
#                       without --CHM13 1 (default 0; --CHM13 1 always includes it)
#   --domains 0|1       1: also run the domains step, last (default 0): writes
#                       SampleFiles/DomainCalling/<antibody>_<assay>_<condition>.tsv and
#                       calls DOMAIN_PIPELINE on each; results in DomainCalls/
#   --split 0|1         1 (default): after the steps, link each antibody's files (BAMs,
#                       bigWigs, QC, figures, DESeq2, domains) into SPLIT_DIR/<antibody>/,
#                       with tables cut to its samples; shared files in all_antibodies/
#   --steps LIST        comma-separated steps to run (default: all but domains, in order;
#                       split is added unless --split 0)
#   --from STEP         run STEP and every step after it
#   --force             redo the selected steps even if their outputs exist
#   --test              subsample every FASTQ pair to TEST_READS (seqtk) and write
#                       everything to <OUTDIR>/test_run - a quick end-to-end check
#   --subsample X       analyse about X read pairs per sample (e.g. 50000000 or 50M):
#                       one sample at a time, the fraction X / its pairs is kept
#                       (seqtk sample -s TEST_SEED, R1 and R2 alike) and the subsampled
#                       FASTQs are deleted once trimmed. Output in <OUTDIR>/subsample_<X>,
#                       which is not cleared, so a rerun continues. Not with --test.
#   --dry-run           print the design (samples, inputs, conditions), check that
#                       the FASTQs exist, and stop
# =============================================================================
set -euo pipefail

PIPELINE_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
PROJECT_DIR="$(pwd)"               # where the pipeline is run: samples.tsv, FastqFiles/, outputs
ALL_STEPS=(reference preprocess qc bigwig regions plots diff domains split)

usage() { sed -n '3,67p' "${BASH_SOURCE[0]}" | sed 's/^# \{0,1\}//'; exit "${1:-0}"; }

CONFIG="$PIPELINE_DIR/config.sh"; STEPS=""; FROM=""; FORCE_ARG=0; DRY=0; TEST=0; SPIKE_ARG=""; CHM13_ARG=""; CDR_ARG=""
SAMPLEFILE_ARG=""; SUBSAMPLE_ARG=""; DOMAINS_ARG=""; SPLIT_ARG=""; GENOME_ARG=""
while (( $# )); do
    case "$1" in
        -c|--config) CONFIG="$2"; shift ;;
        --samplefile|--sampleFile) SAMPLEFILE_ARG="$2"; shift ;;
        --subsample) SUBSAMPLE_ARG="$2"; shift ;;
        --genome)    GENOME_ARG="$2"; shift ;;
        --spikeIN|--spikein) SPIKE_ARG="$2"; shift ;;
        --CHM13|--chm13) CHM13_ARG="$2"; shift ;;
        --CDR|--cdr) CDR_ARG="$2"; shift ;;
        --domains)   DOMAINS_ARG="$2"; shift ;;
        --split)     SPLIT_ARG="$2"; shift ;;
        --steps)     STEPS="$2"; shift ;;
        --from)      FROM="$2"; shift ;;
        --force)     FORCE_ARG=1 ;;
        --test)      TEST=1 ;;
        --dry-run)   DRY=1 ;;
        -h|--help)   usage 0 ;;
        *)           echo "unknown argument: $1" >&2; usage 1 ;;
    esac
    shift
done

[[ -f "$CONFIG" ]] || { echo "config not found: $CONFIG" >&2; exit 1; }
CONFIG="$(cd "$(dirname "$CONFIG")" && pwd)/$(basename "$CONFIG")"
# --genome beats GENOME in the config; set before the config, which picks its defaults by it
[[ -n "$GENOME_ARG" ]] && GENOME="$GENOME_ARG"
# shellcheck disable=SC1090
source <(tr -d '\r' < "$CONFIG")
GENOME="${GENOME:-chm13}"; GENOME="${GENOME,,}"
case "$GENOME" in
    chm13|rpe1) ;;
    *) echo "unknown --genome '$GENOME' (use chm13 or rpe1)" >&2; exit 1 ;;
esac
DIPLOID="${DIPLOID:-0}"; HAPLOTYPE_SUFFIX="${HAPLOTYPE_SUFFIX-}"   # configs from before --genome
cd "$PROJECT_DIR"                  # relative paths (sheet, FastqFiles, outputs) start here
(( FORCE_ARG )) && FORCE=1
(( TEST )) && OUTDIR="${OUTDIR%/}/test_run"   # test runs never mix with real results

# --subsample X: X read pairs per sample, a plain number or with K / M / G
SUBSAMPLE_READS=""
if [[ -n "$SUBSAMPLE_ARG" ]]; then
    (( TEST )) && { echo "use either --test or --subsample, not both" >&2; exit 1; }
    SUBSAMPLE_READS="$(awk -v x="$SUBSAMPLE_ARG" 'BEGIN {
        u = toupper(substr(x, length(x))); m = (u == "K") ? 1e3 : (u == "M") ? 1e6 : (u == "G") ? 1e9 : 1
        n = (m > 1) ? substr(x, 1, length(x) - 1) : x
        if (n !~ /^[0-9]+(\.[0-9]+)?$/ || n * m < 1) { print "BAD"; exit }
        printf "%d", n * m }')"
    [[ "$SUBSAMPLE_READS" != BAD ]] \
        || { echo "--subsample needs a number of read pairs, e.g. 50000000 or 50M (got '$SUBSAMPLE_ARG')" >&2; exit 1; }
    OUTDIR="${OUTDIR%/}/subsample_${SUBSAMPLE_ARG}"   # never mixes with the full-depth results
fi

# Sample sheet: --samplefile (relative to the project folder), else SAMPLE_SHEET from the
# config: a relative name is looked for in the project folder, then next to the config,
# then in the pipeline folder (e.g. project/ChIP_T2T_pipeline/samples.tsv)
sheet_dirs=("$PROJECT_DIR")
for d in "$(dirname "$CONFIG")" "$PIPELINE_DIR"; do [[ " ${sheet_dirs[*]} " == *" $d "* ]] || sheet_dirs+=("$d"); done
if [[ -n "$SAMPLEFILE_ARG" ]]; then
    SAMPLE_SHEET="$SAMPLEFILE_ARG"
    [[ -f "$SAMPLE_SHEET" ]] || { echo "sample file not found: $SAMPLE_SHEET (relative to $PROJECT_DIR)" >&2; exit 1; }
elif [[ "$SAMPLE_SHEET" != /* ]]; then
    for d in "${sheet_dirs[@]}"; do
        [[ -f "$d/$SAMPLE_SHEET" ]] && { SAMPLE_SHEET="$d/$SAMPLE_SHEET"; break; }
    done
fi
[[ -f "$SAMPLE_SHEET" ]] || { echo "sample sheet '$SAMPLE_SHEET' not found in: ${sheet_dirs[*]}" >&2; exit 1; }
[[ -d "$FASTQ_DIR" ]] || { echo "FASTQ folder not found: $PROJECT_DIR/$FASTQ_DIR (run from the folder above it)" >&2; exit 1; }
SAMPLE_SHEET="$(cd "$(dirname "$SAMPLE_SHEET")" && pwd)/$(basename "$SAMPLE_SHEET")"
FASTQ_DIR="$(cd "$FASTQ_DIR" && pwd)"

# Spike-in mode: --spikeIN beats SPIKEIN in the config. The steps read SPIKE_S2 (fly
# alignment), SPIKE_KMET (barcode counting) and SPIKE_IN (any spike-in normalization).
# --spikeIN is the default for samples whose sample-sheet 'spikein' cell is empty;
# load_samples sets the three flags again from the samples (any sample using it).
[[ -n "$SPIKE_ARG" ]] && SPIKEIN="$SPIKE_ARG"
SPIKEIN="${SPIKEIN:-none}"; SPIKEIN="${SPIKEIN,,}"; SPIKEIN="${SPIKEIN//,/+}"
case "$SPIKEIN" in   # same values as spike_mode() in lib/common.sh (sourced below)
    none|s2)                 ;;
    kmetstat|k-metstat)      SPIKEIN=kmetstat ;;
    kmetstat+s2|s2+kmetstat) SPIKEIN=kmetstat+s2 ;;
    *) echo "unknown --spikeIN '$SPIKEIN' (use none, s2, kmetstat or kmetstat+s2)" >&2; exit 1 ;;
esac
SPIKE_S2=0; SPIKE_KMET=0
[[ "$SPIKEIN" == *s2* ]] && SPIKE_S2=1
[[ "$SPIKEIN" == kmetstat* ]] && SPIKE_KMET=1
SPIKE_IN=$(( SPIKE_S2 || SPIKE_KMET ))

# CHM13 mode: --CHM13 beats CHM13 in the config
[[ -n "$CHM13_ARG" ]] && CHM13="$CHM13_ARG"
CHM13="${CHM13:-0}"
[[ "$CHM13" == 0 || "$CHM13" == 1 ]] || { echo "unknown --CHM13 '$CHM13' (use 0 or 1)" >&2; exit 1; }
# CDR region set: --CDR 1, or always with --CHM13 1. USE_CDR is what the steps read.
[[ -n "$CDR_ARG" ]] && CDR="$CDR_ARG"
CDR="${CDR:-0}"
[[ "$CDR" == 0 || "$CDR" == 1 ]] || { echo "unknown --CDR '$CDR' (use 0 or 1)" >&2; exit 1; }
USE_CDR=0; [[ "$CHM13" == 1 || "$CDR" == 1 ]] && USE_CDR=1
if [[ "$CHM13" == 1 && "$GENOME" != chm13 ]]; then
    echo "--CHM13 1 is for CHM13 cells aligned to --genome chm13 (genome is $GENOME)" >&2; exit 1
fi
# Domain calling: --domains beats DOMAINS in the config
DOMAINS="${DOMAINS_ARG:-${DOMAINS:-0}}"
[[ "$DOMAINS" == 0 || "$DOMAINS" == 1 ]] || { echo "unknown --domains '$DOMAINS' (use 0 or 1)" >&2; exit 1; }
# Results per antibody: --split beats SPLIT in the config
SPLIT="${SPLIT_ARG:-${SPLIT:-1}}"; SPLIT_DIR="${SPLIT_DIR:-by_antibody}"
[[ "$SPLIT" == 0 || "$SPLIT" == 1 ]] || { echo "unknown --split '$SPLIT' (use 0 or 1)" >&2; exit 1; }
mkdir -p "$OUTDIR"; OUTDIR="$(cd "$OUTDIR" && pwd)"

# Loaded with \r stripped, so files saved with Windows line endings (CRLF) still work
# shellcheck disable=SC1090
source <(tr -d '\r' < "$PIPELINE_DIR/lib/common.sh")
for f in "$PIPELINE_DIR"/steps/*.sh; do
    # shellcheck disable=SC1090
    source <(tr -d '\r' < "$f")
done

# One output folder holds one genome: BAMs, bigWigs and regions of two genomes must not mix.
# A folder from before --genome (contig list, no genome.txt) was made with chm13.
old_genome=""
if [[ -s "$GENOME_FILE" ]]; then old_genome="$(cat "$GENOME_FILE")"
elif [[ -s "$HS_CONTIGS_FILE" ]]; then old_genome=chm13; fi
if [[ -n "$old_genome" && "$old_genome" != "$GENOME" ]]; then
    echo "ERROR: $OUTDIR was made with --genome $old_genome, not $GENOME - use another project folder (or OUTDIR) for $GENOME" >&2
    exit 1
fi

# ---- which steps --------------------------------------------------------------
# domains runs only when asked for: --domains 1 (or DOMAINS=1), --steps ...domains, --from domains
run=()
if [[ -n "$STEPS" ]]; then
    IFS=, read -r -a run <<< "$STEPS"
elif [[ -n "$FROM" ]]; then
    on=0; for s in "${ALL_STEPS[@]}"; do [[ "$s" == "$FROM" ]] && on=1
        [[ "$s" == domains && "$DOMAINS" == 0 && "$FROM" != domains ]] && continue
        [[ "$s" == split && "$FROM" != split ]] && continue   # added below
        (( on )) && run+=("$s"); done
    (( ${#run[@]} )) || die "unknown step for --from: $FROM"
else
    for s in "${ALL_STEPS[@]}"; do [[ "$s" == split || ( "$s" == domains && "$DOMAINS" == 0 ) ]] || run+=("$s"); done
fi
[[ "$DOMAINS_ARG" == 1 && " ${run[*]} " != *" domains "* ]] && run+=(domains)   # with --steps
# split always comes last, after whatever ran (unless --split 0), so it matches the results
if [[ " ${run[*]} " == *" split "* ]]; then
    keep=(); for s in "${run[@]}"; do [[ "$s" == split ]] || keep+=("$s"); done
    run=(${keep[@]+"${keep[@]}"} split)
elif [[ "$SPLIT" == 1 ]]; then
    run+=(split)
fi
for s in "${run[@]}"; do [[ " ${ALL_STEPS[*]} " == *" $s "* ]] || die "unknown step: $s (steps: ${ALL_STEPS[*]})"; done

# ---- go -------------------------------------------------------------------------
load_samples "$SAMPLE_SHEET"
# Fingerprint of the pipeline code: compare with the copy you edited to spot stale files
CODE_ID="$(cat "$PIPELINE_DIR"/run_pipeline.sh "$PIPELINE_DIR"/lib/*.sh "$PIPELINE_DIR"/steps/*.sh \
           "$PIPELINE_DIR"/scripts/*.R "$PIPELINE_DIR"/scripts/*.py 2>/dev/null | tr -d '\r' | cksum | cut -d' ' -f1)"
log "Pipeline code: $PIPELINE_DIR (code id $CODE_ID)"
log "Project: $PROJECT_DIR | FASTQs: $FASTQ_DIR | output: $OUTDIR"
log "Sample sheet: $SAMPLE_SHEET"
log "Genome: $GENOME | human index: $HS_INDEX$([[ "$DIPLOID" == 1 ]] && echo ' | diploid: haplotypes merged per chromosome in the regions')"
log "Config: $CONFIG | threads: $THREADS | spike-in: $SPIKEIN | CHM13: $CHM13 | CDR: $USE_CDR | read sets: $READ_SETS"
if [[ "$CHM13" == 1 ]]; then
    log "CHM13 sample: extra 'kmer' read set (single-copy ${KMER_K}-mers, $KMER_DB) and CDR analysis"
fi
[[ "$SPIKE_S2" == 1 ]] && log "Spike-in S2: non-human pairs aligned to $DM_INDEX"
if [[ "$SPIKE_KMET" == 1 ]]; then
    kmet_barcodes | awk -F'\t' '$1 == $2 || $2 !~ /^[ACGTN]+$/ { bad = 1 } END { exit !(NR && !bad) }' \
        || die "KMETSTAT_BARCODES in $CONFIG must be mark:barcode words (barcodes of A, C, G, T, N)"
    log "Spike-in K-MetStat: $(kmet_barcodes | wc -l) barcodes counted in the FASTQs"
fi
for ab in ${ANTIBODIES[@]+"${ANTIBODIES[@]}"}; do
    m="$(ab_spike "$ab")"
    case "$m" in
        none) log "  $ab ChIPs: no spike-in (depth normalization only)" ;;
        s2)   log "  $ab ChIPs: S2 spike-in" ;;
        *)
            t="$(kmet_target "$ab")"
            if [[ -n "$t" && "$m" == kmetstat+s2 ]]; then
                log "  $ab ChIPs: normalized with the $t nucleosome barcodes (S2 if any ChIP has < $MIN_KMETSTAT_READS)"
            elif [[ -n "$t" ]]; then
                log "  $ab ChIPs: normalized with the $t nucleosome barcodes"
            elif [[ "$m" == kmetstat+s2 ]]; then
                log "  $ab ChIPs: no target nucleosome in the panel - S2 spike-in"
            else
                die "antibody $ab has no K-MetStat target nucleosome (set KMETSTAT_TARGETS in the config); use spike-in kmetstat+s2 if these samples also carry S2"
            fi ;;
    esac
done
[[ "$SPIKE_IN" == 1 ]] && log "Spike-in and depth normalization"
[[ "$SPIKE_IN" == 1 ]] || log "No spike-in: depth normalization only (CPM, readCount, DESeq2 library size)"
(( TEST )) && log "TEST MODE: every FASTQ pair subsampled to $TEST_READS reads (seqtk, seed $TEST_SEED)"
[[ -n "$SUBSAMPLE_READS" ]] && log "SUBSAMPLE: about $SUBSAMPLE_READS read pairs per sample (seqtk, seed $TEST_SEED), one sample at a time"
log "Alignment: bowtie2 --dovetail; duplicates marked, then dropped for chip and kept for cutrun samples"
print_design
if [[ " ${run[*]} " == *" domains "* ]]; then
    load_domain_groups
    print_domain_groups
fi
if [[ " ${run[*]} " == *" split "* ]]; then SPLIT=1 print_split_groups; fi
n_missing=$(check_fastqs)
if (( DRY )); then
    (( n_missing == 0 )) && log "All FASTQs found in $FASTQ_DIR"
    exit 0
fi
# FASTQs are only read by preprocess; later steps can run after they are moved away
if (( n_missing > 0 )) && [[ " ${run[*]} " == *" preprocess "* ]]; then
    die "$n_missing FASTQ file(s) missing from $FASTQ_DIR (listed above)"
fi
mkdir -p "$OUTDIR"/{trimmed,bam,bigwig,qc,logs,figures,regions,diff,reference}

conda_init
use_env "$CONDA_ENV"
require_tools bowtie2 bowtie2-inspect samtools bamCoverage bamCompare multiBigwigSummary \
    computeMatrix plotHeatmap plotProfile plotFingerprint plotCorrelation plotPCA
(( TEST )) || [[ -n "$SUBSAMPLE_READS" ]] && require_tools seqtk
[[ "$CHM13" == 1 ]] && require_tools meryl meryl-lookup
# All R scripts (QC figure, boxplots, DESeq2) run in R_ENV
[[ " ${run[*]} " =~ \ (qc|plots|diff)\  ]] && check_r_env
if [[ " ${run[*]} " == *" diff "* ]]; then
    [[ -x "$FEATURECOUNTS" ]] || die "featureCounts not executable at $FEATURECOUNTS (set FEATURECOUNTS in the config)"
fi

if [[ " ${run[*]} " == *" domains "* ]]; then
    [[ -f "$DOMAIN_PIPELINE/run_domain_calling.sh" && -f "$DOMAIN_PIPELINE/config.sh" ]] \
        || die "Domain_Calling not found in $DOMAIN_PIPELINE (set DOMAIN_PIPELINE in the config)"
fi

log "Steps: ${run[*]}"
for s in "${run[@]}"; do
    log "===== step: $s ====="
    "step_$s"
done
log "Done. QC: $QC_TABLE | figures: $OUTDIR/figures | DESeq2: $OUTDIR/diff"
if [[ " ${run[*]} " == *" split "* ]]; then log "Per antibody: $OUTDIR/$SPLIT_DIR/<antibody>/"; fi
