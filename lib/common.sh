# =============================================================================
# lib/common.sh - shared helpers, sourced by run_pipeline.sh
# =============================================================================

# ---- logging ----------------------------------------------------------------
log()  { echo "[$(date '+%F %T')] $*" | tee -a "$OUTDIR/pipeline.log" >&2; }
warn() { log "WARNING: $*"; }
die()  { echo "[$(date '+%F %T')] ERROR: $*" | tee -a "$OUTDIR/pipeline.log" >&2; exit 1; }

# True when FILE has to be (re)built: missing, empty, or FORCE=1.
need() { [[ "$FORCE" == 1 || ! -s "$1" ]]; }

# Like need, but also true when any input is newer than FILE (e.g. a rebuilt bigWig).
need_from() {   # need_from <file> <input...>
    local out="$1" f; shift
    need "$out" && return 0
    for f in "$@"; do [[ "$f" -nt "$out" ]] && return 0; done
    return 1
}

# ---- conda ------------------------------------------------------------------
conda_init() {
    local hook="$CONDA_BASE/etc/profile.d/conda.sh"
    [[ -f "$hook" ]] || die "cannot find $hook (set CONDA_BASE in the config)"
    set +u   # conda's hook scripts reference unset variables
    # shellcheck disable=SC1090
    source "$hook"
    set -u
}

use_env() {
    [[ "${CONDA_DEFAULT_ENV:-}" == "$1" ]] && return 0
    set +u
    conda activate "$1" || die "could not activate conda env '$1'"
    set -u
}

require_tools() {
    local t
    for t in "$@"; do
        command -v "$t" >/dev/null 2>&1 || die "'$t' not found in conda env ${CONDA_DEFAULT_ENV:-?}"
    done
}

# Checked once at start-up, so a missing R package fails before hours of alignment.
check_r_env() {
    use_env "$R_ENV"
    command -v Rscript >/dev/null 2>&1 || die "Rscript not found in conda env $R_ENV (set R_ENV in the config)"
    Rscript -e 'suppressPackageStartupMessages({library(ggplot2); library(DESeq2)})' >/dev/null 2>&1 \
        || die "R packages ggplot2 and DESeq2 must be installed in conda env $R_ENV"
    log "R env: $R_ENV ($(Rscript --version 2>&1 | head -1))"
    use_env "$CONDA_ENV"
}

# Run an R script from scripts/ in R_ENV, then switch back to CONDA_ENV.
run_r() {
    local script="$1" logf="$2"; shift 2
    use_env "$R_ENV"
    local rc=0
    Rscript "$PIPELINE_DIR/scripts/$script" "$@" > "$logf" 2>&1 || rc=$?
    use_env "$CONDA_ENV"
    return $rc
}

# ---- sample sheet -----------------------------------------------------------
# Columns are found by header name (any order, case-insensitive):
#   name  fastq_1  fastq_2  antibody  condition  replicate
#   [assay]  [input]  [input_fastq_1  input_fastq_2]
# fastq_1 / fastq_2 are file names inside FASTQ_DIR (an absolute path is used as is).
# antibody: "input" marks an input sample, "IgG" an IgG control (aligned, QC and
# plots, never used as an input), anything else a ChIP.
# assay: chip (default) or cutrun. cutrun keeps duplicate fragments, chip drops them.
# Inputs, per ChIP:
#   input_fastq_1/2  the input's FASTQs on the ChIP's row; an input listed on several
#                    rows is processed once, named after the input column or the file
#   input            the name of an input row (or of an input given by file)
#   "-" in either    no input (e.g. CUT&RUN): no input correction, no log2(ChIP/input)
#   none given       the input row of the same condition, assay and replicate, else the
#                    first of the same condition and assay; a CUT&RUN sample without
#                    one runs without an input
load_samples() {
    local sheet="$1"
    [[ -f "$sheet" ]] || die "sample sheet not found: $sheet"

    S_NAME=(); S_R1=(); S_R2=(); S_AB=(); S_COND=(); S_REP=(); S_ROLE=(); S_INPUT=(); S_ASSAY=()
    S_SPIKE=()
    declare -gA IDX=()
    local name r1 r2 ab cond rep inp assay ir1 ir2 spk
    local in_r1=() in_r2=() own_spike=()
    while IFS=$'\037' read -r name r1 r2 ab cond rep inp assay ir1 ir2 spk; do
        [[ "$name" != "MISSING_COLUMN "* ]] || die "sample sheet lacks column: ${name#MISSING_COLUMN }"
        [[ "$name" =~ ^[A-Za-z0-9._-]+$ ]] || die "sample name '$name' may only use letters, digits, '.', '_', '-'"
        [[ -z "${IDX[$name]+x}" ]] || die "duplicate sample name: $name"
        [[ -n "$ab" && -n "$cond" && -n "$rep" ]] || die "$name: antibody, condition and replicate are required"
        [[ "$cond" =~ ^[A-Za-z0-9._-]+$ ]] || die "$name: condition '$cond' may only use letters, digits, '.', '_', '-'"
        [[ -n "$r1" && -n "$r2" ]] || die "$name: fastq_1 and fastq_2 are required"
        assay="${assay,,}"; assay="${assay//[&_ -]/}"
        case "$assay" in
            ""|chip)               assay=chip ;;
            cutrun|cutandrun|cnr)  assay=cutrun ;;
            *) die "$name: unknown assay '$assay' (chip or cutrun)" ;;
        esac
        if [[ -n "$spk" ]]; then
            local m; m="$(spike_mode "$spk")" || die "$name: unknown spikein '$spk' (none, s2, kmetstat or kmetstat+s2)"; spk="$m"
        fi
        [[ "$r1" == /* ]] || r1="$FASTQ_DIR/$r1"
        [[ "$r2" == /* ]] || r2="$FASTQ_DIR/$r2"
        IDX[$name]=${#S_NAME[@]}
        S_NAME+=("$name"); S_R1+=("$r1"); S_R2+=("$r2"); S_AB+=("$ab")
        S_COND+=("$cond"); S_REP+=("$rep"); S_INPUT+=("$inp"); S_ASSAY+=("$assay")
        in_r1+=("$ir1"); in_r2+=("$ir2"); own_spike+=("$spk")
        case "${ab,,}" in
            input) S_ROLE+=(input) ;;
            igg)   S_ROLE+=(igg) ;;
            *)     S_ROLE+=(chip) ;;
        esac
    done < <(tr -d '\r' < "$sheet" | awk -F'\t' '
        function opt(c) { return (c in col) ? $col[c] : "" }
        /^[[:space:]]*#/ || /^[[:space:]]*$/ { next }
        !hdr { for (i = 1; i <= NF; i++) col[tolower($i)] = i
               split("name fastq_1 fastq_2 antibody condition replicate", req, " ")
               for (i = 1; i <= 6; i++) if (!(req[i] in col)) { print "MISSING_COLUMN " req[i]; exit }
               hdr = 1; next }
        { printf "%s\037%s\037%s\037%s\037%s\037%s\037%s\037%s\037%s\037%s\037%s\n", $col["name"], $col["fastq_1"],
                 $col["fastq_2"], $col["antibody"], $col["condition"], $col["replicate"], opt("input"),
                 opt("assay"), opt("input_fastq_1"), opt("input_fastq_2"), opt("spikein") }')
    (( ${#S_NAME[@]} > 0 )) || die "no samples in $sheet"

    # Inputs given by file on a ChIP row become input samples of their own
    local n0=${#S_NAME[@]} i j best key
    local -A by_files=() paired=()
    for (( i = 0; i < n0; i++ )); do
        [[ "${S_ROLE[$i]}" == chip ]] || continue
        ir1="${in_r1[$i]}"; ir2="${in_r2[$i]}"
        if [[ "$ir1" == "-" || "$ir2" == "-" ]]; then S_INPUT[$i]="-"; paired[$i]=1; continue; fi
        [[ -n "$ir1$ir2" ]] || continue
        [[ -n "$ir1" && -n "$ir2" ]] || die "${S_NAME[$i]}: give both input_fastq_1 and input_fastq_2 (or '-')"
        [[ "$ir1" == /* ]] || ir1="$FASTQ_DIR/$ir1"
        [[ "$ir2" == /* ]] || ir2="$FASTQ_DIR/$ir2"
        key="$ir1|$ir2"
        if [[ -n "${by_files[$key]+x}" ]]; then
            j="${by_files[$key]}"
        else
            name="${S_INPUT[$i]}"
            [[ -n "$name" ]] || name="$(input_name_from_file "$ir1")"
            if [[ -n "${IDX[$name]+x}" ]]; then
                j="${IDX[$name]}"
                [[ "${S_ROLE[$j]}" == input && "${S_R1[$j]}" == "$ir1" && "${S_R2[$j]}" == "$ir2" ]] \
                    || die "${S_NAME[$i]}: input name '$name' is already used by another sample (set the input column to a new name)"
            else
                j=${#S_NAME[@]}; IDX[$name]=$j
                S_NAME+=("$name"); S_R1+=("$ir1"); S_R2+=("$ir2"); S_AB+=(Input)
                S_COND+=("${S_COND[$i]}"); S_REP+=("${S_REP[$i]}"); S_INPUT+=("-")
                S_ASSAY+=("${S_ASSAY[$i]}"); S_ROLE+=(input); own_spike+=("")
            fi
            by_files[$key]=$j
        fi
        [[ "${S_COND[$j]}" == "${S_COND[$i]}" ]] \
            || die "input ${S_NAME[$j]} ($(basename "$ir1")) is used by samples of conditions ${S_COND[$j]} and ${S_COND[$i]}"
        S_INPUT[$i]="${S_NAME[$j]}"; paired[$i]=1
    done

    # Pair the other ChIPs with an input row
    for i in "${!S_NAME[@]}"; do
        [[ "${S_ROLE[$i]}" == chip ]] || { S_INPUT[$i]="-"; continue; }
        [[ -n "${paired[$i]+x}" || "${S_INPUT[$i]}" == "-" ]] && continue
        if [[ -n "${S_INPUT[$i]}" ]]; then
            j="${IDX[${S_INPUT[$i]}]:-}"
            [[ -n "$j" && "${S_ROLE[$j]}" == input ]] || die "${S_NAME[$i]}: input '${S_INPUT[$i]}' is not an input sample"
            continue
        fi
        best=""
        for j in "${!S_NAME[@]}"; do
            [[ "${S_ROLE[$j]}" == input && "${S_COND[$j]}" == "${S_COND[$i]}" && "${S_ASSAY[$j]}" == "${S_ASSAY[$i]}" ]] || continue
            [[ -z "$best" ]] && best=$j
            [[ "${S_REP[$j]}" == "${S_REP[$i]}" ]] && { best=$j; break; }
        done
        if [[ -n "$best" ]]; then S_INPUT[$i]="${S_NAME[$best]}"
        elif [[ "${S_ASSAY[$i]}" == cutrun ]]; then S_INPUT[$i]="-"
        else die "${S_NAME[$i]}: no input sample for condition ${S_COND[$i]} (put '-' in its input column to run it without an input)"
        fi
    done

    # Within one antibody: one assay, and either every ChIP has an input or none has,
    # so their scale factors and tracks are comparable
    local a
    local -A ab_assay=() ab_inp=()
    for i in "${!S_NAME[@]}"; do
        [[ "${S_ROLE[$i]}" == chip ]] || continue
        a="${S_AB[$i]}"; key=yes; [[ "${S_INPUT[$i]}" == "-" ]] && key=no
        [[ -z "${ab_assay[$a]+x}" || "${ab_assay[$a]}" == "${S_ASSAY[$i]}" ]] \
            || die "antibody $a has both chip and cutrun samples - give them different antibody names (e.g. ${a}_CnR)"
        [[ -z "${ab_inp[$a]+x}" || "${ab_inp[$a]}" == "$key" ]] \
            || die "antibody $a: some ChIPs have an input and some don't - give every one an input, or '-' to all"
        ab_assay[$a]="${S_ASSAY[$i]}"; ab_inp[$a]="$key"
    done

    # Spike-in per sample: the 'spikein' column, else --spikeIN / SPIKEIN. One per
    # antibody. An input carries every spike-in its ChIPs use (for the input correction).
    local -A ab_spk=()
    for i in "${!S_NAME[@]}"; do S_SPIKE[$i]="${own_spike[$i]:-}"; done
    for i in "${!S_NAME[@]}"; do
        [[ "${S_ROLE[$i]}" == input ]] && continue
        [[ -n "${S_SPIKE[$i]}" ]] || S_SPIKE[$i]="$SPIKEIN"
        [[ "${S_ROLE[$i]}" == chip ]] || continue
        a="${S_AB[$i]}"
        [[ -z "${ab_spk[$a]+x}" || "${ab_spk[$a]}" == "${S_SPIKE[$i]}" ]] \
            || die "antibody $a has samples with spike-in ${ab_spk[$a]} and ${S_SPIKE[$i]} - use one per antibody"
        ab_spk[$a]="${S_SPIKE[$i]}"
    done
    for i in "${!S_NAME[@]}"; do
        [[ "${S_ROLE[$i]}" == chip && "${S_INPUT[$i]}" != "-" ]] || continue
        j="${IDX[${S_INPUT[$i]}]}"
        S_SPIKE[$j]="$(spike_union "${S_SPIKE[$j]}" "${S_SPIKE[$i]}")"
    done
    for i in "${!S_NAME[@]}"; do [[ -n "${S_SPIKE[$i]}" ]] || S_SPIKE[$i]="$SPIKEIN"; done
    SPIKE_S2=0; SPIKE_KMET=0
    for i in "${!S_NAME[@]}"; do
        uses_s2 "$i" && SPIKE_S2=1
        uses_kmet "$i" && SPIKE_KMET=1
    done
    SPIKE_IN=$(( SPIKE_S2 || SPIKE_KMET ))

    # Conditions: reference first, then in sheet order. Antibodies in sheet order.
    CONDITIONS=(); ANTIBODIES=()
    local c seen=" "
    for c in "$REF_CONDITION" "${S_COND[@]}"; do
        [[ "$seen" == *" $c "* ]] && continue
        [[ " ${S_COND[*]} " == *" $c "* ]] || continue
        CONDITIONS+=("$c"); seen+="$c "
    done
    seen=" "
    for i in "${!S_NAME[@]}"; do
        [[ "${S_ROLE[$i]}" == chip && "$seen" != *" ${S_AB[$i]} "* ]] || continue
        ANTIBODIES+=("${S_AB[$i]}"); seen+="${S_AB[$i]} "
    done
    [[ " ${S_COND[*]} " == *" $REF_CONDITION "* ]] \
        || warn "REF_CONDITION '$REF_CONDITION' is not in the sample sheet; differential analysis will be skipped"
}

# Input name from its R1 file: YL-Ctrl-Input-1_R1_001.fastq.gz -> YL-Ctrl-Input-1
input_name_from_file() {
    local b; b="$(basename "$1")"
    b="${b%.gz}"; b="${b%.fastq}"; b="${b%.fq}"; b="${b%_001}"
    b="${b%_R1}"; b="${b%.R1}"; b="${b%-R1}"
    echo "${b//[^A-Za-z0-9._-]/_}"
}

# ---- spike-in per sample -----------------------------------------------------
# spike_mode <value>: none | s2 | kmetstat | kmetstat+s2 (fails on anything else)
spike_mode() {
    local m="${1,,}"; m="${m//,/+}"; m="${m//[[:space:]]/}"
    case "$m" in
        none|"-")                 echo none ;;
        s2)                       echo s2 ;;
        kmetstat|k-metstat)       echo kmetstat ;;
        kmetstat+s2|s2+kmetstat)  echo kmetstat+s2 ;;
        *) return 1 ;;
    esac
}
# spike_union <a> <b>: a mode that holds both (empty a = b)
spike_union() {
    local s=0 k=0 m
    for m in "$1" "$2"; do [[ "$m" == *s2* ]] && s=1; [[ "$m" == kmetstat* ]] && k=1; done
    if (( s && k )); then echo kmetstat+s2; elif (( k )); then echo kmetstat
    elif (( s )); then echo s2; else echo none; fi
}
uses_s2()   { [[ "${S_SPIKE[$1]}" == *s2* ]]; }        # S2 alignment for this sample
uses_kmet() { [[ "${S_SPIKE[$1]}" == kmetstat* ]]; }   # barcode counting for this sample
has_spike() { [[ "${S_ROLE[$1]}" == chip && "${S_SPIKE[$1]}" != none ]]; }   # ChIP normalized by spike-in
ab_spike() {   # ab_spike <antibody>: its ChIPs' spike-in mode
    local i
    for i in "${!S_NAME[@]}"; do
        [[ "${S_ROLE[$i]}" == chip && "${S_AB[$i]}" == "$1" ]] && { echo "${S_SPIKE[$i]}"; return; }
    done
    echo none
}
spiked_chips() { local i; for i in "${!S_NAME[@]}"; do has_spike "$i" && printf ' %s' "${S_NAME[$i]}"; done; echo " "; }

# Samples whose duplicate fragments are kept (CUT&RUN: MNase cuts at the same sites)
keeps_dups() { [[ "${S_ASSAY[$1]}" == cutrun ]]; }

# samtools -F flags for a sample's counts: SAM_EXCLUDE, without "duplicate" for CUT&RUN
sam_exclude() { if keeps_dups "$1"; then echo $(( SAM_EXCLUDE & ~1024 )); else echo "$SAM_EXCLUDE"; fi; }

has_input() { [[ "${S_INPUT[$1]}" != "-" ]]; }

print_design() {
    local i
    log "Samples (${#S_NAME[@]}):"
    for i in "${!S_NAME[@]}"; do
        log "  ${S_NAME[$i]}  ${S_AB[$i]}  ${S_COND[$i]}  rep ${S_REP[$i]}  ${S_ASSAY[$i]}  input: ${S_INPUT[$i]}  spike-in: ${S_SPIKE[$i]}"
    done
    log "Conditions: ${CONDITIONS[*]} (reference: $REF_CONDITION) | antibodies: ${ANTIBODIES[*]:-none}"
}

# Logs every FASTQ that is not in FASTQ_DIR; prints how many are missing.
check_fastqs() {
    local i f n=0
    for i in "${!S_NAME[@]}"; do
        for f in "${S_R1[$i]}" "${S_R2[$i]}"; do
            [[ -f "$f" ]] && continue
            log "  MISSING FASTQ (${S_NAME[$i]}): $f"; n=$((n + 1))
        done
    done
    echo "$n"
}

# ---- reference ----------------------------------------------------------------
HS_CONTIGS_FILE="$OUTDIR/reference/hs_contigs.txt"   # written by the reference step

index_exists() { [[ -s "$1.1.bt2" || -s "$1.1.bt2l" ]]; }

# Diploid genomes (DIPLOID=1, e.g. --genome rpe1): contig -> chromosome, so both haplotype
# copies of a chromosome are merged into one unit in the regions step (written by reference)
CONTIG_CHROM_FILE="$OUTDIR/reference/contig_chrom.tsv"
# Genome the output folder was made with (written by reference); one folder holds one genome
GENOME_FILE="$OUTDIR/reference/genome.txt"
# contig_map_arg: the map for awk -v cmap=..., empty for haploid genomes
contig_map_arg() {
    if [[ "${DIPLOID:-0}" == 1 ]]; then
        [[ -s "$CONTIG_CHROM_FILE" ]] || die "$CONTIG_CHROM_FILE missing - run the reference step first"
        echo "$CONTIG_CHROM_FILE"
    fi
}

# BG_SKIP_CHROMS as contig names: diploid genomes skip every contig of those chromosomes
bg_skip_contigs() {
    if [[ "${DIPLOID:-0}" == 1 && -s "$CONTIG_CHROM_FILE" ]]; then
        awk -F'\t' -v skip="$BG_SKIP_CHROMS" 'BEGIN { n = split(skip, k, " "); for (i = 1; i <= n; i++) s[k[i]] = 1 }
            ($2 in s) || ($1 in s) { printf "%s%s", (c++ ? " " : ""), $1 } END { if (!c) printf "%s", skip }' "$CONTIG_CHROM_FILE"
    else
        echo "$BG_SKIP_CHROMS"
    fi
}

# Fills HS_CONTIGS: human contigs used for every read set (chrY left out if DROP_CHRY=1).
load_contigs() {
    [[ -s "$HS_CONTIGS_FILE" ]] || die "$HS_CONTIGS_FILE missing - run the reference step first"
    mapfile -t HS_CONTIGS < "$HS_CONTIGS_FILE"
}

# ---- per-sample paths & tables ------------------------------------------------
# Analysis read sets; later steps loop over READ_SETS and write to bigwig/<set>/,
# figures/<set>/, diff/<set>/.
#   all   bam/<name>.all.bam   every proper pair, any MAPQ (array-level analysis)
#   kmer  bam/<name>.kmer.bam  --CHM13 1 only: pairs with a single-copy k-mer (positional)
READ_SETS="all"
[[ "${CHM13:-0}" == 1 ]] && READ_SETS="all kmer"
bam()     { echo "$OUTDIR/bam/$1.$2.bam"; }            # bam <name> <dedup|all|kmer|spikein>
bw_dir()  { echo "$OUTDIR/bigwig/$1"; }                # bw_dir <read set>
FACTORS="$OUTDIR/qc/scale_factors.tsv"
QC_TABLE="$OUTDIR/qc/qc_summary.tsv"

# factor <name> <read set> <column>  (columns: cpm_factor spike_factor)
factor() {
    awk -F'\t' -v s="$1" -v r="$2" -v c="$3" '
        NR == 1 { for (i = 1; i <= NF; i++) h[$i] = i; next }
        $1 == s && $2 == r { print $h[c]; found = 1 }
        END { if (!found) print "NA" }' "$FACTORS"
}

# Spike-in normalization is used when enabled and every ChIP with a spike-in (spikein
# not none) has a spike factor. ChIPs without one stay on CPM / library size.
spike_ok() {
    [[ "$SPIKE_IN" == 1 && -s "$FACTORS" ]] || return 1
    ! awk -F'\t' -v want="$(spiked_chips)" \
        'NR > 1 && $3 == "chip" && index(want, " " $1 " ") && $5 == "NA" { bad = 1 } END { exit !bad }' "$FACTORS"
}

# Why spike-in normalization can't be used although --spikeIN is set (empty if it can).
spike_problem() {
    [[ "$SPIKE_IN" == 1 ]] || { echo "no spike-in is set (--spikeIN s2, kmetstat or kmetstat+s2)"; return; }
    [[ -s "$FACTORS" ]] || { echo "$FACTORS is missing - run the qc step with --spikeIN $SPIKEIN"; return; }
    awk -F'\t' -v mode="$SPIKEIN" -v want="$(spiked_chips)" '
        NR > 1 && $3 == "chip" && index(want, " " $1 " ") { n[$1] = 1; if ($5 == "NA") bad[$1] = 1 }
        END {
            for (s in n) total++
            for (s in bad) { nb++; list = list (list ? ", " : "") s }
            if (!nb) exit
            if (nb == total)
                print "no ChIP has a spike-in factor - the qc step was probably last run without --spikeIN " mode "; rerun with --spikeIN " mode " --from qc"
            else
                print nb " ChIP(s) have no spike-in reads (" list ") - see qc/<name>.spikein.txt, qc/<name>.bowtie2_spikein.txt (S2) and qc/<name>.kmetstat.tsv (K-MetStat)"
        }' "$FACTORS"
}

# ---- K-MetStat spike-in ------------------------------------------------------
# kmet_barcodes: one "mark<TAB>barcode" line per word of KMETSTAT_BARCODES (mark:barcode)
kmet_barcodes() {
    local w
    for w in ${KMETSTAT_BARCODES:-}; do printf '%s\t%s\n' "${w%%:*}" "${w#*:}"; done
}

# kmet_target <antibody>: the panel mark an antibody's ChIPs are normalized with, from
# KMETSTAT_TARGETS (antibody=mark), else the mark whose name matches the antibody
# (case ignored, H3 added to names starting with K: K9me3 -> H3K9me3). Empty if none.
kmet_target() {
    local ab="$1" w m key
    for w in ${KMETSTAT_TARGETS:-}; do
        [[ "${w%%=*}" == "$ab" ]] && { echo "${w#*=}"; return; }
    done
    key="${ab,,}"; [[ "$key" == k* ]] && key="h3$key"
    while IFS=$'\t' read -r m _; do
        [[ "${m,,}" == "$key" ]] && { echo "$m"; return; }
    done < <(kmet_barcodes)
    return 0
}

# Comma-joined helpers for passing lists to R
join_by() { local IFS="$1"; shift; echo "$*"; }
