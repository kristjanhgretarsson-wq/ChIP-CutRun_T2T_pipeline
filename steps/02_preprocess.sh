# =============================================================================
# Step "preprocess": per sample
#   [--test: seqtk subsample to TEST_READS pairs | --subsample X: fraction X / pairs]
#   K-MetStat (kmetstat): barcode reads counted in the FASTQs       = qc/<name>.kmetstat.tsv
#   cutadapt -> bowtie2 --dovetail to HS_INDEX -> fixmate/sort/markdup (duplicates
#      marked, not removed)                                         = <name>.dedup.bam
#   S2 (s2): pairs not aligned concordantly to human -> bowtie2 to DM_INDEX = <name>.spikein.bam
#   -> <name>.all.bam: the analysis BAM - proper pairs on the kept human contigs, every
#      MAPQ (multimappers sit at one best hit chosen at random by bowtie2); duplicates
#      dropped for chip samples, kept for cutrun samples (assay column)
#   -> human and S2 fragment counts (MAPQ >= MIN_MAPQ, duplicates as in all.bam) and
#      K-MetStat barcode reads (all, and the antibody's target nucleosome), for the QC
#      table / spike factors
#   -> --CHM13 1: <name>.kmer.bam = pairs of all.bam with a single-copy k-mer (positional)
#   -> KEEP_DEDUP=0 (default): <name>.dedup.bam deleted, nothing after this step reads it
# Aligning the spike-in only on reads that did not fit human keeps conserved
# sequences from being counted twice. --dovetail counts mates that run past each other
# (fragments shorter than the reads, common in CUT&RUN) as concordant in both alignments,
# so the spike-in : human ratio does not depend on fragment size.
# QC logs: qc/<name>.{cutadapt,bowtie2,bowtie2_spikein,markdup,spikein,align,subsample}.txt,
#          qc/<name>.kmetstat.tsv
# =============================================================================

ALIGN_MODE="dovetail duplicates-marked"   # recorded in qc/<name>.align.txt

# Input FASTQs for a sample: the originals, or a seqtk subsample (--test, --subsample)
fastq_in() {   # fastq_in <i> <1|2>
    if [[ "$TEST" == 1 || -n "${SUBSAMPLE_READS:-}" ]]; then echo "$OUTDIR/subsampled/${S_NAME[$1]}_R$2.fastq.gz"
    elif [[ "$2" == 1 ]]; then echo "${S_R1[$1]}"
    else echo "${S_R2[$1]}"; fi
}

# gzip with pigz when it is installed
zip_out() { if command -v pigz > /dev/null 2>&1; then pigz -p "$THREADS" -c; else gzip -c; fi; }

subsample_sample() {   # subsample_sample <i>
    local s="${S_NAME[$1]}" r out src
    if [[ "$TEST" == 1 ]]; then
        for r in 1 2; do
            out="$(fastq_in "$1" "$r")"
            need "$out" || continue
            src="${S_R1[$1]}"; [[ "$r" == 2 ]] && src="${S_R2[$1]}"
            [[ -f "$src" ]] || die "$s: FASTQ not found: $src"
            log "[$s] seqtk sample R$r -> $TEST_READS reads (seed $TEST_SEED)"
            seqtk sample -s "$TEST_SEED" "$src" "$TEST_READS" | gzip -c > "$out.tmp"
            mv "$out.tmp" "$out"
        done
    elif [[ -n "${SUBSAMPLE_READS:-}" ]]; then
        subsample_fraction "$1"
    fi
}

# --subsample X: keep the fraction X / read pairs of R1 and R2 (seqtk sample with the
# same seed and fraction keeps the mates paired). Only made while a later file of this
# sample still needs it; deleted again by drop_subsample.
subsample_fraction() {   # subsample_fraction <i>
    local i="$1" s="${S_NAME[$1]}" o1 o2 total frac
    o1="$(fastq_in "$i" 1)"; o2="$(fastq_in "$i" 2)"
    [[ -s "$o1" && -s "$o2" ]] && return 0
    local t2="$OUTDIR/trimmed/${s}_R2.fastq.gz"
    need "$t2" || { uses_kmet "$i" && need "$OUTDIR/qc/$s.kmetstat.tsv"; } || return 0
    [[ -f "${S_R1[$i]}" && -f "${S_R2[$i]}" ]] || die "$s: FASTQ not found (${S_R1[$i]} / ${S_R2[$i]})"
    total=$(gzip -cdf "${S_R1[$i]}" | awk 'END { printf "%d", NR / 4 }')
    frac=$(awk -v x="$SUBSAMPLE_READS" -v n="$total" 'BEGIN { printf "%.8f", (n > 0) ? x / n : 1 }')
    if awk -v f="$frac" 'BEGIN { exit !(f >= 1) }'; then
        log "[$s] $total read pairs <= $SUBSAMPLE_READS - all kept"
        ln -sf "${S_R1[$i]}" "$o1"; ln -sf "${S_R2[$i]}" "$o2"
    else
        log "[$s] subsample $total -> ~$SUBSAMPLE_READS read pairs (fraction $frac, seed $TEST_SEED)"
        local p1 p2
        ( set -o pipefail; seqtk sample -s "$TEST_SEED" "${S_R1[$i]}" "$frac" | zip_out > "$o1.tmp" ) & p1=$!
        ( set -o pipefail; seqtk sample -s "$TEST_SEED" "${S_R2[$i]}" "$frac" | zip_out > "$o2.tmp" ) & p2=$!
        wait "$p1" && wait "$p2" || die "[$s] subsampling failed"
        mv "$o1.tmp" "$o1"; mv "$o2.tmp" "$o2"
    fi
    printf "total_pairs\tfraction\ttarget_pairs\n%s\t%s\t%s\n" "$total" "$frac" "$SUBSAMPLE_READS" \
        > "$OUTDIR/qc/$s.subsample.txt"
}

# --subsample: the subsampled FASTQs are only read by trimming and barcode counting
drop_subsample() {   # drop_subsample <i>
    [[ -n "${SUBSAMPLE_READS:-}" ]] || return 0
    local s="${S_NAME[$1]}"
    [[ -s "$OUTDIR/trimmed/${s}_R2.fastq.gz" ]] || return 0
    ! uses_kmet "$1" || [[ -s "$OUTDIR/qc/$s.kmetstat.tsv" ]] || return 0
    rm -f "$(fastq_in "$1" 1)" "$(fastq_in "$1" 2)"
}

trim_sample() {   # trim_sample <i>
    local s="${S_NAME[$1]}" r1 r2
    r1="$(fastq_in "$1" 1)"; r2="$(fastq_in "$1" 2)"
    local t1="$OUTDIR/trimmed/${s}_R1.fastq.gz" t2="$OUTDIR/trimmed/${s}_R2.fastq.gz"
    need "$t2" || return 0
    subsample_sample "$1"
    [[ -f "$r1" && -f "$r2" ]] || die "$s: FASTQ not found ($r1 / $r2)"
    log "[$s] cutadapt"
    local qual_opt=(-q 20)
    [[ "$TWO_COLOR" == 1 ]] && qual_opt=(--nextseq-trim=20)
    "$CUTADAPT" -j "$THREADS" -a "$ADAPTER_R1" -A "$ADAPTER_R2" \
        "${qual_opt[@]}" --trim-n -m "$MIN_LEN" \
        -o "$t1.tmp.fastq.gz" -p "$t2.tmp.fastq.gz" "$r1" "$r2" \
        > "$OUTDIR/qc/${s}.cutadapt.txt"
    mv "$t1.tmp.fastq.gz" "$t1"
    mv "$t2.tmp.fastq.gz" "$t2"
}

# K-MetStat: every panel barcode counted in the R1 and R2 FASTQs as given (EpiCypher's
# grep method, one pass per file; LC_ALL=C for speed) -> qc/<name>.kmetstat.tsv with
# mark, barcode, R1, R2, total. A read holding two barcodes counts twice.
kmetstat_sample() {   # kmetstat_sample <i>
    uses_kmet "$1" || return 0
    local s="${S_NAME[$1]}" out="$OUTDIR/qc/${S_NAME[$1]}.kmetstat.tsv" r fq
    need "$out" || return 0
    subsample_sample "$1"   # --subsample: the FASTQs may already have been dropped
    log "[$s] counting K-MetStat barcodes"
    kmet_barcodes | cut -f2 > "$out.patterns"
    for r in 1 2; do
        fq="$(fastq_in "$1" "$r")"
        [[ -f "$fq" ]] || die "$s: FASTQ not found ($fq)"
        gzip -cdf "$fq" | { LC_ALL=C grep -oF -f "$out.patterns" || [[ $? == 1 ]]; } \
            | LC_ALL=C sort | uniq -c > "$out.R$r"
    done
    kmet_barcodes | awk -F'\t' -v OFS='\t' -v r1="$out.R1" -v r2="$out.R2" '
        BEGIN {
            while ((getline l < r1) > 0) { split(l, a, " "); c1[a[2]] = a[1] }
            while ((getline l < r2) > 0) { split(l, a, " "); c2[a[2]] = a[1] }
            print "mark", "barcode", "R1", "R2", "total"
        }
        { print $1, $2, c1[$2] + 0, c2[$2] + 0, c1[$2] + c2[$2] }' > "$out.tmp"
    mv "$out.tmp" "$out"
    rm -f "$out.patterns" "$out.R1" "$out.R2"
}

# bowtie2 | fixmate | sort | markdup  ->  indexed BAM with duplicates marked (flag 1024),
# not removed: all.bam and the counts drop or keep them per assay
align_dedup() {   # align_dedup <index> <r1> <r2> <out.bam> <qc prefix> <sample> [extra bowtie2 args]
    local index="$1" r1="$2" r2="$3" out="$4" qc="$5" s="$6"; shift 6
    bowtie2 --very-sensitive --end-to-end -X "$MAX_FRAG" --no-mixed --no-discordant --dovetail \
            -p "$THREADS" -x "$index" -1 "$r1" -2 "$r2" \
            --rg-id "$s" --rg "SM:$s" --rg "PL:ILLUMINA" "$@" \
            2> "$OUTDIR/qc/${s}.${qc}.txt" \
        | samtools fixmate -m -u -@ 4 - - \
        | samtools sort -u -@ 4 -m 2G -T "$out.sorttmp" - \
        | samtools markdup -s -f "$OUTDIR/qc/${s}.markdup${qc#bowtie2}.txt" -@ 4 - "$out.tmp.bam"
    mv "$out.tmp.bam" "$out"
    samtools index -@ "$THREADS" "$out"
}

align_sample() {   # align_sample <i>
    local s="${S_NAME[$1]}"
    local t1="$OUTDIR/trimmed/${s}_R1.fastq.gz" t2="$OUTDIR/trimmed/${s}_R2.fastq.gz"
    local dedup all spk un="$OUTDIR/bam/${s}.nonhuman_R%.fastq.gz"
    dedup="$(bam "$s" dedup)"; all="$(bam "$s" all)"; spk="$(bam "$s" spikein)"
    local un1="${un/\%/1}" un2="${un/\%/2}"

    # Human alignment is (re)done when forced, when there is neither a dedup BAM nor an
    # analysis BAM (dedup.bam is deleted after use unless KEEP_DEDUP=1), or when the
    # spike-in BAM is missing and the non-human pairs it needs were already cleaned up.
    local redo=0
    if [[ "$FORCE" == 1 ]]; then redo=1
    elif [[ ! -s "$dedup" && ! -s "$all" ]]; then redo=1
    elif uses_s2 "$1" && [[ ! -s "$spk" && ! -s "$un2" ]]; then redo=1
    fi
    local amode="$OUTDIR/qc/$s.align.txt"
    if (( redo )); then
        log "[$s] bowtie2 --dovetail -> $(basename "$HS_INDEX") -> markdup"
        local un_opt=()
        uses_s2 "$1" && un_opt=(--un-conc-gz "$un")
        align_dedup "$HS_INDEX" "$t1" "$t2" "$dedup" bowtie2 "$s" ${un_opt[@]+"${un_opt[@]}"}
        echo "$ALIGN_MODE" > "$amode"
        rm -f "$spk" "$spk.bai"   # its pairs come from this alignment
    elif [[ "$(cat "$amode" 2>/dev/null)" != "$ALIGN_MODE" ]]; then
        # BAMs from v1.0: no --dovetail, duplicates removed during alignment
        if keeps_dups "$1"; then
            die "[$s] is a cutrun sample, but its BAMs come from an older pipeline version that removed duplicates and did not use --dovetail - delete bam/$s.* and rerun preprocess"
        fi
        warn "[$s] BAMs come from an older pipeline version (no --dovetail, duplicates removed) - fine for ChIP; delete bam/$s.* and rerun preprocess to realign"
    fi

    if uses_s2 "$1" && need "$spk"; then
        [[ -s "$un2" ]] || die "[$s] the pairs not aligned to human are gone - delete bam/$s.* and rerun preprocess"
        log "[$s] bowtie2 --dovetail non-human pairs -> $(basename "$DM_INDEX") -> markdup"
        align_dedup "$DM_INDEX" "$un1" "$un2" "$spk" bowtie2_spikein "$s"
    fi
    if [[ -s "$spk" ]] || ! uses_s2 "$1"; then rm -f "$un1" "$un2"; fi
    return 0
}

# filter_sample <i>: analysis BAM = proper pairs on the kept human contigs, any MAPQ,
# duplicates dropped (chip) or kept (cutrun). The assay it was cut for is kept in
# <all.bam>.assay; a changed assay recuts it from dedup.bam.
filter_sample() {
    local i="$1" s="${S_NAME[$1]}" out excl old
    out="$(bam "$s" all)"
    old="$(cat "$out.assay" 2>/dev/null || echo chip)"   # all.bam from v1.0: duplicates dropped
    if ! need "$out" && [[ "$old" == "${S_ASSAY[$i]}" ]]; then return 0; fi
    if [[ ! -s "$(bam "$s" dedup)" ]]; then
        [[ -s "$out" ]] && die "[$s] all.bam was made for assay $old, the sample sheet now says ${S_ASSAY[$i]}, and dedup.bam was deleted (KEEP_DEDUP=0) - delete bam/$s.* and rerun preprocess"
        die "[$s] $(bam "$s" dedup) missing - rerun preprocess with --force"
    fi
    [[ -s "$out" && "$old" != "${S_ASSAY[$i]}" ]] \
        && warn "[$s] assay changed ($old -> ${S_ASSAY[$i]}): all.bam is recut; rerun bigwig, plots and diff with --force"
    excl="$(sam_exclude "$i")"
    log "[$s] analysis BAM (proper pairs, all MAPQ, chrY dropped: $DROP_CHRY, duplicates $(keeps_dups "$i" && echo kept || echo dropped))"
    samtools view -@ "$THREADS" -b -f 2 -F "$excl" -o "$out.tmp" "$(bam "$s" dedup)" "${HS_CONTIGS[@]}"
    mv "$out.tmp" "$out"
    samtools index -@ "$THREADS" "$out"
    echo "${S_ASSAY[$i]}" > "$out.assay"
}

# count_species <i>: unique fragments (read 1 of proper pairs) per genome, plus the
# K-MetStat barcode reads: all of them, and for a ChIP those of its antibody's target
# nucleosome. Written to qc/<name>.spikein.txt in the columns of the current spike-in
# mode (NA otherwise); the BAM counts are reused while their BAM is older than the file.
count_species() {
    local i="$1" s="${S_NAME[$1]}" out="$OUTDIR/qc/${S_NAME[$1]}.spikein.txt"
    local hs="" dm=NA ka=NA kt=NA old_dm="" target
    if [[ -s "$out" ]] && ! need_from "$out" "$(bam "$s" all)"; then
        read -r hs old_dm < <(awk 'NR == 2 { print $1, $2 }' "$out")
    fi
    # all.bam = proper pairs on the kept human contigs, so with -q this is the same count
    # as from dedup.bam, and it still works after dedup.bam has been deleted
    [[ "$hs" =~ ^[0-9]+$ ]] \
        || hs=$(samtools view -@ "$THREADS" -c -f 66 -F "$(sam_exclude "$i")" -q "$MIN_MAPQ" "$(bam "$s" all)")
    if uses_s2 "$i"; then
        if [[ "$old_dm" =~ ^[0-9]+$ && ! "$(bam "$s" spikein)" -nt "$out" ]]; then
            dm="$old_dm"
        else
            dm=$(samtools view -@ "$THREADS" -c -f 66 -F "$(sam_exclude "$i")" -q "$MIN_MAPQ" "$(bam "$s" spikein)")
            (( dm >= MIN_SPIKE_READS )) || warn "[$s] only $dm unique spike-in fragments (< $MIN_SPIKE_READS)"
        fi
    fi
    if uses_kmet "$i"; then
        local kf="$OUTDIR/qc/$s.kmetstat.tsv"
        [[ -s "$kf" ]] || die "[$s] $kf missing - rerun preprocess"
        ka=$(awk -F'\t' 'NR > 1 { n += $5 } END { print n + 0 }' "$kf")
        target=""
        [[ "${S_ROLE[$i]}" == chip ]] && target="$(kmet_target "${S_AB[$i]}")"
        if [[ -n "$target" ]]; then
            kt=$(awk -F'\t' -v m="$target" 'NR > 1 && $1 == m { n += $5 } END { print n + 0 }' "$kf")
            (( kt >= MIN_KMETSTAT_READS )) || warn "[$s] only $kt $target barcode reads (< $MIN_KMETSTAT_READS)"
        fi
    fi
    printf "hs_fragments\tdm_fragments\tkmet_reads\tkmet_target_reads\n%s\t%s\t%s\t%s\n" \
        "$hs" "$dm" "$ka" "$kt" > "$out"
}

# --CHM13 1: positional read set. Reads match the reference exactly, so a read that
# contains a KMER_K-mer occurring once in CHM13 can only come from that one place.
# Every read of all.bam is looked up in KMER_DB (meryl-lookup -include) and a pair is
# kept in <name>.kmer.bam when either mate contains such a k-mer (the other mate is
# anchored by the pair). Reads with a sequencing error inside every unique k-mer they
# cover are lost, which only makes the set more conservative.
kmer_sample() {   # kmer_sample <i>
    [[ "$CHM13" == 1 ]] || return 0
    local s="${S_NAME[$1]}" out all tmp
    out="$(bam "$s" kmer)"; all="$(bam "$s" all)"; tmp="$OUTDIR/bam/$s.kmer_tmp"
    need_from "$out" "$all" || return 0
    [[ -d "$KMER_DB" ]] || die "k-mer database $KMER_DB missing - run the reference step with --CHM13 1"
    log "[$s] single-copy ${KMER_K}-mer filter (meryl-lookup)"
    # all reads of all.bam, both mates, names without /1 /2
    samtools fastq -@ "$THREADS" -n -F 0x900 "$all" 2> /dev/null | gzip -c > "$tmp.reads.fq.gz"
    meryl-lookup -include -sequence "$tmp.reads.fq.gz" -mers "$KMER_DB" -output "$tmp.hit.fq" \
        > "$OUTDIR/logs/$s.meryl-lookup.log" 2>&1 \
        || die "[$s] meryl-lookup failed, see $OUTDIR/logs/$s.meryl-lookup.log"
    awk 'NR % 4 == 1 { n = substr($1, 2); print n }' "$tmp.hit.fq" | sort -u > "$tmp.names"
    samtools view -@ "$THREADS" -b -N "$tmp.names" -o "$out.tmp" "$all"
    mv "$out.tmp" "$out"
    samtools index -@ "$THREADS" "$out"
    log "[$s] k-mer read set: $(wc -l < "$tmp.names") read pairs with a single-copy ${KMER_K}-mer"
    rm -f "$tmp.reads.fq.gz" "$tmp.hit.fq" "$tmp.names"
}

# KEEP_DEDUP=0: dedup.bam is only needed to cut all.bam, so drop it once that and the
# counts exist (all later steps read all.bam)
cleanup_dedup() {   # cleanup_dedup <i>
    [[ "$KEEP_DEDUP" == 1 ]] && return 0
    local s="${S_NAME[$1]}" dedup
    dedup="$(bam "$s" dedup)"
    [[ -s "$dedup" && -s "$(bam "$s" all)" && -s "$OUTDIR/qc/$s.spikein.txt" ]] || return 0
    log "[$s] removing dedup.bam (KEEP_DEDUP=0)"
    rm -f "$dedup" "$dedup.bai"
}

step_preprocess() {
    load_contigs
    [[ -x "$CUTADAPT" ]] || die "cutadapt not executable at $CUTADAPT"
    [[ "$TEST" == 1 || -n "${SUBSAMPLE_READS:-}" ]] && mkdir -p "$OUTDIR/subsampled"
    local i
    for i in "${!S_NAME[@]}"; do
        subsample_sample "$i"
        kmetstat_sample "$i"
        trim_sample "$i"
        drop_subsample "$i"
        align_sample "$i"
        filter_sample "$i"
        kmer_sample "$i"
        count_species "$i"
        cleanup_dedup "$i"
    done
}
