# =============================================================================
# Step "reference": checks the premade bowtie2 indexes (HS_INDEX, DM_INDEX) and
# the region BEDs, and writes the human contig list used by every later step.
#   reference/hs_contigs.txt   contigs kept in the read sets (chrY dropped if DROP_CHRY=1)
#   reference/dm_contigs.txt   spike-in contigs (for the log)
#   KMER_DB                    --CHM13 1: single-copy k-mer database (meryl), built once
# =============================================================================

# bed_chroms_ok <bed> <label>: warn when the BED's chromosomes are not in the index
bed_chroms_ok() {
    [[ -s "$1" ]] || die "$2 BED not found: $1"
    local missing
    missing=$(tr -d '\r' < "$1" | awk -F'\t' '!/^(track|browser|#)/ && NF >= 3 { print $1 }' | sort -u \
              | grep -vxF -f "$OUTDIR/reference/hs_all_contigs.txt" || true)
    [[ -z "$missing" ]] || warn "$2 BED has chromosomes not in $HS_INDEX: $(echo $missing | head -c 200)"
}

step_reference() {
    mkdir -p "$OUTDIR/reference"
    index_exists "$HS_INDEX" || die "human bowtie2 index not found: $HS_INDEX(.1.bt2)"
    if [[ "$SPIKE_S2" == 1 ]]; then
        index_exists "$DM_INDEX" || die "spike-in bowtie2 index not found: $DM_INDEX(.1.bt2)"
    fi

    if need "$HS_CONTIGS_FILE"; then
        log "Reading contig names from $(basename "$HS_INDEX")"
        bowtie2-inspect -n "$HS_INDEX" | awk '{ print $1 }' > "$OUTDIR/reference/hs_all_contigs.txt"
        if [[ "$DROP_CHRY" == 1 ]]; then
            grep -vx 'chrY' "$OUTDIR/reference/hs_all_contigs.txt" > "$HS_CONTIGS_FILE" || true
        else
            cp "$OUTDIR/reference/hs_all_contigs.txt" "$HS_CONTIGS_FILE"
        fi
        if [[ "$SPIKE_S2" == 1 ]]; then
            bowtie2-inspect -n "$DM_INDEX" | awk '{ print $1 }' > "$OUTDIR/reference/dm_contigs.txt"
        fi
    fi
    [[ -s "$HS_CONTIGS_FILE" ]] || die "no contigs read from $HS_INDEX"
    log "Human index: $HS_INDEX ($(wc -l < "$HS_CONTIGS_FILE") contigs used$([[ "$DROP_CHRY" == 1 ]] && echo ', chrY dropped'))"
    [[ "$SPIKE_S2" == 1 ]] && log "Spike-in index: $DM_INDEX ($(wc -l < "$OUTDIR/reference/dm_contigs.txt") contigs)"

    bed_chroms_ok "$HOR_BED" "Active HOR"
    [[ "$USE_CDR" == 1 ]] && bed_chroms_ok "$CDR_BED" "CDR"
    [[ "$CHM13" == 1 ]] && build_kmer_db
    return 0
}

# --CHM13 1: meryl database of canonical KMER_K-mers that occur exactly once in the
# human index (both strands counted, so a k-mer and its reverse complement elsewhere
# don't count as single-copy). Built once at KMER_DB and reused by later projects.
build_kmer_db() {
    if [[ -d "$KMER_DB" && "$FORCE" != 1 ]]; then
        log "Single-copy ${KMER_K}-mer database: $KMER_DB"
        return 0
    fi
    local fa="$CHM13_FASTA" tmp="${KMER_DB%.meryl}.all.tmp.meryl"
    if [[ -z "$fa" ]]; then
        fa="$OUTDIR/reference/$(basename "$HS_INDEX").fa"
        if need "$fa"; then
            log "Extracting the human FASTA from the bowtie2 index (bowtie2-inspect)"
            bowtie2-inspect "$HS_INDEX" > "$fa.tmp" && mv "$fa.tmp" "$fa"
        fi
    fi
    [[ -s "$fa" ]] || die "FASTA for the k-mer database not found: $fa"
    mkdir -p "$(dirname "$KMER_DB")"
    log "Counting ${KMER_K}-mers in $(basename "$fa") with meryl (memory ${KMER_MEMORY} GB, takes a while)"
    rm -rf "$tmp" "$KMER_DB.tmp"
    meryl count k="$KMER_K" threads="$THREADS" memory="$KMER_MEMORY" "$fa" output "$tmp" \
        > "$OUTDIR/logs/meryl_count.log" 2>&1 || die "meryl count failed, see $OUTDIR/logs/meryl_count.log"
    meryl equal-to 1 "$tmp" output "$KMER_DB.tmp" \
        > "$OUTDIR/logs/meryl_single.log" 2>&1 || die "meryl equal-to failed, see $OUTDIR/logs/meryl_single.log"
    rm -rf "$KMER_DB"; mv "$KMER_DB.tmp" "$KMER_DB"; rm -rf "$tmp"
    [[ -z "$CHM13_FASTA" ]] && rm -f "$fa"
    log "Single-copy ${KMER_K}-mer database written: $KMER_DB"
}
