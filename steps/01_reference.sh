# =============================================================================
# Step "reference": checks the premade bowtie2 indexes (HS_INDEX, DM_INDEX) and
# the region BEDs, and writes the human contig list used by every later step.
#   reference/hs_contigs.txt   contigs kept in the read sets (chrY dropped if DROP_CHRY=1)
#   reference/dm_contigs.txt   spike-in contigs (for the log)
#   KMER_DB                    --CHM13 1: single-copy k-mer database (meryl), built once
# =============================================================================

# bed_chroms_ok <bed> <label>: warn when the BED's chromosomes are not in the index
bed_chroms_ok() {
    [[ -n "$1" ]] || die "$2 BED is not set for --genome $GENOME - set ${3:-its path} in config.sh (chromosome names as in $HS_INDEX)"
    [[ -s "$1" ]] || die "$2 BED not found: $1"
    local all missing
    all=$(tr -d '\r' < "$1" | awk -F'\t' '!/^(track|browser|#)/ && NF >= 3 { print $1 }' | sort -u)
    missing=$(grep -vxF -f "$OUTDIR/reference/hs_all_contigs.txt" <<< "$all" || true)
    [[ "$missing" != "$all" ]] \
        || die "$2 BED $1 has none of the contig names of $HS_INDEX (e.g. $(head -n 2 "$OUTDIR/reference/hs_all_contigs.txt" | tr '\n' ' ')) - it was made for another assembly or naming"
    [[ -z "$missing" ]] || warn "$2 BED has chromosomes not in $HS_INDEX: $(echo $missing | head -c 200)"
    return 0
}

# Diploid genome: contig -> chromosome from the FASTA descriptions kept in the index
# ("CM...1 Homo sapiens isolate RPE-1 chromosome 1, ..." -> chr1), else the contig name
# without HAPLOTYPE_SUFFIX (chr1_MATERNAL -> chr1), else the contig itself (e.g. chrM).
# CONTIG_MAP (two columns, contig chromosome) is used first where it lists the contig.
write_contig_chrom() {   # write_contig_chrom <bowtie2-inspect -n output>
    local map="${CONTIG_MAP:-}"
    if [[ -n "$map" ]]; then
        [[ -s "$map" ]] || die "CONTIG_MAP not found: $map"
        log "Contig -> chromosome map: $map"
    fi
    awk -v OFS='\t' -v suf="$HAPLOTYPE_SUFFIX" -v map="$map" '
        BEGIN { if (map != "") while ((getline l < map) > 0) { gsub(/\r/, "", l); n = split(l, f, /[ \t]+/)
                                                            if (n >= 2 && f[1] != "") cm[f[1]] = f[2] } }
        NF { c = $1; m = c
             if (c in cm) m = cm[c]
             else if (match($0, /[Cc]hromosome[ \t]+[0-9XYxy]+([ \t,;]|$)/)) {
                 t = substr($0, RSTART, RLENGTH); sub(/^[Cc]hromosome[ \t]+/, "", t); sub(/[ \t,;]$/, "", t)
                 m = "chr" toupper(t)
             } else if (suf != "") sub("(" suf ")$", "", m)
             print c, m }' "$1" > "$CONTIG_CHROM_FILE.tmp"
    mv "$CONTIG_CHROM_FILE.tmp" "$CONTIG_CHROM_FILE"
    local n_c n_m
    n_c=$(wc -l < "$CONTIG_CHROM_FILE")
    n_m=$(awk -F'\t' '$1 != $2 { m[$2]++ } END { n = 0; for (k in m) if (m[k] > 1) n++; print n }' "$CONTIG_CHROM_FILE")
    log "Diploid genome: $n_c contigs, $n_m chromosomes with two haplotype copies merged ($CONTIG_CHROM_FILE)"
    (( n_m > 0 )) || warn "no haplotype pairs found in the contig names of $HS_INDEX - nothing is merged; check $CONTIG_CHROM_FILE"
    awk -F'\t' '{ n[$2]++ } END { for (k in n) if (n[k] > 2) print k }' "$CONTIG_CHROM_FILE" | sort -V | {
        local l; while read -r l; do warn "chromosome $l has more than two contigs in $HS_INDEX"; done; }
    return 0
}

step_reference() {
    mkdir -p "$OUTDIR/reference"
    index_exists "$HS_INDEX" || die "human bowtie2 index not found: $HS_INDEX(.1.bt2)"
    if [[ "$SPIKE_S2" == 1 ]]; then
        index_exists "$DM_INDEX" || die "spike-in bowtie2 index not found: $DM_INDEX(.1.bt2)"
    fi

    echo "$GENOME" > "$GENOME_FILE"
    if need "$HS_CONTIGS_FILE" || { [[ "$DIPLOID" == 1 ]] && need "$CONTIG_CHROM_FILE"; }; then
        log "Reading contig names from $(basename "$HS_INDEX")"
        bowtie2-inspect -n "$HS_INDEX" | tr -d '\r' > "$OUTDIR/reference/hs_names.txt"
        awk '{ print $1 }' "$OUTDIR/reference/hs_names.txt" > "$OUTDIR/reference/hs_all_contigs.txt"
        if [[ "$DIPLOID" == 1 ]]; then write_contig_chrom "$OUTDIR/reference/hs_names.txt"; fi
        if [[ "$DROP_CHRY" == 1 && "$DIPLOID" == 1 ]]; then
            # every contig of chromosome Y (by the contig -> chromosome map)
            awk -F'\t' '$2 != "chrY" { print $1 }' "$CONTIG_CHROM_FILE" > "$HS_CONTIGS_FILE"
        elif [[ "$DROP_CHRY" == 1 ]]; then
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

    bed_chroms_ok "$HOR_BED" "Active HOR" HOR_BED
    if [[ "$GENOME" == rpe1 ]]; then log "Genome rpe1: no CenSat, regions are the active HOR arrays only"
    elif [[ -s "$CENSAT_BED" || -z "$CENSAT_URL" ]]; then bed_chroms_ok "$CENSAT_BED" "CenSat" CENSAT_BED; fi
    [[ "$USE_CDR" == 1 ]] && bed_chroms_ok "$CDR_BED" "CDR" CDR_BED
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
