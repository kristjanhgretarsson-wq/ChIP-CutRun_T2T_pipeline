# =============================================================================
# Step "diff": DESeq2 per CenSat unit, every condition vs REF_CONDITION per antibody.
#   diff/<set>/featureCounts_<region set>.txt  raw featureCounts output (+ .summary)
#   diff/<set>/counts.tsv                       fragments per unit x sample
#   diff/<set>/<norm>/<ab>_<trt>_vs_<ref>_{array,class}.tsv, _heatmap, _forest,
#                     _lfc_by_class, _MA, _size_factors.tsv, summary.tsv
#   <norm> = library always, and spikein too with a spike-in (same analysis, same figures)
# Counting: featureCounts on the read-set BAMs, read pairs counted as one fragment
# (-p --countReadPairs). Units are SAF meta-features (all pieces of a unit summed);
# a fragment overlapping two units of the same set goes to the one it overlaps most
# (--largestOverlap). Region sets overlap (a CDR lies inside its HOR), so each set
# is counted separately and a CDR fragment also counts for its HOR.
# Size factors come from qc/scale_factors.tsv: 1 / spike_factor (spikein) or
# 1 / cpm_factor (library).
# =============================================================================

# pieces (0-based BED-like: chrom start end unit) -> SAF (1-based, inclusive)
pieces_to_saf() {   # pieces_to_saf <pieces.tsv> <out.saf>
    awk -F'\t' -v OFS='\t' 'BEGIN { print "GeneID", "Chr", "Start", "End", "Strand" }
                            { print $4, $1, $2 + 1, $3, "+" }' "$1" > "$2"
}

# featureCounts tables of all region sets -> one unit x sample matrix
merge_featurecounts() {   # merge_featurecounts <out.tsv> <featureCounts txt...>
    local out="$1"; shift
    {
        printf "unit"; printf "\t%s" "${S_NAME[@]}"; printf "\n"
        awk -F'\t' -v OFS='\t' '/^#/ || $1 == "Geneid" { next }
            { l = $1; for (i = 7; i <= NF; i++) l = l OFS $i; print l }' "$@"
    } > "$out"
}

step_diff() {
    ensure_regions
    [[ -x "$FEATURECOUNTS" ]] || die "featureCounts not executable at $FEATURECOUNTS (set FEATURECOUNTS in the config)"
    [[ " ${S_COND[*]} " == *" $REF_CONDITION "* ]] || { warn "no '$REF_CONDITION' samples - skipping diff"; return 0; }
    (( ${#CONDITIONS[@]} > 1 )) || { warn "only one condition - nothing to compare, skipping diff"; return 0; }

    # Normalizations to run; each gets the same analysis and figures in diff/<set>/<norm>/.
    #   auto    : library, plus spikein when --spikeIN (s2, kmetstat) gives every ChIP a spike factor
    #   both    : library and spikein (spikein must be possible)
    #   library / spikein : only that one
    local norms=() norm
    case "$DIFF_NORM" in
        auto)
            norms=(library)
            if spike_ok; then norms+=(spikein)
            elif [[ "$SPIKE_IN" == 1 ]]; then
                warn "--spikeIN $SPIKEIN but no spike-in DESeq2 (library size only): $(spike_problem)"
            fi ;;
        both)    norms=(library spikein) ;;
        library) norms=(library) ;;
        spikein) norms=(spikein) ;;
        *)       die "unknown DIFF_NORM '$DIFF_NORM' (auto, both, library or spikein)" ;;
    esac
    if [[ " ${norms[*]} " == *" spikein "* ]] && ! spike_ok; then
        die "spike-in DESeq2 not possible: $(spike_problem)"
    fi
    log "DESeq2 normalizations: ${norms[*]}"

    local set rs dir s saf fc tables
    for set in $READ_SETS; do
        dir="$OUTDIR/diff/$set"; mkdir -p "$dir"
        local bams=(); for s in "${S_NAME[@]}"; do bams+=("$(bam "$s" "$set")"); done
        tables=()
        for rs in "${REGION_SETS[@]}"; do
            [[ -s "$(set_pieces "$rs")" ]] || continue
            saf="$dir/units_$rs.saf"; fc="$dir/featureCounts_$rs.txt"
            tables+=("$fc")
            need "$fc" || continue
            pieces_to_saf "$(set_pieces "$rs")" "$saf"
            log "featureCounts $rs units, ${#bams[@]} samples ($set reads)"
            "$FEATURECOUNTS" -F SAF -a "$saf" -o "$fc.tmp" -p --countReadPairs -B -C \
                --largestOverlap -T "$THREADS" "${bams[@]}" \
                > "$OUTDIR/logs/featureCounts.$set.$rs.log" 2>&1 \
                || die "featureCounts failed ($set, $rs), see $OUTDIR/logs/featureCounts.$set.$rs.log"
            mv "$fc.tmp" "$fc"; mv "$fc.tmp.summary" "$fc.summary"
        done
        (( ${#tables[@]} > 0 )) || die "no region sets to count - run the regions step first"
        merge_featurecounts "$dir/counts.tsv" "${tables[@]}"

        for norm in "${norms[@]}"; do
            log "DESeq2 per CenSat unit ($set reads, $norm normalization)"
            run_r censat_diff.R "$OUTDIR/logs/censat_diff.$set.$norm.log" \
                "counts=$dir/counts.tsv" "units=$UNITS" "meta=$OUTDIR/qc/sample_meta.tsv" \
                "factors=$FACTORS" "outdir=$dir/$norm" "readset=$set" "ref=$REF_CONDITION" \
                "conditions=$(join_by , "${CONDITIONS[@]}")" "norm=$norm" "alpha=$DIFF_ALPHA" \
                "offsets=$OUTDIR/qc/background_offsets.tsv" \
                || warn "censat_diff.R failed ($set, $norm), see $OUTDIR/logs/censat_diff.$set.$norm.log"
        done
    done
}
