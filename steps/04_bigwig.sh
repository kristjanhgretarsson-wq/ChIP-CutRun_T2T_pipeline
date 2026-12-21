# =============================================================================
# Step "bigwig": per read set, in bigwig/<set>/
#   <name>.CPM.bw                     every sample, counts per million (deepTools CPM)
#   <name>.log2ratio.readCount.bw     ChIPs, log2(ChIP/input), equal total reads; for a broad
#                                     mark 0 = genome average, so background is negative
#   <name>.log2ratio.centered.bw      ChIPs, log2(ChIP/input) with the ChIP scaled so its
#                                     background equals the input: 0 = background (see below)
#   <name>.spikein.bw                 ChIPs, x spike_factor (input-corrected spike-in, geometric
#                                     mean 1 over ChIPs, so ~ raw coverage scale)
#   <name>.log2ratio.spikein.bw       ChIPs, log2(ChIP x spike_factor / input CPM)
# Spike-in tracks are made only when every ChIP has a spike factor (see step qc).
# A ChIP without an input (input "-", e.g. CUT&RUN) gets only CPM.bw and spikein.bw.
#
# Background for the centered track (scripts/center_log2.py), per ChIP:
#   windows            = BG_WINDOW bp, the 1 kb bins of the CPM tracks summed
#   well-mappable      = input CPM >= BG_MIN_INPUT_FRAC x median input CPM
#   background windows = the BG_QUANTILE fraction of those with the lowest ChIP CPM
#                        (chosen on the even bins of each window)
#   offset             = log2(sum ChIP CPM / sum input CPM) over the background windows
#                        (measured on the odd bins, so choosing low windows can't bias it)
#   centered           = bamCompare log2((ChIP x s + 1) / (input + 1)),
#                        s = 2^-offset x cpm_ChIP / cpm_input
# The ChIP is scaled to the input's raw-count level in the background BEFORE the
# pseudocount is added. (Subtracting the offset from the readCount track instead does
# not work: at 1 kb its background is floored by the pseudocount, e.g. log2(1/3), far
# above a true background of ~log2(1/16), so the background would end up well above 0.)
# Offsets per sample: qc/background_offsets.tsv
# =============================================================================

BW_COMMON=(--binSize "$BIN_SIZE" --extendReads --minMappingQuality 0 -p "$THREADS")

# Scaled bigWigs record the factor they were made with in <bw>.factor; a different
# factor (e.g. after the qc step recomputed the spike factors) means rebuild.
need_scaled() {   # need_scaled <bw> <factor string>
    need "$1" && return 0
    [[ "$(cat "$1.factor" 2>/dev/null)" != "$2" ]]
}

# Track names used by the downstream steps
signal_track()   { echo log2ratio.centered; }
coverage_track() { if spike_ok; then echo spikein; else echo CPM; fi; }

step_bigwig() {
    [[ -s "$FACTORS" ]] || die "$FACTORS missing - run the qc step first"
    local set i s dir out sf in_sf input f
    local use_spike=0; spike_ok && use_spike=1
    [[ "$SPIKE_IN" == 1 && "$use_spike" == 0 ]] && warn "no spike-in tracks: $(spike_problem)"

    for set in $READ_SETS; do
        dir="$(bw_dir "$set")"; mkdir -p "$dir"
        for i in "${!S_NAME[@]}"; do
            s="${S_NAME[$i]}"
            out="$dir/$s.CPM.bw"
            if need "$out"; then
                log "[$s] bamCoverage CPM ($set)"
                bamCoverage -b "$(bam "$s" "$set")" -o "$out" --normalizeUsing CPM "${BW_COMMON[@]}" \
                    > "$OUTDIR/logs/$s.$set.CPM.log" 2>&1
            fi
            [[ "${S_ROLE[$i]}" == chip ]] || continue
            input="${S_INPUT[$i]}"

            out="$dir/$s.log2ratio.readCount.bw"
            if has_input "$i" && need "$out"; then
                log "[$s] bamCompare log2 vs $input, readCount ($set)"
                bamCompare -b1 "$(bam "$s" "$set")" -b2 "$(bam "$input" "$set")" -o "$out" \
                    --operation log2 --pseudocount 1 --scaleFactorsMethod readCount "${BW_COMMON[@]}" \
                    > "$OUTDIR/logs/$s.$set.log2ratio.readCount.log" 2>&1
            fi

            [[ "$use_spike" == 1 ]] && has_spike "$i" || continue   # spikein none: CPM only
            sf="$(factor "$s" "$set" spike_factor)"
            in_sf="$(factor "$input" "$set" cpm_factor)"
            out="$dir/$s.spikein.bw"
            if need_scaled "$out" "$sf"; then
                log "[$s] bamCoverage spike-in x $sf ($set)"
                bamCoverage -b "$(bam "$s" "$set")" -o "$out" --scaleFactor "$sf" "${BW_COMMON[@]}" \
                    > "$OUTDIR/logs/$s.$set.spikein.log" 2>&1
                echo "$sf" > "$out.factor"
            fi
            has_input "$i" || continue
            out="$dir/$s.log2ratio.spikein.bw"
            if need_scaled "$out" "${sf}:${in_sf}"; then
                log "[$s] bamCompare log2 vs $input, spike-in ($set)"
                bamCompare -b1 "$(bam "$s" "$set")" -b2 "$(bam "$input" "$set")" -o "$out" \
                    --operation log2 --pseudocount 1 --scaleFactorsMethod None \
                    --scaleFactors "${sf}:${in_sf}" "${BW_COMMON[@]}" \
                    > "$OUTDIR/logs/$s.$set.log2ratio.spikein.log" 2>&1
                echo "${sf}:${in_sf}" > "$out.factor"
            fi
        done

        # Centered track: second pass, because it needs the input's CPM track and the
        # input may come after its ChIP in the sample sheet
        for i in "${!S_NAME[@]}"; do
            [[ "${S_ROLE[$i]}" == chip ]] && has_input "$i" || continue
            s="${S_NAME[$i]}"; input="${S_INPUT[$i]}"
            out="$dir/$s.log2ratio.centered.bw"
            local clog="$OUTDIR/logs/$s.$set.log2ratio.centered.log"
            # method + settings recorded in <bw>.factor: tracks centered differently are redone
            local method="$BG_METHOD ses=$SES_SAMPLE_LENGTH/$SES_SAMPLES ncis=$BG_WINDOW/$BG_QUANTILE/$BG_MIN_INPUT_FRAC skip=$BG_SKIP_CHROMS"
            if ! need_from "$out" "$(bam "$s" "$set")" "$(bam "$input" "$set")" "$dir/$s.CPM.bw" "$dir/$input.CPM.bw" \
                    && ! need_scaled "$out" "$method"; then
                log "[$s] centered track up to date ($set; made with: $(cat "$out.factor"))"
                continue
            fi

            # NCIS-style background ratio, always: offsets table, DESeq2 enrichment panel,
            # and the scale factor when NCIS is used for the track
            log "[$s] background level, NCIS-style ($set)"
            python "$PIPELINE_DIR/scripts/center_log2.py" \
                --chip-cpm "$dir/$s.CPM.bw" --input-cpm "$dir/$input.CPM.bw" --offset-out "$out.offset.tsv" \
                --bin "$BIN_SIZE" --window "$BG_WINDOW" --quantile "$BG_QUANTILE" \
                --min-input-frac "$BG_MIN_INPUT_FRAC" --skip-chroms "$(bg_skip_contigs)" \
                > "$clog" 2>&1 || die "[$s] background estimate failed, see $clog"

            local used="$BG_METHOD"
            if [[ "$used" == ses ]]; then
                # deepTools SES (Diaz et al. 2012): scale factor from the lowest-signal part of
                # the genome, with sampling sized for low-depth libraries
                log "[$s] bamCompare log2 vs $input, SES ($set)"
                if ! bamCompare -b1 "$(bam "$s" "$set")" -b2 "$(bam "$input" "$set")" -o "$out" \
                        --operation log2 --pseudocount 1 --scaleFactorsMethod SES \
                        --sampleLength "$SES_SAMPLE_LENGTH" --numberOfSamples "$SES_SAMPLES" \
                        "${BW_COMMON[@]}" >> "$clog" 2>&1; then
                    warn "[$s] SES failed (see $clog); using NCIS-style background scaling instead"
                    used=ncis
                fi
            fi
            if [[ "$used" == ncis ]]; then
                # NCIS-style (Liang & Keles 2012): ChIP scaled to the input's raw counts in its
                # background before the pseudocount: s = 2^-offset x cpm_ChIP / cpm_input
                local off cc ci s1
                off="$(awk -F'\t' 'NR == 2 { print $1 }' "$out.offset.tsv")"
                cc="$(factor "$s" "$set" cpm_factor)"; ci="$(factor "$input" "$set" cpm_factor)"
                s1="$(awk -v o="$off" -v cc="$cc" -v ci="$ci" 'BEGIN { printf "%.6g", 2 ^ (-o) * cc / ci }')"
                log "[$s] bamCompare log2 vs $input, NCIS-style x $s1 (offset $off) ($set)"
                bamCompare -b1 "$(bam "$s" "$set")" -b2 "$(bam "$input" "$set")" -o "$out" \
                    --operation log2 --pseudocount 1 --scaleFactorsMethod None \
                    --scaleFactors "${s1}:1" "${BW_COMMON[@]}" >> "$clog" 2>&1 \
                    || die "[$s] bamCompare (centered) failed, see $clog"
            fi
            echo "$used" > "$out.used"
            echo "$method" > "$out.factor"
        done
    done

    # Background offsets of all centered tracks, one table
    local off="$OUTDIR/qc/background_offsets.tsv"
    {
        printf "name\tset\toffset_log2\tbackground_windows\tmappable_windows\ttrack_method\n"
        for set in $READ_SETS; do
            for i in "${!S_NAME[@]}"; do
                [[ "${S_ROLE[$i]}" == chip ]] || continue
                s="${S_NAME[$i]}"
                f="$(bw_dir "$set")/$s.log2ratio.centered.bw.offset.tsv"
                if [[ -s "$f" ]]; then
                    awk -F'\t' -v OFS='\t' -v s="$s" -v set="$set" -v m="$(cat "${f%.offset.tsv}.used" 2>/dev/null || echo ncis)" \
                        'NR == 2 { print s, set, $1, $2, $3, m }' "$f"
                fi
            done
        done
    } > "$off"
    log "Background levels (NCIS-style log2 ChIP/input) and centered-track method: $off"
    column -t -s $'\t' "$off" | sed 's/^/    /' | tee -a "$OUTDIR/pipeline.log" >&2
}
