# =============================================================================
# Step "plots": figures per read set, in figures/<set>/, each as .png and .pdf
#   fingerprint                          deepTools plotFingerprint (ChIP enrichment QC)
#   correlation_spearman                 CPM over CenSat units, all samples
#   pca                                  CPM over CenSat units, ChIPs only
#   heatmap_log2ratio_centered, profile_log2ratio_centered
#                                        <ChIP>.log2ratio.centered.bw over CenSat arrays, scaled
#                                        (ChIPs with an input only)
#   heatmap_coverage_CPM_<antibody>, profile_coverage_CPM_<antibody>
#                                        per antibody: its ChIPs' CPM.bw next to the inputs
#                                        they are paired with and the IgG samples of the same
#                                        assay (CPM) (always)
#   heatmap_coverage_spikein_<antibody>, profile_coverage_spikein_<antibody>
#                                        the same with the ChIPs' spikein.bw (with a spike-in)
#   boxplots/ (R)                        per-unit signal by satellite class and condition,
#                                        active HOR per chromosome, per-unit tables
# =============================================================================

PLOT_FORMATS=(png pdf)   # deepTools picks the format from the file extension

# Sample indices ordered by antibody, then condition (reference first), then sheet order.
ordered_samples() {   # ordered_samples chip|all  (all = ChIPs, then inputs, then IgG)
    local ab c i want="$1"
    local abs=(${ANTIBODIES[@]+"${ANTIBODIES[@]}"})
    [[ "$want" != chip ]] && abs+=(.input .igg)
    for ab in ${abs[@]+"${abs[@]}"}; do
        for c in "${CONDITIONS[@]}"; do
            for i in "${!S_NAME[@]}"; do
                [[ "${S_COND[$i]}" == "$c" ]] || continue
                if [[ "$ab" == .input ]]; then [[ "${S_ROLE[$i]}" == input ]] || continue
                elif [[ "$ab" == .igg ]]; then [[ "${S_ROLE[$i]}" == igg ]] || continue
                else [[ "${S_ROLE[$i]}" == chip && "${S_AB[$i]}" == "$ab" ]] || continue; fi
                echo "$i"
            done
        done
    done
}

deeptools_heatmap() {   # deeptools_heatmap <set> <tag> <colormap> <zlim|auto> <bigwig...> -- <label...>
    local set="$1" tag="$2" cmap="$3" zlim="$4"; shift 4
    local bws=() labels=() g
    while [[ "$1" != -- ]]; do bws+=("$1"); shift; done; shift
    labels=("$@")
    local fig="$OUTDIR/figures/$set" mat="$OUTDIR/figures/$set/matrix_$tag.gz"
    local regions=() rlabels=()
    for g in "${HEATMAP_GROUPS[@]}"; do
        [[ -s "$REGIONS_DIR/heatmap/$g.bed" ]] || continue
        regions+=("$REGIONS_DIR/heatmap/$g.bed"); rlabels+=("${g//_/ }")
    done
    if need_from "$mat" "${bws[@]}"; then
        log "computeMatrix $tag ($set)"
        computeMatrix scale-regions -S "${bws[@]}" -R "${regions[@]}" --samplesLabel "${labels[@]}" \
            --regionBodyLength "$HEATMAP_BODY" -b "$HEATMAP_FLANK" -a "$HEATMAP_FLANK" \
            --binSize "$HEATMAP_BIN" --sortRegions keep -p "$THREADS" -o "$mat" \
            > "$OUTDIR/logs/computeMatrix.$set.$tag.log" 2>&1
    fi
    # ${arr[@]+"${arr[@]}"}: an empty array expands to nothing, also under set -u in bash < 4.4
    local zopt=() ext
    [[ "$zlim" != auto ]] && zopt=(--zMin "-$zlim" --zMax "$zlim")
    for ext in "${PLOT_FORMATS[@]}"; do
        plotHeatmap -m "$mat" -o "$fig/heatmap_$tag.$ext" --sortRegions keep --colorMap "$cmap" ${zopt[@]+"${zopt[@]}"} \
            --regionsLabel "${rlabels[@]}" --startLabel start --endLabel end --dpi 200 \
            --heatmapHeight 14 --whatToShow 'plot, heatmap and colorbar' \
            > "$OUTDIR/logs/plotHeatmap.$set.$tag.$ext.log" 2>&1 || warn "plotHeatmap $tag.$ext ($set) failed"
        plotProfile -m "$mat" -o "$fig/profile_$tag.$ext" --perGroup --regionsLabel "${rlabels[@]}" \
            --startLabel start --endLabel end --dpi 200 --numPlotsPerRow 4 \
            > "$OUTDIR/logs/plotProfile.$set.$tag.$ext.log" 2>&1 || warn "plotProfile $tag.$ext ($set) failed"
    done
}

step_plots() {
    ensure_regions
    local set i fig bwd sig cov
    local chips=() all=()
    mapfile -t chips < <(ordered_samples chip)
    mapfile -t all < <(ordered_samples all)
    sig="$(signal_track)"; cov="$(coverage_track)"
    # Boxplots: centered log2 (0 = own background) and coverage; with a spike-in also the
    # spike-in log2 track, the one that keeps global differences between conditions
    local box_tracks=("$sig" "$cov")
    spike_ok && box_tracks+=(log2ratio.spikein)
    # ChIPs with spikein none have no spike-in tracks: add CPM boxplots so they are shown
    local nchip=0 nspk=0
    for i in "${!S_NAME[@]}"; do
        [[ "${S_ROLE[$i]}" == chip ]] && nchip=$((nchip + 1))
        has_spike "$i" && nspk=$((nspk + 1))
    done
    if [[ "$cov" == spikein ]] && (( nspk < nchip )); then box_tracks+=(CPM); fi
    # Coverage heatmaps/profiles: CPM always, spike-in as well with usable spike-in factors
    local cov_tracks=(CPM)
    spike_ok && cov_tracks+=(spikein)
    log "Plot tracks: signal = $sig | coverage heatmaps: ${cov_tracks[*]} | boxplots: ${box_tracks[*]}"

    for set in $READ_SETS; do
        fig="$OUTDIR/figures/$set"; bwd="$(bw_dir "$set")"
        mkdir -p "$fig/boxplots"
        local labels_all=() bams=() cpm_all=() labels_chip=() sig_bw=() cov_bw=() cov_labels=()
        for i in ${all[@]+"${all[@]}"}; do
            labels_all+=("${S_NAME[$i]}"); bams+=("$(bam "${S_NAME[$i]}" "$set")")
            cpm_all+=("$bwd/${S_NAME[$i]}.CPM.bw")
        done
        local labels_sig=()
        for i in ${chips[@]+"${chips[@]}"}; do
            labels_chip+=("${S_NAME[$i]}")
            has_input "$i" || continue   # log2(ChIP/input) tracks exist only with an input
            sig_bw+=("$bwd/${S_NAME[$i]}.$sig.bw"); labels_sig+=("${S_NAME[$i]}")
        done

        # 1. Fingerprint (samples the BAMs, so each format is made only if missing)
        local ext
        for ext in "${PLOT_FORMATS[@]}"; do
            need "$fig/fingerprint.$ext" || continue
            log "plotFingerprint ($set, $ext)"
            plotFingerprint -b "${bams[@]}" --labels "${labels_all[@]}" --extendReads --skipZeros \
                --numberOfSamples 500000 -p "$THREADS" --plotFile "$fig/fingerprint.$ext" \
                --outQualityMetrics "$fig/fingerprint_metrics.tsv" \
                > "$OUTDIR/logs/plotFingerprint.$set.$ext.log" 2>&1 || warn "plotFingerprint $ext ($set) failed"
        done

        # 2. Correlation (all samples) and PCA (ChIPs only) on CPM over CenSat pieces
        if need_from "$fig/cpm_censat.npz" "${cpm_all[@]}"; then
            log "multiBigwigSummary CPM over CenSat ($set)"
            multiBigwigSummary BED-file -b "${cpm_all[@]}" --labels "${labels_all[@]}" --BED "$PIECES_BED" \
                -o "$fig/cpm_censat.npz" -p "$THREADS" > "$OUTDIR/logs/mbs_cpm.$set.log" 2>&1
        fi
        local cpm_chip=()
        for i in ${chips[@]+"${chips[@]}"}; do cpm_chip+=("$bwd/${S_NAME[$i]}.CPM.bw"); done
        if (( ${#cpm_chip[@]} > 1 )) && need_from "$fig/cpm_censat_chip.npz" "${cpm_chip[@]}"; then
            log "multiBigwigSummary ChIP CPM over CenSat ($set)"
            multiBigwigSummary BED-file -b "${cpm_chip[@]}" --labels "${labels_chip[@]}" --BED "$PIECES_BED" \
                -o "$fig/cpm_censat_chip.npz" -p "$THREADS" > "$OUTDIR/logs/mbs_cpm_chip.$set.log" 2>&1
        fi
        for ext in "${PLOT_FORMATS[@]}"; do
            plotCorrelation -in "$fig/cpm_censat.npz" --corMethod spearman --skipZeros --whatToPlot heatmap \
                --plotNumbers --colorMap viridis -o "$fig/correlation_spearman.$ext" \
                > "$OUTDIR/logs/plotCorrelation.$set.$ext.log" 2>&1 || warn "plotCorrelation $ext ($set) failed"
            if [[ -s "$fig/cpm_censat_chip.npz" ]]; then
                plotPCA -in "$fig/cpm_censat_chip.npz" -o "$fig/pca.$ext" > "$OUTDIR/logs/plotPCA.$set.$ext.log" 2>&1 \
                    || warn "plotPCA $ext ($set) failed"
            fi
        done

        (( ${#chips[@]} > 0 )) || { warn "no ChIP samples - skipping heatmaps and boxplots"; continue; }

        # 3. deepTools heatmaps + profiles over CenSat arrays
        # tag named after the track, so a matrix from an older signal track is never reused
        if (( ${#sig_bw[@]} > 0 )); then
            deeptools_heatmap "$set" "${sig//./_}" RdBu_r "$HEATMAP_ZLIM" "${sig_bw[@]}" -- "${labels_sig[@]}"
        else
            log "no ChIP has an input - no $sig heatmap ($set)"
        fi
        # Coverage, one heatmap/profile per antibody: its ChIPs (CPM always; spike-in too with
        # a spike-in) next to the inputs those ChIPs are paired with and the IgG samples of
        # the same assay (CPM)
        local ct ab abtag inp_seen ab_assay j
        for ab in "${ANTIBODIES[@]}"; do
            abtag="${ab//[^A-Za-z0-9._-]/_}"
            for ct in "${cov_tracks[@]}"; do
                [[ "$ct" == spikein && "$(ab_spike "$ab")" == none ]] && continue
                cov_bw=(); cov_labels=(); inp_seen=" "
                for i in "${chips[@]}"; do
                    [[ "${S_AB[$i]}" == "$ab" ]] || continue
                    cov_bw+=("$bwd/${S_NAME[$i]}.$ct.bw"); cov_labels+=("${S_NAME[$i]}")
                done
                ab_assay=""
                for i in "${chips[@]}"; do      # paired inputs, once each, in ChIP order
                    [[ "${S_AB[$i]}" == "$ab" ]] || continue
                    ab_assay="${S_ASSAY[$i]}"
                    has_input "$i" && [[ "$inp_seen" != *" ${S_INPUT[$i]} "* ]] || continue
                    inp_seen+="${S_INPUT[$i]} "
                    cov_bw+=("$bwd/${S_INPUT[$i]}.CPM.bw"); cov_labels+=("${S_INPUT[$i]} (CPM)")
                done
                for j in "${all[@]}"; do        # IgG of the same assay
                    [[ "${S_ROLE[$j]}" == igg && "${S_ASSAY[$j]}" == "$ab_assay" ]] || continue
                    cov_bw+=("$bwd/${S_NAME[$j]}.CPM.bw"); cov_labels+=("${S_NAME[$j]} (IgG, CPM)")
                done
                deeptools_heatmap "$set" "coverage_${ct}_$abtag" Blues auto "${cov_bw[@]}" -- "${cov_labels[@]}"
            done
        done

        # 4. Per-unit summaries -> boxplots (R)
        local tr bws tab blabels
        for tr in "${box_tracks[@]}"; do
            tab="$fig/boxplots/summary_$tr.tab"
            bws=(); blabels=()
            for i in "${chips[@]}"; do
                # log2(ChIP/input) tracks exist only for ChIPs with an input
                [[ "$tr" == log2ratio.* ]] && ! has_input "$i" && continue
                [[ "$tr" == *spikein ]] && ! has_spike "$i" && continue
                bws+=("$bwd/${S_NAME[$i]}.$tr.bw"); blabels+=("${S_NAME[$i]}")
            done
            (( ${#bws[@]} > 0 )) || { log "no ChIP has the $tr track - no $tr boxplots ($set)"; continue; }
            if need_from "$tab" "${bws[@]}"; then
                log "multiBigwigSummary $tr over CenSat ($set)"
                multiBigwigSummary BED-file -b "${bws[@]}" --labels "${blabels[@]}" --BED "$PIECES_BED" \
                    -o "$fig/boxplots/summary_$tr.npz" --outRawCounts "$tab.tmp" -p "$THREADS" \
                    > "$OUTDIR/logs/mbs_$tr.$set.log" 2>&1 && mv "$tab.tmp" "$tab"
            fi
            run_r plot_boxplots.R "$OUTDIR/logs/plot_boxplots.$set.$tr.log" \
                "summary=$tab" "pieces=$PIECES" "units=$UNITS" "meta=$OUTDIR/qc/sample_meta.tsv" \
                "conditions=$(join_by , "${CONDITIONS[@]}")" "track=$tr" "readset=$set" \
                "out_prefix=$fig/boxplots/$tr" \
                || warn "boxplots $tr ($set) failed, see $OUTDIR/logs/plot_boxplots.$set.$tr.log"
        done
    done
}
