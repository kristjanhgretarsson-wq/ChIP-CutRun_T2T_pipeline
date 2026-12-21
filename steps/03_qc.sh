# =============================================================================
# Step "qc": one table for the whole run + scale factors used by every later step
#
#   qc/qc_summary.tsv    name, antibody, condition, replicate, input, raw pairs,
#                        % pairs kept after trimming, % aligned, % duplicate,
#                        fragments (all MAPQ / MAPQ >= MIN_MAPQ), % unique, spike-in fragments,
#                        % spike-in, K-MetStat barcode reads (all / target) and %,
#                        spike-in type and scale factor, and with --CHM13 1 the
#                        single-copy k-mer fragments and their % of all
#   qc/scale_factors.tsv name, set, role, cpm_factor, spike_factor, spike_type
#   qc/sample_meta.tsv   design table for the R scripts
#   qc/kmetstat_specificity.tsv  K-MetStat: each nucleosome's reads as % of the target's
#   qc/qc_overview.{pdf,png}
#
# Spike-in scale factor (ChIPs only; 1 / spike-in reads, corrected for how much spike-in
# each sample really received, as measured by its input), rescaled so the factors have
# geometric mean 1 over all ChIPs:
#   raw_i        = 1 / ChIP_spike_i  x  r_input / median(r_inputs),  r = Input_spike / Input_hs
#   spike_factor = raw_i / geomean(raw over ChIPs)
# ChIP_spike and Input_spike are, per ChIP (spike_type):
#   s2        S2 fragments of the ChIP and of its input
#   kmetstat  barcode reads of the antibody's target nucleosome in the ChIP, and all
#             barcode reads in its input (the input holds the whole panel)
# With kmetstat+s2 both are counted and reported; a ChIP uses kmetstat when its antibody
# has a target nucleosome and every ChIP of that antibody has >= MIN_KMETSTAT_READS target
# barcode reads, else s2 (the whole antibody falls back, so its conditions stay on one
# spike-in scale). Each type has its own median over the inputs. A ChIP without an input (input "-", e.g.
# CUT&RUN) gets raw_i = 1 / ChIP_spike_i (input_correction = no).
# Only the ratios between samples matter; the rescaling keeps spike-in bigWigs on the
# scale of raw coverage instead of ~100x CPM.
# The same factor scales spike-in bigWigs, log2(ChIP/input) spike-in tracks and the
# DESeq2 size factors (size factor ~ 1 / spike_factor), so all outputs agree.
# =============================================================================

num_after() {   # num_after <file> <regex>: first number after the matching text
    [[ -s "$1" ]] || { echo NA; return; }
    awk -v re="$2" '$0 ~ re { sub(".*" re, ""); gsub(/,/, ""); if (match($0, /[0-9.]+/)) { print substr($0, RSTART, RLENGTH); f = 1; exit } }
                    END { if (!f) print "NA" }' "$1"
}

fragments() {   # fragments <bam>: mapped reads / 2 (BAMs hold proper pairs only)
    [[ -s "$1" ]] || { echo NA; return; }
    samtools idxstats "$1" | awk '{ n += $3 } END { print int(n / 2) }'
}

# K-MetStat antibody specificity (EpiCypher): per ChIP, the reads of each panel nucleosome
# as % of the target nucleosome's reads -> qc/kmetstat_specificity.tsv, one column per mark.
# NA for ChIPs whose antibody has no target nucleosome.
kmet_specificity() {
    local out="$OUTDIR/qc/kmetstat_specificity.tsv" i f t m
    {
        printf "name\tantibody\ttarget"
        kmet_barcodes | cut -f1 | awk '!seen[$0]++' | while read -r m; do printf "\t%s" "$m"; done
        echo
        for i in "${!S_NAME[@]}"; do
            [[ "${S_ROLE[$i]}" == chip ]] || continue
            f="$OUTDIR/qc/${S_NAME[$i]}.kmetstat.tsv"
            [[ -s "$f" ]] || continue
            t="$(kmet_target "${S_AB[$i]}")"
            awk -F'\t' -v OFS='\t' -v s="${S_NAME[$i]}" -v ab="${S_AB[$i]}" -v t="${t:-NA}" '
                NR > 1 { if (!($1 in c)) o[++n] = $1; c[$1] += $5 }
                END {
                    line = s OFS ab OFS t
                    for (i = 1; i <= n; i++)
                        line = line OFS ((t in c && c[t] > 0) ? sprintf("%.1f", 100 * c[o[i]] / c[t]) : "NA")
                    print line
                }' "$f"
        done
    } > "$out"
    log "K-MetStat specificity (reads per nucleosome, % of the target nucleosome): $out"
    column -t -s $'\t' "$out" | sed 's/^/    /' | tee -a "$OUTDIR/pipeline.log" >&2
}

step_qc() {
    mkdir -p "$OUTDIR/qc"
    local raw="$OUTDIR/qc/.sample_stats.tsv" i s set
    {
        printf "name\trole\tantibody\tcondition\treplicate\tinput\traw_pairs\tkept_pairs\tpct_aligned\tdup_total\tdup_examined\tfrag_unique\tfrag_all\ths_q\tdm_q\tfrag_kmer\tkmet_all\tkmet_target\tassay\tspikein\n"
        for i in "${!S_NAME[@]}"; do
            s="${S_NAME[$i]}"
            local q="$OUTDIR/qc/$s" hs=NA dm=NA ka=NA kt=NA fu=NA fa=NA fk=NA
            # spikein.txt from before K-MetStat support has two columns
            [[ -s "$q.spikein.txt" ]] && read -r hs dm ka kt < <(awk 'NR == 2 { print $1, $2, $3, $4 }' "$q.spikein.txt")
            ka="${ka:-NA}"; kt="${kt:-NA}"
            # fragments_unique = human fragments with MAPQ >= MIN_MAPQ (counted in preprocess);
            # fragments_all = fragments in the analysis BAM; fragments_kmer = --CHM13 1 k-mer set
            fu="$hs"
            fa=$(fragments "$(bam "$s" all)")
            [[ "$CHM13" == 1 ]] && fk=$(fragments "$(bam "$s" kmer)")
            printf "%s\t%s\t%s\t%s\t%s\t%s\t%s\t%s\t%s\t%s\t%s\t%s\t%s\t%s\t%s\t%s\t%s\t%s\t%s\t%s\n" \
                "$s" "${S_ROLE[$i]}" "${S_AB[$i]}" "${S_COND[$i]}" "${S_REP[$i]}" "${S_INPUT[$i]}" \
                "$(num_after "$q.cutadapt.txt" "Total read pairs processed:")" \
                "$(num_after "$q.cutadapt.txt" "Pairs written")" \
                "$(awk '/overall alignment rate/ { sub(/%.*/, ""); print; f = 1 } END { if (!f) print "NA" }' "$q.bowtie2.txt" 2>/dev/null || echo NA)" \
                "$(num_after "$q.markdup.txt" "^DUPLICATE TOTAL:")" \
                "$(num_after "$q.markdup.txt" "^EXAMINED:")" \
                "$fu" "$fa" "$hs" "$dm" "$fk" "$ka" "$kt" "${S_ASSAY[$i]}" "${S_SPIKE[$i]}"
        done
    } > "$raw"

    # Derived percentages and scale factors
    # columns of $raw: 2 role, 6 input ("-": none), 14 hs, 15 dm (S2), 17 K-MetStat all,
    # 18 K-MetStat target, 19 assay, 20 spike-in mode of the sample
    awk -F'\t' -v OFS='\t' -v s2="$SPIKE_S2" -v kmet="$SPIKE_KMET" -v sets="$READ_SETS" \
        -v min_k="$MIN_KMETSTAT_READS" -v hscol="$(( DIPLOID == 1 ? 13 : 14 ))" \
        -v sf_out="$FACTORS" -v meta="$OUTDIR/qc/sample_meta.tsv" '
        function pct(a, b) { return (a == "NA" || b == "NA" || b == 0) ? "NA" : sprintf("%.2f", 100 * a / b) }
        function median(a, m,    i, j, t) {
            for (i = 1; i <= m; i++) for (j = i + 1; j <= m; j++) if (a[j] < a[i]) { t = a[i]; a[i] = a[j]; a[j] = t }
            return m ? (m % 2 ? a[(m + 1) / 2] : (a[m / 2] + a[m / 2 + 1]) / 2) : 0
        }
        function num(x) { return x != "NA" && x != "" && x > 0 }
        NR == 1 { next }
        { n++; for (i = 1; i <= NF; i++) v[n, i] = $i
          # input spike-in ratios, one per spike-in type: S2 fragments and all barcode reads per human fragment
          # (human fragments: MAPQ >= MIN_MAPQ, or all of them for a diploid genome, where reads
          # in regions identical on both haplotypes have MAPQ 0-1: hscol 13 = fragments_all)
          if ($2 == "input" && num($hscol)) {
              if (num($15)) { r["s2", $1] = $15 / $hscol; rs[++nrs] = r["s2", $1] }
              if (num($17)) { r["kmetstat", $1] = $17 / $hscol; rk[++nrk] = r["kmetstat", $1] }
          } }
        END {
            med["s2"] = median(rs, nrs); med["kmetstat"] = median(rk, nrk)

            print "name", "antibody", "condition", "replicate", "assay", "spikein", "input", "raw_pairs", "pct_pairs_kept",
                  "pct_aligned", "pct_duplicate", "fragments_all", "fragments_unique", "pct_unique",
                  "spikein_fragments", "pct_spikein", "kmetstat_reads", "kmetstat_target_reads", "pct_kmetstat",
                  "spike_type", "input_correction", "spike_factor", "fragments_kmer", "pct_kmer"
            print "name", "set", "role", "cpm_factor", "spike_factor", "spike_type" > sf_out
            print "name", "role", "antibody", "condition", "replicate", "input", "assay", "spikein" > meta
            ns = split(sets, S, " ")

            # Raw spike factor per ChIP (1 / ChIP spike-in reads, input-corrected; a ChIP without
            # an input, e.g. CUT&RUN, is not corrected), then divided
            # by the geometric mean over all ChIPs so the factors average 1: bigWigs stay on the
            # scale of raw coverage, and only the ratios between samples carry meaning
            # kmetstat+s2: an antibody falls back to S2 when any of its ChIPs has fewer than
            # MIN_KMETSTAT_READS target barcode reads
            for (k = 1; k <= n; k++) {
                if (v[k, 2] != "chip" || v[k, 20] != "kmetstat+s2" || v[k, 18] == "NA") continue
                if (v[k, 18] + 0 < min_k + 0) { kfail[v[k, 3]] = 1; klow[v[k, 3]] = klow[v[k, 3]] (klow[v[k, 3]] ? ", " : "") v[k, 1] " (" v[k, 18] ")" }
            }
            for (a in kfail)
                printf "WARNING: %s: K-MetStat target reads below MIN_KMETSTAT_READS=%s in %s - all %s ChIPs use the S2 spike-in instead\n", a, min_k, klow[a], a > "/dev/stderr"

            nsf = 0; lsum = 0
            for (k = 1; k <= n; k++) {
                raw[k] = ""; type[k] = "NA"; icor[k] = "NA"
                name = v[k, 1]; inp = v[k, 6]
                if (v[k, 2] != "chip") continue
                if (v[k, 20] ~ /kmetstat/ && v[k, 18] != "NA" && !(v[k, 3] in kfail)) { type[k] = "kmetstat"; cnt = v[k, 18] }
                else if (v[k, 20] ~ /s2/)                      { type[k] = "s2";       cnt = v[k, 15] }
                else continue
                if (!num(cnt)) {
                    printf "WARNING: %s has no %s spike-in reads; spike-in normalization disabled\n", name, type[k] > "/dev/stderr"
                    continue
                }
                corr = 1; icor[k] = "no"
                if (inp == "-") { }
                else if ((type[k], inp) in r && med[type[k]] > 0) { corr = r[type[k], inp] / med[type[k]]; icor[k] = "yes" }
                else printf "WARNING: %s: input %s has no %s spike-in reads; using the ChIP spike-in only\n", name, inp, type[k] > "/dev/stderr"
                raw[k] = 1 / cnt * corr; nsf++; lsum += log(raw[k])
            }
            gm = nsf ? exp(lsum / nsf) : 1

            for (k = 1; k <= n; k++) {
                name = v[k, 1]; role = v[k, 2]; dm = v[k, 15]; hs = v[k, hscol]; ka = v[k, 17]
                sf = (raw[k] == "") ? "NA" : sprintf("%.6g", raw[k] / gm)
                ps2 = (v[k, 20] ~ /s2/); pkm = (v[k, 20] ~ /kmetstat/)
                pdm = ps2 ? pct(dm, (hs == "NA" || dm == "NA") ? "NA" : hs + dm) : "NA"
                # barcode reads are counted in R1 and R2, so as a share of all reads (2 x fragments)
                pka = (pkm && hs != "NA") ? pct(ka, 2 * hs) : "NA"
                print name, v[k, 3], v[k, 4], v[k, 5], v[k, 19], v[k, 20], v[k, 6], v[k, 7], pct(v[k, 8], v[k, 7]),
                      v[k, 9], pct(v[k, 10], v[k, 11]), v[k, 13], v[k, 12], pct(v[k, 12], v[k, 13]),
                      (ps2 ? dm : "NA"), pdm, (pkm ? ka : "NA"), v[k, 18], pka,
                      type[k], icor[k], sf, v[k, 16], pct(v[k, 16], v[k, 13])
                print name, role, v[k, 3], v[k, 4], v[k, 5], v[k, 6], v[k, 19], v[k, 20] > meta
                for (j = 1; j <= ns; j++) {
                    fr = (S[j] == "kmer") ? v[k, 16] : v[k, 13]   # fragments in that read set
                    # spike_factor is per cell, so the same for every read set
                    print name, S[j], role, (fr == "NA" || fr == 0) ? "NA" : sprintf("%.6g", 1e6 / fr), sf, type[k] > sf_out
                }
            }
        }' "$raw" > "$QC_TABLE" 2> >(while read -r line; do warn "${line#WARNING: }"; done)
    rm -f "$raw"
    log "QC table: $QC_TABLE"
    column -t -s $'\t' "$QC_TABLE" | sed 's/^/    /' | tee -a "$OUTDIR/pipeline.log" >&2
    [[ "$SPIKE_KMET" == 1 ]] && kmet_specificity

    run_r plot_qc.R "$OUTDIR/logs/plot_qc.log" \
        "qc=$QC_TABLE" "out_prefix=$OUTDIR/qc/qc_overview" "conditions=$(join_by , "${CONDITIONS[@]}")" \
        || warn "QC plot failed, see $OUTDIR/logs/plot_qc.log"
}
