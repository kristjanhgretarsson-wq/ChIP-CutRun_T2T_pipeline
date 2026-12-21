# =============================================================================
# Step "regions": analysis units from these region sets, in regions/
#   active_hor  HOR_BED  one unit per chromosome, e.g. chr3|active_hor(S01/1C3H1L)
#   CDR         CDR_BED  with --CHM13 1 or --CDR 1 (USE_CDR=1; the CDRs were mapped in
#                        CHM13 cells and sit elsewhere in others), e.g. chr3|CDR(S01/1C3H1L)
#   censat      CenSat   every other satellite class (inactive hor/dhor, hsat1-5,
#                        bsat, gsat, censat, mon, rDNA); its own active_hor is
#                        replaced by HOR_BED
# The HOR family in the active_hor/CDR names comes from CenSat's live HOR on that
# chromosome, so shared families (1/5/19, 13/21, 14/22) are flagged downstream.
# Sets may overlap each other (a CDR lies inside its HOR); within a set they don't.
#
# Outputs
#   censat_units.tsv          unit, chrom, class, name, bp, n_pieces (all sets)
#   pieces_<set>.tsv          chrom, start, end, unit (per set, sorted)
#   censat_pieces.tsv/.bed    all sets together (multiBigwigSummary, boxplots)
#   heatmap/<group>.bed       [CDR,] Active_HOR, Inactive_HOR, HSat, Other_satellite
# =============================================================================

if [[ "${USE_CDR:-0}" == 1 ]]; then
    HEATMAP_GROUPS=(CDR Active_HOR Inactive_HOR HSat Other_satellite)
    REGION_SETS=(active_hor CDR censat)
else
    HEATMAP_GROUPS=(Active_HOR Inactive_HOR HSat Other_satellite)
    REGION_SETS=(active_hor censat)
fi
# --genome rpe1 has no CenSat: the active HOR arrays (and CDR) only
NO_CENSAT=0
if [[ "${GENOME:-chm13}" == rpe1 ]]; then
    NO_CENSAT=1
    REGION_SETS=(active_hor); HEATMAP_GROUPS=(Active_HOR)
    if [[ "${USE_CDR:-0}" == 1 ]]; then REGION_SETS=(active_hor CDR); HEATMAP_GROUPS=(CDR Active_HOR); fi
fi
REGIONS_DIR="$OUTDIR/regions"
REGIONS_MODE="$REGIONS_DIR/.chm13_mode"   # settings the regions were built with:
REGIONS_KEY="CDR=$USE_CDR hsat4/5 split, kept at any size: ${KEEP_CLASSES:-none}"   # other text there = rebuild
[[ "${DIPLOID:-0}" == 1 ]] && REGIONS_KEY="$REGIONS_KEY, genome $GENOME, haplotypes merged"
[[ "$NO_CENSAT" == 1 ]] && REGIONS_KEY="$REGIONS_KEY, no CenSat"
UNITS="$REGIONS_DIR/censat_units.tsv"
PIECES="$REGIONS_DIR/censat_pieces.tsv"
PIECES_BED="$REGIONS_DIR/censat_pieces.bed"
set_pieces() { echo "$REGIONS_DIR/pieces_$1.tsv"; }

# CenSat v2.x names "<class>_<chr>_<n>(<detail>)", e.g. hor_1_5(S1C1/5/19H1L):
#   hor with a live HOR (H<n>L) -> active_hor(<live HOR of this chromosome>)
#   other hor / dhor            -> hor(<detail>) / dhor(<detail>)
#   censat with detail HSat4/5  -> hsat4 / hsat5 (CenSat v2.1 has no class of their own for
#                                  them: censat_X_2(HSat4))
#   every other class           -> class only
# Writes units (with header) and pieces (unsorted) for every unit >= MIN_ARRAY_BP, and
# of any size for KEEP_CLASSES.
# Diploid genome (cmap = contig -> chromosome): the unit is named and counted by the
# chromosome, so both haplotype copies are one unit; the pieces keep their own contig.
parse_censat() {   # parse_censat <units out> <pieces out>
    awk -F'\t' -v OFS='\t' -v keep="$(join_by , "${HS_CONTIGS[@]}")" -v cmap="$(contig_map_arg)" \
        -v excl="$EXCLUDE_CLASSES" -v minbp="$MIN_ARRAY_BP" -v keepcls="$KEEP_CLASSES" -v units="$1" -v pieces="$2" '
        BEGIN { n = split(keep, k, ","); for (i = 1; i <= n; i++) ok[k[i]] = 1
                n = split(excl, e, " "); for (i = 1; i <= n; i++) ex[e[i]] = 1
                n = split(keepcls, e, " "); for (i = 1; i <= n; i++) small_ok[e[i]] = 1
                if (cmap != "") while ((getline l < cmap) > 0) { split(l, f, "\t"); mc[f[1]] = f[2] } }
        /^(track|browser|#)/ || NF < 4 || !($1 in ok) { next }
        {
            uc = ($1 in mc) ? mc[$1] : $1   # chromosome of the unit
            cls = $4; sub(/_[0-9XYM]+_[0-9]+(\(.*)?$/, "", cls)
            det = ""
            if (match($4, /\(.*\)$/)) det = substr($4, RSTART + 1, RLENGTH - 2)
            if (cls == "censat" && tolower(det) ~ /^hsat[45]$/) cls = tolower(det)
            if (cls in ex) next
            if (cls == "hor" && det ~ /H[0-9]+L(,|$)/) {
                # Boundary pieces list several HORs (e.g. S1C16H1L,S1C1/5/19H1L):
                # keep the live HOR whose chromosome list includes this chromosome.
                chr = uc; sub(/^chr/, "", chr)
                nt = split(det, tok, ","); live = ""; found = 0
                for (i = 1; i <= nt && !found; i++) {
                    if (tok[i] !~ /H[0-9]+L$/) continue
                    if (live == "") live = tok[i]
                    if (match(tok[i], /C[0-9XYM\/]+H/)) {
                        nc = split(substr(tok[i], RSTART + 1, RLENGTH - 2), cc, "/")
                        for (j = 1; j <= nc; j++) if (cc[j] == chr) { live = tok[i]; found = 1 }
                    }
                }
                cls = "active_hor"; name = cls "(" live ")"
            } else if (cls == "hor" || cls == "dhor") {
                name = cls "(" det ")"
            } else {
                name = cls
            }
            id = uc "|" name
            if (!(id in bp)) { order[++u] = id; uchr[id] = uc; ucls[id] = cls; uname[id] = name }
            bp[id] += $3 - $2; np[id]++
            piece[++p] = $1 OFS $2 OFS $3 OFS id
        }
        END {
            print "unit", "chrom", "class", "name", "bp", "n_pieces" > units
            for (i = 1; i <= u; i++) { id = order[i]
                if (bp[id] >= minbp || (ucls[id] in small_ok)) { print id, uchr[id], ucls[id], uname[id], bp[id], np[id] > units; ku[id] = 1 } }
            for (i = 1; i <= p; i++) { split(piece[i], f, OFS); if (f[4] in ku) print piece[i] > pieces }
        }' "$CENSAT_BED"
}

# User BED (chrom start end) -> one unit per chromosome, overlapping intervals merged.
# Unit name = <class><HOR family from CenSat>, e.g. CDR(S1C1/5/19H1L).
parse_bed_set() {   # parse_bed_set <bed> <class> <live-HOR map> <units out (append)> <pieces out>
    tr -d '\r' < "$1" | awk -F'\t' '!/^(track|browser|#)/ && NF >= 3' | sort -k1,1V -k2,2n \
      | awk -F'\t' -v OFS='\t' -v cls="$2" -v map="$3" -v units="$4" -v pieces="$5" \
            -v keep="$(join_by , "${HS_CONTIGS[@]}")" -v cmap="$(contig_map_arg)" '
        function flush(   fam, id, uc) {
            if (pc == "") return
            uc = (pc in mc) ? mc[pc] : pc   # chromosome of the unit (diploid: both copies)
            fam = (uc in live) ? live[uc] : ""
            id = uc "|" cls fam
            if (!(id in bp)) { order[++u] = id; uchr[id] = uc; uname[id] = cls fam }
            bp[id] += pe - ps; np[id]++
            print pc, ps, pe, id > pieces
        }
        BEGIN { n = split(keep, k, ","); for (i = 1; i <= n; i++) ok[k[i]] = 1
                while ((getline l < map) > 0) { split(l, f, "\t"); live[f[1]] = f[2] }
                if (cmap != "") while ((getline l < cmap) > 0) { split(l, f, "\t"); mc[f[1]] = f[2] } }
        !($1 in ok) { next }
        { s = $2 + 0; e = $3 + 0
          if ($1 == pc && s <= pe) { if (e > pe) pe = e; next }
          flush(); pc = $1; ps = s; pe = e }
        END {
            flush()
            for (i = 1; i <= u; i++) { id = order[i]; print id, uchr[id], cls, uname[id], bp[id], np[id] >> units }
        }'
}

step_regions() {
    load_contigs
    [[ "$DIPLOID" != 1 || -s "$CONTIG_CHROM_FILE" ]] || die "$CONTIG_CHROM_FILE missing - run the reference step first"
    mkdir -p "$REGIONS_DIR/heatmap"
    [[ -n "$HOR_BED" ]] || die "HOR_BED is not set for --genome $GENOME - set it in config.sh"
    [[ -s "$HOR_BED" ]] || die "active HOR BED not found: $HOR_BED"
    [[ "$USE_CDR" != 1 || -s "$CDR_BED" ]] || die "CDR BED not found: ${CDR_BED:-(CDR_BED not set)}"
    if [[ "$NO_CENSAT" == 0 && ! -s "$CENSAT_BED" ]]; then
        [[ -n "$CENSAT_URL" ]] || die "CenSat BED not found: $CENSAT_BED (no CENSAT_URL to download it from)"
        log "Downloading CenSat annotation to $CENSAT_BED"
        mkdir -p "$(dirname "$CENSAT_BED")"
        curl -fsL "$CENSAT_URL" -o "$CENSAT_BED.tmp" && mv "$CENSAT_BED.tmp" "$CENSAT_BED" \
            || die "could not download $CENSAT_URL - set CENSAT_BED to a local CenSat BED"
    fi

    # Regions built with other settings (CDR, KEEP_CLASSES) or before v1.2: rebuild them and
    # drop everything derived from the old unit set, so no plot or count mixes the two
    local old_mode=""
    [[ -s "$REGIONS_MODE" ]] && old_mode="$(cat "$REGIONS_MODE")"
    if [[ -s "$UNITS" && "$old_mode" != "$REGIONS_KEY" ]]; then
        log "Regions were built with other settings (${old_mode:-unknown}; now $REGIONS_KEY): rebuilding regions and region-based outputs"
        rm -rf "$REGIONS_DIR"/heatmap/*.bed "$REGIONS_DIR"/pieces_*.tsv "$UNITS"
        rm -f "$OUTDIR"/figures/*/matrix_*.gz "$OUTDIR"/figures/*/cpm_censat*.npz "$OUTDIR"/figures/*/boxplots/summary_*.tab \
              "$OUTDIR"/figures/*/boxplots/summary_*.npz "$OUTDIR"/diff/*/featureCounts_*.txt \
              "$OUTDIR"/diff/*/featureCounts_*.txt.summary
    fi
    need "$UNITS" || need "$REGIONS_DIR/heatmap/Active_HOR.bed" || { log "Regions exist, skipping"; return 0; }

    local tmp="$REGIONS_DIR/.tmp"; mkdir -p "$tmp"
    if [[ "$NO_CENSAT" == 0 ]]; then
        parse_censat "$tmp/units.tsv" "$tmp/pieces.tsv"
        # chromosome -> "(<live HOR>)" for naming the HOR_BED / CDR_BED units
        awk -F'\t' -v OFS='\t' '$3 == "active_hor" { n = $4; sub(/^active_hor/, "", n); print $2, n }' \
            "$tmp/units.tsv" > "$tmp/live_hor.tsv"
    else
        # rpe1, no CenSat: no other satellite units; the HOR family comes from column 4 of HOR_BED
        # (per chromosome the family covering the most bp, e.g. S1C1/5/19H1L), if it has one
        printf 'unit\tchrom\tclass\tname\tbp\tn_pieces\n' > "$tmp/units.tsv"; : > "$tmp/pieces.tsv"
        tr -d '\r' < "$HOR_BED" | awk -F'\t' -v OFS='\t' -v cmap="$(contig_map_arg)" '
            BEGIN { if (cmap != "") while ((getline l < cmap) > 0) { split(l, f, "\t"); mc[f[1]] = f[2] } }
            !/^(track|browser|#)/ && NF >= 4 && $4 ~ /H[0-9]+L$/ {
                c = ($1 in mc) ? mc[$1] : $1; bp[c, $4] += $3 - $2
                if (bp[c, $4] > best[c]) { best[c] = bp[c, $4]; fam[c] = $4 } }
            END { for (c in fam) print c, "(" fam[c] ")" }' > "$tmp/live_hor.tsv"
    fi

    # CenSat without its own active_hor (HOR_BED replaces it)
    awk -F'\t' 'NR == 1 || $3 != "active_hor"' "$tmp/units.tsv" > "$UNITS"
    awk -F'\t' -v OFS='\t' -v units="$UNITS" '
        BEGIN { while ((getline l < units) > 0) { split(l, f, "\t"); keep[f[1]] = 1 } }
        $4 in keep' "$tmp/pieces.tsv" | sort -k1,1V -k2,2n > "$(set_pieces censat)"

    parse_bed_set "$HOR_BED" active_hor "$tmp/live_hor.tsv" "$UNITS" "$tmp/hor.tsv"
    sort -k1,1V -k2,2n "$tmp/hor.tsv" > "$(set_pieces active_hor)"
    rm -f "$(set_pieces CDR)"
    if [[ "$USE_CDR" == 1 ]]; then
        parse_bed_set "$CDR_BED" CDR "$tmp/live_hor.tsv" "$UNITS" "$tmp/cdr.tsv"
        sort -k1,1V -k2,2n "$tmp/cdr.tsv" > "$(set_pieces CDR)"
    fi
    rm -rf "$tmp"
    (( $(wc -l < "$UNITS") > 1 )) || die "no CenSat / HOR units on the contigs of $HS_INDEX - do the BED chromosome names match the index?"

    local s
    for s in "${REGION_SETS[@]}"; do cat "$(set_pieces "$s")"; done | sort -k1,1V -k2,2n > "$PIECES"
    cp "$PIECES" "$PIECES_BED"

    # Heatmap groups: all HOR (and, with USE_CDR, CDR) intervals, CenSat pieces >= HEATMAP_MIN_BP
    # (KEEP_CLASSES: >= MIN_ARRAY_BP; shorter ones can't be drawn as a scaled array)
    rm -f "$REGIONS_DIR/heatmap/CDR.bed"
    if [[ "$USE_CDR" == 1 ]]; then
        awk -F'\t' -v OFS='\t' '{ print $1, $2, $3, $4 }' "$(set_pieces CDR)" > "$REGIONS_DIR/heatmap/CDR.bed"
    fi
    awk -F'\t' -v OFS='\t' '{ print $1, $2, $3, $4 }' "$(set_pieces active_hor)" > "$REGIONS_DIR/heatmap/Active_HOR.bed"
    : > "$REGIONS_DIR/heatmap/Inactive_HOR.bed"; : > "$REGIONS_DIR/heatmap/HSat.bed"; : > "$REGIONS_DIR/heatmap/Other_satellite.bed"
    awk -F'\t' -v OFS='\t' -v units="$UNITS" -v dir="$REGIONS_DIR/heatmap" -v minbp="$HEATMAP_MIN_BP" \
        -v keepcls="$KEEP_CLASSES" -v keepbp="$MIN_ARRAY_BP" '
        BEGIN { n = split(keepcls, e, " "); for (i = 1; i <= n; i++) small_ok[e[i]] = 1
                while ((getline l < units) > 0) { split(l, f, "\t"); cls[f[1]] = f[3] } }
        {
            c = cls[$4]
            if ($3 - $2 < ((c in small_ok) ? keepbp : minbp)) next
            g = (c == "hor" || c == "dhor") ? "Inactive_HOR" : (c ~ /^hsat/) ? "HSat" : "Other_satellite"
            print $1, $2, $3, $4 > (dir "/" g ".bed")
        }' "$(set_pieces censat)"

    # Diploid genome: heatmap rows (BED order) by chromosome, both haplotype copies together
    if [[ "$DIPLOID" == 1 ]]; then
        local hb
        for hb in "$REGIONS_DIR"/heatmap/*.bed; do
            awk -F'\t' -v OFS='\t' '{ c = $4; sub(/[|].*/, "", c); print $0, c }' "$hb" \
                | sort -t $'\t' -k5,5V -k1,1V -k2,2n | cut -f1-4 > "$hb.tmp" && mv "$hb.tmp" "$hb"
        done
    fi
    echo "$REGIONS_KEY" > "$REGIONS_MODE"
    log "Units: $(($(wc -l < "$UNITS") - 1)) ($(awk -F'\t' '$3 == "active_hor"' "$UNITS" | wc -l) active HOR, $(awk -F'\t' '$3 == "CDR"' "$UNITS" | wc -l) CDR, rest CenSat; excluded: ${EXCLUDE_CLASSES:-none})"
    local g
    for g in "${HEATMAP_GROUPS[@]}"; do log "  heatmap group $g: $(wc -l < "$REGIONS_DIR/heatmap/$g.bed") regions"; done
}

# Steps plots / diff: rebuild the regions first when they were made with other settings
# (e.g. before v1.2, or a run --from plots --CDR 1 after a run without CDR)
ensure_regions() {
    local mode=""
    [[ -s "$REGIONS_MODE" ]] && mode="$(cat "$REGIONS_MODE")"
    [[ -s "$UNITS" && "$mode" == "$REGIONS_KEY" ]] && return 0
    log "Regions are missing or were built with other settings - running the regions step first"
    step_regions
}
