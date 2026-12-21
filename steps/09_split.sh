# =============================================================================
# Step "split" (last step of every run; SPLIT=0 or --split 0 turns it off): the results
# of each antibody in a folder of their own, SPLIT_DIR/<antibody>/ (default by_antibody/),
# with the same layout as the project folder (bam/, bigwig/, qc/, figures/, diff/, ...).
#   - Files of one sample or one antibody: a symlink to the original. A sample belongs to
#     the antibody of its ChIPs; an input to every antibody whose ChIPs it is paired with;
#     an IgG to every antibody of the same assay (as in the coverage heatmaps).
#   - Tables over several antibodies (qc_summary.tsv, scale_factors.tsv, counts.tsv,
#     *_per_unit.tsv, diff summary.tsv, ...): a real file cut to that antibody's samples.
#   - Everything else (correlation, PCA, fingerprint, the log2ratio heatmap of all ChIPs,
#     regions/, reference/, pipeline.log): SPLIT_DIR/all_antibodies/, a symlink to it in
#     every antibody folder.
#   - SPLIT_DIR/<antibody>/samples.tsv lists the samples of that antibody.
# The symlinks are relative, so the project folder can be moved as a whole. The originals
# stay where they are (the pipeline needs them to resume). SPLIT_DIR is rebuilt on every
# run: don't put files of your own in it. Copy real files out with: cp -rL / rsync -L
# =============================================================================

SPLIT_SOURCES=(trimmed subsampled bam bigwig qc figures diff regions reference logs SampleFiles DomainCalls)
SPLIT_SHARED=all_antibodies

ab_tag() { echo "${1//[^A-Za-z0-9._-]/_}"; }   # folder name of an antibody, as in the figures

# split_members: one line per antibody and sample: tag, sample, role, antibody
split_members() {
    local ab i j assays
    for ab in ${ANTIBODIES[@]+"${ANTIBODIES[@]}"}; do
        assays=" "
        for i in "${!S_NAME[@]}"; do
            [[ "${S_ROLE[$i]}" == chip && "${S_AB[$i]}" == "$ab" ]] || continue
            printf "%s\t%s\tchip\t%s\n" "$(ab_tag "$ab")" "${S_NAME[$i]}" "$ab"
            assays+="${S_ASSAY[$i]} "
            if [[ "${S_INPUT[$i]}" != "-" && -n "${S_INPUT[$i]}" ]]; then
                printf "%s\t%s\tinput\t%s\n" "$(ab_tag "$ab")" "${S_INPUT[$i]}" "$ab"
            fi
        done
        for j in "${!S_NAME[@]}"; do
            if [[ "${S_ROLE[$j]}" == igg && "$assays" == *" ${S_ASSAY[$j]} "* ]]; then
                printf "%s\t%s\tigg\t%s\n" "$(ab_tag "$ab")" "${S_NAME[$j]}" "$ab"
            fi
        done
    done | awk -F'\t' '!seen[$1 FS $2]++'
}

print_split_groups() {
    [[ "${SPLIT:-1}" == 1 ]] || return 0
    log "Results per antibody (split) in ${OUTDIR}/${SPLIT_DIR}/:"
    split_members | awk -F'\t' '
        { if (!($1 in m)) o[++n] = $1; m[$1] = m[$1] (m[$1] == "" ? "" : ", ") $2 ($3 == "chip" ? "" : " (" $3 ")") }
        END { for (i = 1; i <= n; i++) print "  " o[i] "/: " m[o[i]] }' | while IFS= read -r l; do log "$l"; done
}

# How a table is cut to one antibody: rows (first column = a sample name), mark (a 'mark'
# or 'antibody' column without a sample column), cols (sample names as column headers) or
# none (not per sample: shared)
table_mode() {   # table_mode <file> <all samples file>
    awk -F'\t' 'NR == FNR { s[$1] = 1; next }
        FNR == 1 { for (i = 1; i <= NF; i++) { h = $i; gsub(/^#|\047/, "", h); h = tolower(h)
                       if (i == 1 && (h == "name" || h == "sample")) { print "rows"; exit }
                       if (h == "mark" || h == "antibody") mk = 1 }
                   for (i = 1; i <= NF; i++) { h = $i; gsub(/^#|\047/, "", h); if (h in s) { print "cols"; exit } }
                   print (mk ? "mark" : "none"); exit }' "$2" "$1"
}

cut_table() {   # cut_table <mode> <file> <member file> <antibody> <all samples file> > out
    awk -F'\t' -v OFS='\t' -v mode="$1" -v ab="$4" '
        FILENAME == ARGV[1] { mem[$1] = 1; next }
        FILENAME == ARGV[2] { all[$1] = 1; next }
        FNR == 1 {
            n = 0
            for (i = 1; i <= NF; i++) { h = $i; gsub(/^#|\047/, "", h)
                if (mode == "cols") { if (!(h in all) || (h in mem)) keep[++n] = i }
                if (mode == "mark" && (tolower(h) == "mark" || tolower(h) == "antibody")) mc = i }
            if (mode != "cols") { print; next }
        }
        mode == "rows" && FNR > 1 { if ($1 in mem) print; next }
        mode == "mark" && FNR > 1 { if ($mc == ab) print; next }
        mode == "cols" { l = $keep[1]; for (i = 2; i <= n; i++) l = l OFS $keep[i]; print l }
    ' "$3" "$5" "$2"
}

step_split() {
    local root="$OUTDIR/$SPLIT_DIR" tmp
    [[ "$SPLIT_DIR" =~ ^[A-Za-z0-9._-]+$ && "$SPLIT_DIR" != . && "$SPLIT_DIR" != .. ]] \
        || die "SPLIT_DIR must be one folder name inside the output folder (got '$SPLIT_DIR')"
    for tmp in "${SPLIT_SOURCES[@]}"; do
        [[ "$SPLIT_DIR" != "$tmp" ]] || die "SPLIT_DIR can't be the pipeline folder '$tmp'"
    done
    if [[ -e "$root" ]]; then
        [[ -f "$root/.made_by_split" ]] \
            || die "$root exists but wasn't made by this step - move it away or set SPLIT_DIR"
        rm -rf "$root"
    fi
    (( ${#ANTIBODIES[@]} > 0 )) || { warn "no ChIP samples - nothing to split"; return 0; }
    mkdir -p "$root/$SPLIT_SHARED"; : > "$root/.made_by_split"
    tmp="$root/.work"; mkdir -p "$tmp"

    split_members > "$tmp/members.tsv"
    printf "%s\n" "${S_NAME[@]}" > "$tmp/samples.txt"
    local tag ab
    while IFS=$'\t' read -r tag ab; do
        mkdir -p "$root/$tag"
        ln -s "../$SPLIT_SHARED" "$root/$tag/$SPLIT_SHARED"
        awk -F'\t' -v t="$tag" '$1 == t { print $2 }' "$tmp/members.tsv" > "$tmp/$tag.members"
        # the sample-sheet details of each member
        {
            printf "name\trole\tantibody\tcondition\treplicate\tassay\tinput\n"
            local s i
            while read -r s; do
                for i in "${!S_NAME[@]}"; do
                    [[ "${S_NAME[$i]}" == "$s" ]] || continue
                    printf "%s\t%s\t%s\t%s\t%s\t%s\t%s\n" "$s" "${S_ROLE[$i]}" "${S_AB[$i]}" "${S_COND[$i]}" \
                        "${S_REP[$i]}" "${S_ASSAY[$i]}" "${S_INPUT[$i]}"
                done
            done < "$tmp/$tag.members"
        } > "$root/$tag/samples.tsv"
    done < <(awk -F'\t' '!seen[$1]++ { print $1 "\t" $4 }' "$tmp/members.tsv")

    # Every output file, relative to OUTDIR (hidden and unfinished files left out)
    local srcs=() d
    for d in "${SPLIT_SOURCES[@]}"; do if [[ -d "$OUTDIR/$d" ]]; then srcs+=("$d"); fi; done
    {
        (( ${#srcs[@]} == 0 )) || (cd "$OUTDIR" && find "${srcs[@]}" \( -type f -o -type l \) \
            ! -name '.*' ! -name '*.tmp' ! -path '*/.*/*' | LC_ALL=C sort)
        if [[ -f "$OUTDIR/pipeline.log" ]]; then echo pipeline.log; fi
    } > "$tmp/files.txt"

    # Classify each file: S <tag> (a sample's file, once per antibody of that sample),
    # A <tag> (names an antibody), T (a table to cut), X (shared)
    awk -F'\t' -v OFS='\t' '
        FILENAME == ARGV[1] { ab[$2] = ab[$2] " " $1; tags[$1] = 1; next }
        FILENAME == ARGV[2] { smp[$1] = 1; next }
        {
            p = $0; nc = split(p, c, "/"); best = ""
            for (k = 1; k <= nc; k++) for (s in smp)
                if (c[k] == s || index(c[k], s ".") == 1 || index(c[k], s "_R1") == 1 || index(c[k], s "_R2") == 1)
                    if (length(s) > length(best)) best = s
            if (best != "") {
                if (ab[best] == "") { print "X", "-", p; next }
                n = split(ab[best], t, " "); for (k = 1; k <= n; k++) print "S", t[k], p
                next
            }
            hit = 0
            for (g in tags) {
                re = g; gsub(/\./, "[.]", re); re = "(^|[._])" re "([._]|$)"
                for (k = 1; k <= nc; k++) if (c[k] ~ re) { print "A", g, p; hit = 1; break }
            }
            if (hit) next
            if (p ~ /\.(tsv|tab)$/ && p !~ /^(regions|reference)\//) print "T", "-", p
            else print "X", "-", p
        }' "$tmp/members.tsv" "$tmp/samples.txt" "$tmp/files.txt" > "$tmp/plan.tsv"

    # Tables: cut per antibody, or shared when they aren't per sample
    local kind p mode n_tab=0
    while IFS=$'\t' read -r kind tag p; do
        [[ "$kind" == T ]] || continue
        mode="$(table_mode "$OUTDIR/$p" "$tmp/samples.txt")"
        if [[ "$mode" == none ]]; then printf "X\t-\t%s\n" "$p" >> "$tmp/plan.tsv"; continue; fi
        while IFS=$'\t' read -r tag ab; do
            mkdir -p "$root/$tag/$(dirname "$p")"
            cut_table "$mode" "$OUTDIR/$p" "$tmp/$tag.members" "$ab" "$tmp/samples.txt" > "$root/$tag/$p"
        done < <(awk -F'\t' '!seen[$1]++ { print $1 "\t" $4 }' "$tmp/members.tsv")
        n_tab=$((n_tab + 1))
    done < <(grep '^T' "$tmp/plan.tsv" || true)

    # Links: one relative symlink per file (target, link), folders made in one go
    awk -F'\t' -v OFS='\t' -v sh="$SPLIT_SHARED" '
        $1 == "T" { next }
        { d = ($1 == "X") ? sh : $2; up = "../../"; n = gsub(/\//, "/", $3)
          for (k = 0; k < n; k++) up = up "../"
          print up $3, d "/" $3 }' "$tmp/plan.tsv" > "$tmp/links.tsv"
    (cd "$root" && cut -f2 "$tmp/links.tsv" | sed 's|/[^/]*$||' | LC_ALL=C sort -u | xargs -d '\n' mkdir -p)
    local target link
    while IFS=$'\t' read -r target link; do ln -s "$target" "$root/$link"; done < "$tmp/links.tsv"
    local n_link n_shared
    n_link=$(awk -F'\t' '$1 == "S" || $1 == "A"' "$tmp/plan.tsv" | wc -l)
    n_shared=$(awk -F'\t' '$1 == "X"' "$tmp/plan.tsv" | wc -l)
    rm -rf "$tmp"
    log "Results per antibody in $root/: $n_link links, $n_tab tables cut per antibody, $n_shared shared files in $SPLIT_SHARED/"
}
