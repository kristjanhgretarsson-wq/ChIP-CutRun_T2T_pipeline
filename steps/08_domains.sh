# =============================================================================
# Step "domains" (--domains 1, or --steps domains): broad domains per group with the
# Domain_Calling pipeline (histoneHMM, DOMAIN_PIPELINE in the config).
#   SampleFiles/DomainCalling/<antibody>_<assay>_<condition>.tsv
#        one Domain_Calling sample sheet per group: bam, sample (= the group), replicate
#   DomainCalls/domain_config.sh   Domain_Calling's own config.sh + the overrides below
#   DomainCalls/FinalDomains/<name>.all.domains.bed             domains per sample
#   DomainCalls/FinalDomains/Consensus/<group>.consensus.bed    domains per group
# Groups are the ChIPs only (inputs and IgG left out), optionally limited to
# DOMAIN_ANTIBODIES. The reads are those of <name>.all.bam: duplicates were already
# dropped (chip) or kept (cutrun) there, so Domain_Calling runs with --keep-dups, and
# MAPQ >= DOMAIN_MIN_MAPQ (0: centromeric repeats included).
# Domain_Calling skips outputs that exist. It is told to redo a group (--force) when a
# BAM or the overrides are newer than the group's results.
# =============================================================================

DOMAIN_SHEETS="$OUTDIR/SampleFiles/DomainCalling"
DOMAIN_OUT="$OUTDIR/DomainCalls"
declare -A DOMAIN_MEMBERS=()   # here, not with declare -gA in the function: bash 4.2 keeps that one local

# Fills DOMAIN_GROUPS (sheet order) and DOMAIN_MEMBERS[group] = sample indices.
load_domain_groups() {
    local i a g r
    local -A seen=()
    DOMAIN_GROUPS=(); DOMAIN_MEMBERS=()
    for a in $DOMAIN_ANTIBODIES; do
        [[ " ${ANTIBODIES[*]:-} " == *" $a "* ]] || die "DOMAIN_ANTIBODIES: no ChIP with antibody '$a' in the sample sheet (antibodies: ${ANTIBODIES[*]:-none})"
    done
    for i in "${!S_NAME[@]}"; do
        [[ "${S_ROLE[$i]}" == chip ]] || continue
        [[ -z "$DOMAIN_ANTIBODIES" || " $DOMAIN_ANTIBODIES " == *" ${S_AB[$i]} "* ]] || continue
        g="${S_AB[$i]}_${S_ASSAY[$i]}_${S_COND[$i]}"; g="${g//[^A-Za-z0-9._-]/_}"
        r="$g/${S_REP[$i]}"
        [[ -z "${seen[$r]+x}" ]] || die "domain calling: ${seen[$r]} and ${S_NAME[$i]} are both replicate ${S_REP[$i]} of $g"
        seen[$r]="${S_NAME[$i]}"
        [[ -n "${DOMAIN_MEMBERS[$g]+x}" ]] || { DOMAIN_GROUPS+=("$g"); DOMAIN_MEMBERS[$g]=""; }
        DOMAIN_MEMBERS[$g]+=" $i"
    done
    (( ${#DOMAIN_GROUPS[@]} > 0 )) || die "domain calling: no ChIP samples in the sample sheet"
}

# Start-up check and overview (also with --dry-run)
print_domain_groups() {
    local g i names
    log "Domain calling: $DOMAIN_PIPELINE, MAPQ >= $DOMAIN_MIN_MAPQ, one sample file per group in $DOMAIN_SHEETS"
    for g in "${DOMAIN_GROUPS[@]}"; do
        names=""; for i in ${DOMAIN_MEMBERS[$g]}; do names+=" ${S_NAME[$i]}"; done
        log "  $g:$names"
    done
}

# Replace FILE with stdin only if the content differs, so its date says when it changed
write_if_changed() {
    local tmp="$1.tmp"
    cat > "$tmp"
    if cmp -s "$tmp" "$1"; then rm -f "$tmp"; else mv "$tmp" "$1"; fi
}

step_domains() {
    local runner="$DOMAIN_PIPELINE/run_domain_calling.sh" conf="$DOMAIN_OUT/domain_config.sh"
    local g i s b f sheet cons args redo chroms='^chr([0-9]+|[XY])$' failed=()
    [[ "$DROP_CHRY" == 1 ]] && chroms='^chr([0-9]+|X)$'   # all.bam has no chrY reads
    if [[ "$DIPLOID" == 1 ]]; then
        # diploid genome: the contigs (e.g. GenBank accessions) of those chromosomes, both copies
        chroms="$(awk -F'\t' -v re="$chroms" '$2 ~ re { gsub(/[.]/, "[.]", $1); printf "%s%s", (n++ ? "|" : ""), $1 }' \
                  "$CONTIG_CHROM_FILE")"
        [[ -n "$chroms" ]] || die "no chromosome contigs in $CONTIG_CHROM_FILE for domain calling"
        chroms="^($chroms)\$"
    fi
    for g in "${DOMAIN_GROUPS[@]}"; do
        for i in ${DOMAIN_MEMBERS[$g]}; do
            b="$(bam "${S_NAME[$i]}" all)"
            [[ -s "$b" ]] || die "$b missing - run the preprocess step first"
        done
    done

    mkdir -p "$DOMAIN_SHEETS" "$DOMAIN_OUT"
    write_if_changed "$conf" <<CONF
# Written by ChIP_T2T_pipeline (step domains): Domain_Calling's settings + overrides.
source "$DOMAIN_PIPELINE/config.sh"
MIN_MAPQ=$DOMAIN_MIN_MAPQ
CHROM_REGEX='$chroms'
CONF

    for g in "${DOMAIN_GROUPS[@]}"; do
        sheet="$DOMAIN_SHEETS/$g.tsv"
        {
            printf 'bam\tsample\treplicate\n'
            for i in ${DOMAIN_MEMBERS[$g]}; do
                printf '%s\t%s\t%s\n' "$(bam "${S_NAME[$i]}" all)" "$g" "${S_REP[$i]}"
            done
        } | write_if_changed "$sheet"
    done
    log "Domain calling sample files: $DOMAIN_SHEETS (${#DOMAIN_GROUPS[@]} groups)"

    for g in "${DOMAIN_GROUPS[@]}"; do
        sheet="$DOMAIN_SHEETS/$g.tsv"
        args=(--genome t2t --sampleFile "$sheet" --config "$conf" --outdir "$DOMAIN_OUT" --keep-dups)
        redo="$FORCE"
        if [[ "$redo" != 1 ]]; then
            for i in ${DOMAIN_MEMBERS[$g]}; do
                s="${S_NAME[$i]}"; b="$(bam "$s" all)"
                for f in "$DOMAIN_OUT/$s.all/counts/count_stats.tsv" "$DOMAIN_OUT/FinalDomains/$s.all.domains.bed"; do
                    [[ -e "$f" ]] || continue
                    if [[ "$b" -nt "$f" || "$conf" -nt "$f" ]]; then
                        log "[$g] BAM or settings newer than the domains of $s: redoing the group"
                        redo=1; break 2
                    fi
                done
            done
        fi
        cons="$DOMAIN_OUT/FinalDomains/Consensus/$g.consensus"
        if [[ "$redo" == 1 ]]; then
            # old BEDs go first: if a sample now fails, they must not end up in the consensus
            args+=(--force)
            rm -f "$cons.bed" "$cons.tsv"
            for i in ${DOMAIN_MEMBERS[$g]}; do rm -f "$DOMAIN_OUT/FinalDomains/${S_NAME[$i]}.all.domains.bed"; done
        elif [[ -e "$cons.bed" && "$sheet" -nt "$cons.bed" ]]; then
            rm -f "$cons.bed" "$cons.tsv"   # Domain_Calling doesn't notice a changed replicate list
        fi

        log "Domain calling: $g"
        if ! bash "$runner" "${args[@]}" 2>&1 | tee "$OUTDIR/logs/domains.$g.log" >&2; then
            warn "domain calling failed for $g, see $OUTDIR/logs/domains.$g.log"
            failed+=("$g")
        fi
    done
    (( ${#failed[@]} == 0 )) || die "domain calling failed for: ${failed[*]} (rerun with --steps domains)"
    log "Domains: $DOMAIN_OUT/FinalDomains (per sample), $DOMAIN_OUT/FinalDomains/Consensus (per group)"
}
