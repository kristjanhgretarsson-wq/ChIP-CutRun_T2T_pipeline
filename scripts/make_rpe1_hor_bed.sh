#!/usr/bin/env bash
# Active HOR arrays of RPE1v1.1 (GiuntaLab/RPE1, HumAS-HMMER live HORs) in the contig names
# of the NCBI assemblies GCA_050656345.1 (hap1) + GCA_050656315.1 (hap2): CM...1  start  end  family
set -euo pipefail
out="${1:-/home/ec2-user/Genomes/T2T_RPE1/RPE1v1.1_active_HOR.CM.bed}"
tmp="$(mktemp -d)"; trap 'rm -rf "$tmp"' EXIT
curl -fsSL https://raw.githubusercontent.com/GiuntaLab/RPE1/main/RPE1v1.1_FunctionalGenomics/Figure_2/data/stv_processed_with_mer_colors.tsv > "$tmp/stv.tsv"
for a in 345 315; do
    curl -fsSL "https://hgdownload.soe.ucsc.edu/hubs/GCA/050/656/$a/GCA_050656$a.1/GCA_050656$a.1.chromAlias.txt"
done | awk -F'\t' '!/^#/ { print $2 "\t" $1 }' > "$tmp/study2acc.tsv"     # chr1_hap1 -> CM116096.1
awk -F'\t' -v OFS='\t' 'FNR == NR { a[$1] = $2; next }
    FNR > 1 { if (!($1 in a)) { print "no accession for " $1 > "/dev/stderr"; exit 1 }
              n = $4; sub(/^#[0-9]+:/, "", n); sub(/\..*/, "", n); print a[$1], $2, $3, n }' \
    "$tmp/study2acc.tsv" "$tmp/stv.tsv" | sort -k1,1V -k2,2n \
  | awk -F'\t' -v OFS='\t' -v gap=50000 '   # monomers < 50 kb apart = one array; family = most bp
        function out(   k, b, f) { if (c == "") return; b = -1; for (k in bp) if (bp[k] > b) { b = bp[k]; f = k }
                                   print c, s, e, f; delete bp }
        { if ($1 == c && $2 <= e + gap) { if ($3 > e) e = $3; bp[$4] += $3 - $2; next }
          out(); c = $1; s = $2; e = $3; bp[$4] = $3 - $2 }
        END { out() }' > "$tmp/hor.bed"
mkdir -p "$(dirname "$out")"; mv "$tmp/hor.bed" "$out"
echo "$out: $(wc -l < "$out") arrays on $(cut -f1 "$out" | sort -u | wc -l) contigs"
