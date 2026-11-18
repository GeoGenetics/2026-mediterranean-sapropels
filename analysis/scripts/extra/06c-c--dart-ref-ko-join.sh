#!/bin/bash
# per library: DART read KO calls joined to BAM read -> reference; counts per reference, KO, is_damaged
set -euo pipefail
T=${DART_JOIN_DIR:?set DART_JOIN_DIR}
join_lib() {
    lab=$1 h=$2
    awk -F'\t' -v lab="$lab" 'NR==FNR {ref[$1]=$2; next}
        ($1 in ref) && $2 != "NA" {n[ref[$1] "\t" $2 "\t" $3]++}
        END {for (k in n) print lab "\t" k "\t" n[k]}' \
        <(zcat $T/$lab.bam_ref.tsv.gz) <(zcat $T/$h.read_ko.tsv.gz) > $T/$lab.ref_ko.tsv.tmp
    mv $T/$lab.ref_ko.tsv.tmp $T/$lab.ref_ko.tsv
}
export -f join_lib
export T
printf '%s\n' "MED-2021-2 82dca3e9fe" "MED-2021-6 28a2a73401" "MED-2022-4 710541f8cf" "MED-2021-8 1cb5254a9e" \
    "MED-2021-5 d8ee0695b3" "MED-2021-9 8d7503fe7e" "MED-2022-11 b6e7e08549" |
    xargs -P 7 -L 1 bash -c 'join_lib "$0" "$1"'
{ printf 'label\treference\tko\tis_damaged\tn\n'; cat $T/MED-*.ref_ko.tsv; } | gzip > $T/dart_ref_ko_counts.tsv.gz
