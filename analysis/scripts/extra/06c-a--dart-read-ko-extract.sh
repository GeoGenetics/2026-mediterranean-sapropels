#!/bin/bash
# per library: DART best hit per read -> read id, KO, is_damaged (gz)
set -euo pipefail
h=$1
O=${DART_JOIN_DIR:?set DART_JOIN_DIR}
R=${DART_KEGG_DIR:?set DART_KEGG_DIR}
awk -F'\t' 'NR==FNR {ko[$1]=$2; next}
    FNR==1 {next}
    {id=$1; sub(/_[-+]_[0-9]+$/, "", id); if (id in seen) next; seen[id]=1
     k = ($2 in ko) ? ko[$2] : "NA"; print id "\t" k "\t" $18}' \
    ${KEGG_KO_GENES:?set KEGG_KO_GENES} $R/$h.read_damage.tsv | gzip -1 > $O/$h.read_ko.tsv.gz.tmp
mv $O/$h.read_ko.tsv.gz.tmp $O/$h.read_ko.tsv.gz
