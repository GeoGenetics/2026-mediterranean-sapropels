#!/bin/bash
# KO -> KEGG module map for script 06c (ko_modules.tsv): KOs and their modules
# (modules_with_enzyme, column 5) from the DART-anvi'o hits of the seven
# GeoB15103 sapropel libraries in DART_ANVIO_DIR; one row per KO x module.
set -euo pipefail
T=${DART_JOIN_DIR:?set DART_JOIN_DIR}
(cd "${DART_ANVIO_DIR:?set DART_ANVIO_DIR}" && for h in 82dca3e9fe 28a2a73401 710541f8cf 1cb5254a9e d8ee0695b3 8d7503fe7e b6e7e08549; do awk -F"\t" "NR>1 && \$5!=\"\" && \$5!=\"None\" {print \$1\"\t\"\$5}" ${h}_hits.txt; done | sort -u) > $T/ko_modules_raw.tsv
{ printf 'ko\tmodule\n'; awk -F'\t' '{n=split($2,a,","); for(i=1;i<=n;i++) print $1"\t"a[i]}' $T/ko_modules_raw.tsv | sort -u; } > $T/ko_modules.tsv
