#!/bin/bash
set -euo pipefail
# read name -> reference for each library BAM (one row per read, first alignment)
while read lab f; do
  samtools view -F 0x900 ${BAM_DIR:?set BAM_DIR}/$f.dedup.filtered.bam | awk -F'\t' '!s[$1]++{print $1"\t"$3}' | gzip -1 > ${DART_JOIN_DIR:?set DART_JOIN_DIR}/$lab.bam_ref.tsv.gz
done <<LIBS
MED-2021-2 MED-2021-2-ver15-2LFQY-210811_S2
MED-2021-6 MED-2021-6-ver15-2LFQY-210811_S6
MED-2022-4 MED-2022-4_S6
MED-2021-8 MED-2021-8-ver15-2LFQY-210811_S8
MED-2021-5 MED-2021-5-ver15-2LFQY-210811_S5
MED-2021-9 MED-2021-9-ver15-2LFQY-210811_S9
MED-2022-11 MED-2022-11_S9
LIBS
touch ${DART_JOIN_DIR:?set DART_JOIN_DIR}/bam.done
