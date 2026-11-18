#!/usr/bin/env bash
# Recompute the SHA-256 and size of every input in inputs.tsv from DATA_DIR
# (curated/ from the repository) and rewrite the manifest.
#
#   bash .scripts/hash_inputs.sh DATA_DIR

set -euo pipefail

analysis="$(cd "$(dirname "$0")/.." && pwd)"
data_dir="$(cd "$1" && pwd)"
manifest="$analysis/inputs.tsv"
updated="$(mktemp)"

head -n 1 "$manifest" > "$updated"
tail -n +2 "$manifest" |
  while IFS=$'\t' read -r id path _sha _bytes kind description; do
    if [[ "$path" == curated/* ]]; then file="$analysis/$path"; else file="$data_dir/$path"; fi
    printf '%s\t%s\t%s\t%s\t%s\t%s\n' "$id" "$path" \
      "$(sha256sum "$file" | cut -d' ' -f1)" "$(stat -L -c %s "$file")" "$kind" "$description"
  done >> "$updated"

mv "$updated" "$manifest"
