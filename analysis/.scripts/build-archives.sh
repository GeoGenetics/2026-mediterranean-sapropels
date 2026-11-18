#!/usr/bin/env bash
# Assemble the ERDA data package from inputs.tsv (supplementary tables) and
# figure-inputs.tsv (Fig. 2): copy every listed file (except curated/ and
# config/, which are in the repository), check its SHA-256, and pack data/
# and results/ as data.tar.gz and results.tar.gz.
#
#   bash .scripts/build-archives.sh SOURCE DEST
#
# SOURCE  directory holding the files at the paths listed in both manifests
# DEST    new directory for the package

set -euo pipefail

analysis="$(cd "$(dirname "$0")/.." && pwd)"
source_dir="$(cd "$1" && pwd)"
dest="$2"

if [[ -e "$dest" ]]; then
  echo "$dest already exists" >&2
  exit 1
fi
mkdir -p "$dest/stage"

for manifest in inputs.tsv figure-inputs.tsv; do
  tail -n +2 "$analysis/$manifest" | cut -f2,3
done | grep -Ev '^(curated|config)/' | sort -u |
  while IFS=$'\t' read -r path sha; do
    mkdir -p "$dest/stage/$(dirname "$path")"
    cp --dereference "$source_dir/$path" "$dest/stage/$path"
    echo "$sha  stage/$path"
  done > "$dest/SHA256SUMS.inputs"

(cd "$dest" && sha256sum --check --quiet SHA256SUMS.inputs)

for part in data results; do
  tar -C "$dest/stage" -czf "$dest/$part.tar.gz" "$part"
done
(cd "$dest" && sha256sum data.tar.gz results.tar.gz > SHA256SUMS)
echo "Package written to $dest"
