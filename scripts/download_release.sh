#!/usr/bin/env bash
# Download one or more official assets for this repository. Run from a new directory.
set -euo pipefail
base=https://github.com/ypchan/sintax_silva144_gtdbr232/releases/download/v1.0.0
case "${1:-all}" in
  gtdb) files=(GTDB_R232_SINTAX.tar.gz);;
  arb) files=(GTDB_R232_ARB.tar.gz);;
  silva) files=(SILVA_144_SINTAX.tar.gz);;
  all) files=(GTDB_R232_SINTAX.tar.gz GTDB_R232_ARB.tar.gz SILVA_144_SINTAX.tar.gz);;
  *) echo "Usage: bash scripts/download_release.sh [all|gtdb|arb|silva]" >&2; exit 2;;
esac
mkdir -p downloads
cd downloads
checks=$(mktemp)
trap 'rm -f "$checks"' EXIT
curl -fsSL --retry 3 "$base/SHA256SUMS" -o "$checks"
for file in "${files[@]}"; do
    hash=$(awk -v f="$file" '$2 == f {print $1}' "$checks")
    [[ $hash =~ ^[0-9a-f]{64}$ ]] || { echo "Missing checksum for $file" >&2; exit 1; }
    if [[ ! -e $file ]]; then
        curl -fL --retry 3 -C - "$base/$file" -o "$file.part"
        printf '%s  %s\n' "$hash" "$file.part" | sha256sum -c -
        mv -n "$file.part" "$file"
    fi
    printf '%s  %s\n' "$hash" "$file" | sha256sum -c -
done
cp "$checks" SHA256SUMS
