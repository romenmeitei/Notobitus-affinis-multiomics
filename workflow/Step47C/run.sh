#!/usr/bin/env bash
set -euo pipefail
cd "$(dirname "$0")"
sha256sum --quiet -c SHA256SUMS
out=$(mktemp -d "$PWD/Step48_XXXXXXXX")
echo "Output $out"
if [[ ${1:-} != --dry-run ]]; then iqtree3 --version > "$out/version.txt"; fi
for f in inputs/*.faa; do
 name=$(basename "$f" .faa)
 [[ $name == Cytidylyltransferase_Primary_80 ]] && continue
 cmd=(iqtree3 -s "$f" -st AA -m MFP -B 1000 -alrt 1000 -bnni -T 2 -seed 47048 -pre "$out/$name")
 printf '%q ' "${cmd[@]}" >> "$out/commands.txt"; echo >> "$out/commands.txt"
 echo "$name"
 [[ ${1:-} == --dry-run ]] && continue
 "${cmd[@]}" > "$out/$name.console" 2>&1 || { tail -40 "$out/$name.console"; exit 1; }
 test -s "$out/$name.treefile" && test -s "$out/$name.iqtree" || exit 1
done
if [[ ${1:-} != --dry-run ]]; then
 tar -czf "$out.tar.gz" -C "$out" .
 echo "Results $out.tar.gz"
fi
