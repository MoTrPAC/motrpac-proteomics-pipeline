#!/usr/bin/env bash
# Run FragPipe's LFQ-MBR workflow on a set of raw files (the FragPipe task of wdl/proteomics_fragpipe.wdl).
#
#   run_fragpipe.sh --package FragPipe-25.0-linux.zip --overrides file --fasta proteome.fasta \
#                   --metadata metadata_sample.txt --raw-list raw_files.txt --threads 16 --ram 60 \
#                   --out fragpipe_output
#
# Steps:
#  1. unpack the user's licensed FragPipe zip;
#  2. add reversed decoys (prefix rev_) to the FASTA with Philosopher; the FASTA must already hold its
#     contaminants, so none are added;
#  3. copy the built-in workflow from the package, apply the overrides (key=value lines replace or add settings)
#     and point it to the decoy FASTA;
#  4. write the FragPipe manifest: one row per raw file of --raw-list (one path per line), with its sample_id from
#     the metadata as the experiment name (characters other than letters, digits, '_' and '-' replaced by '_');
#     the names are also written to <out>/experiments.tsv for the table step;
#  5. run FragPipe in headless mode.
set -euo pipefail

die() { echo "run_fragpipe.sh: $*" >&2; exit 1; }

PACKAGE="" OVERRIDES="" FASTA="" METADATA="" RAW_LIST="" THREADS="" RAM="" OUT=""
while [ $# -gt 0 ]; do
  case "$1" in
    --package) PACKAGE=$2 ;;
    --overrides) OVERRIDES=$2 ;;
    --fasta) FASTA=$2 ;;
    --metadata) METADATA=$2 ;;
    --raw-list) RAW_LIST=$2 ;;
    --threads) THREADS=$2 ;;
    --ram) RAM=$2 ;;
    --out) OUT=$2 ;;
    *) die "unknown option $1" ;;
  esac
  shift 2
done
for v in PACKAGE OVERRIDES FASTA METADATA RAW_LIST THREADS RAM OUT; do
  [ -n "${!v}" ] || die "--$(echo $v | tr 'A-Z_' 'a-z-') is required"
done
mkdir -p "$OUT"
OUT=$(cd "$OUT" && pwd)
WORK=$(pwd)

echo "== 1. FragPipe package"
unzip -q "$PACKAGE" -d "$WORK/fragpipe_install"
FP=$(cd "$(dirname "$(ls -d "$WORK"/fragpipe_install/*/bin/fragpipe | head -1)")/.." && pwd)
[ -x "$FP/bin/fragpipe" ] || die "no bin/fragpipe in the FragPipe package"
PHILOSOPHER=$(ls "$FP"/tools/supporting/philosopher/philosopher-* | head -1)
echo "FragPipe package: $FP (tool versions are listed at the top of FragPipe's log)"

echo "== 2. Decoy database"
mkdir -p "$WORK/db"
cp "$FASTA" "$WORK/db/target.fasta"
( cd "$WORK/db" && "$PHILOSOPHER" workspace --init --nocheck >/dev/null \
  && "$PHILOSOPHER" database --custom target.fasta --prefix rev_ >/dev/null \
  && "$PHILOSOPHER" workspace --clean --nocheck >/dev/null )
DB=$(ls "$WORK"/db/*decoys*.fas 2>/dev/null | head -1)
[ -n "$DB" ] || die "Philosopher wrote no decoy database"
echo "targets+decoys: $(grep -c '^>' "$DB") entries ($(grep -c '^>rev_' "$DB") decoys)"

echo "== 3. Workflow LFQ-MBR"
WF="$OUT/fragpipe.workflow"
cp "$FP/workflows/LFQ-MBR.workflow" "$WF"
set_key() {  # replace key=... or append it
  local key=$1 value=$2
  if grep -q -E "^${key//./\\.}=" "$WF"; then
    awk -v k="$key" -v v="$value" 'BEGIN{FS=OFS="="} $1==k {print k"="v; next} {print}' "$WF" > "$WF.tmp" && mv "$WF.tmp" "$WF"
  else
    echo "$key=$value" >> "$WF"
  fi
}
while IFS= read -r line || [ -n "$line" ]; do
  line=${line%$'\r'}
  case "$line" in ''|\#*) continue ;; esac
  set_key "${line%%=*}" "${line#*=}"
  echo "override: $line"
done < "$OVERRIDES"
set_key database.db-path "$DB"

echo "== 4. Manifest"
# The raw files are used where they are. Their folder must be writable, because MSFragger writes temporary files
# next to them, and they cannot be symbolic links, which the Thermo reader cannot open.
awk -F'\t' -v rawlist="$RAW_LIST" -v manifest="$OUT/fragpipe.manifest" -v map="$OUT/experiments.tsv" '
  function fail(message) { print "run_fragpipe.sh: " message > "/dev/stderr"; failed = 1; exit 1 }
  function base(path) { sub(/.*\//, "", path); return path }
  NR == 1 { for (i = 1; i <= NF; i++) col[$i] = i
            if (!("raw_file" in col) || !("sample_id" in col)) fail("the metadata lacks raw_file or sample_id")
            next }
  { id[base($(col["raw_file"]))] = $(col["sample_id"]) }
  END {
    if (failed) exit 1
    print "raw_file\texperiment" > map
    while ((getline path < rawlist) > 0) {
      b = base(path)
      if (!(b in id)) fail("raw file not in the metadata: " b)
      e = id[b]; gsub(/[^A-Za-z0-9_-]/, "_", e)
      if (e in seen) fail("two samples give the same experiment name: " e)
      seen[e] = 1
      print path "\t" e "\t\tDDA" > manifest
      print b "\t" e > map
      n++
    }
    if (!n) fail("no raw files in " rawlist)
    print n " runs in the manifest"
  }' "$METADATA"

echo "== 5. FragPipe"
"$FP/bin/fragpipe" --headless --workflow "$WF" --manifest "$OUT/fragpipe.manifest" --workdir "$OUT" \
  --threads "$THREADS" --ram "$RAM" || die "FragPipe exited with status $?"
for f in combined_protein.tsv combined_peptide.tsv; do
  [ -s "$OUT/$f" ] || die "FragPipe did not write $f"
done
echo "== done: $(ls "$OUT" | wc -l) entries in $OUT"
