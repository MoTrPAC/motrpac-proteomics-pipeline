#!/usr/bin/env bash
# Run a FragPipe label-free workflow on a set of raw files (the FragPipe task of wdl/proteomics_fragpipe.wdl).
#
#   run_fragpipe.sh --package FragPipe-25.0-linux.zip --workflow-name LFQ-MBR [--overrides file] \
#                   --fasta proteome.fasta --metadata metadata_sample.txt --sample-types Sample,QC-PlateControl \
#                   --raw-list raw_files.txt --threads 16 --ram 60 --out fragpipe_output
#
# Steps:
#  1. unpack the user's licensed FragPipe package (a .zip, or an unpacked folder);
#  2. add reversed decoys (prefix rev_) to the FASTA with Philosopher; the FASTA must already hold its
#     contaminants, so none are added;
#  3. copy the built-in workflow <workflow-name>.workflow from the package and apply the overrides
#     (key=value lines replace or add settings), then point it to the decoy FASTA;
#  4. write the FragPipe manifest: one row per raw file whose sample_type is in --sample-types, with the
#     sample_id (characters other than letters, digits, '_' and '-' replaced by '_') as the experiment name;
#     the mapping is also written to <out>/experiments.tsv for the table step;
#  5. run FragPipe in headless mode;
#  6. keep the logs and settings in <out>.
# Every raw file of the selected sample types must be given in --raw-list (one path per line), and every
# given raw file must be in metadata_sample.txt.
set -euo pipefail

die() { echo "run_fragpipe.sh: $*" >&2; exit 1; }

PACKAGE="" WF_NAME="" OVERRIDES="" FASTA="" METADATA="" TYPES="Sample,QC-PlateControl" RAW_LIST="" THREADS=0 RAM=0 OUT=""
while [ $# -gt 0 ]; do
  case "$1" in
    --package) PACKAGE=$2; shift 2 ;;
    --workflow-name) WF_NAME=$2; shift 2 ;;
    --overrides) OVERRIDES=$2; shift 2 ;;
    --fasta) FASTA=$2; shift 2 ;;
    --metadata) METADATA=$2; shift 2 ;;
    --sample-types) TYPES=$2; shift 2 ;;
    --raw-list) RAW_LIST=$2; shift 2 ;;
    --threads) THREADS=$2; shift 2 ;;
    --ram) RAM=$2; shift 2 ;;
    --out) OUT=$2; shift 2 ;;
    *) die "unknown option $1" ;;
  esac
done
for v in PACKAGE WF_NAME FASTA METADATA RAW_LIST OUT; do [ -n "${!v}" ] || die "--$(echo $v | tr 'A-Z_' 'a-z-') is required"; done
mkdir -p "$OUT"
OUT=$(cd "$OUT" && pwd)
WORK=$(pwd)

echo "== 1. FragPipe package"
if [ -d "$PACKAGE" ]; then
  FP=$(cd "$PACKAGE" && pwd)
else
  unzip -q "$PACKAGE" -d "$WORK/fragpipe_install"
  FP=$(dirname "$(ls -d "$WORK"/fragpipe_install/*/bin/fragpipe | head -1)")/..
  FP=$(cd "$FP" && pwd)
fi
[ -x "$FP/bin/fragpipe" ] || die "no bin/fragpipe in the FragPipe package"
PHILOSOPHER=$(ls "$FP"/tools/supporting/philosopher/philosopher-* | head -1)
[ -f "$FP/workflows/$WF_NAME.workflow" ] || die "the package has no workflow $WF_NAME"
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

echo "== 3. Workflow $WF_NAME"
WF="$OUT/fragpipe.workflow"
cp "$FP/workflows/$WF_NAME.workflow" "$WF"
set_key() {  # replace key=... or append it
  local key=$1 value=$2
  if grep -q -E "^${key//./\\.}=" "$WF"; then
    awk -v k="$key" -v v="$value" 'BEGIN{FS=OFS="="} $1==k {print k"="v; next} {print}' "$WF" > "$WF.tmp" && mv "$WF.tmp" "$WF"
  else
    echo "$key=$value" >> "$WF"
  fi
}
if [ -n "$OVERRIDES" ]; then
  while IFS= read -r line || [ -n "$line" ]; do
    line=${line%$'\r'}
    case "$line" in ''|\#*) continue ;; esac
    set_key "${line%%=*}" "${line#*=}"
    echo "override: $line"
  done < "$OVERRIDES"
fi
set_key database.db-path "$DB"

echo "== 4. Manifest"
# MSFragger writes temporary files next to each spectral file, so each raw file must sit in a writable
# folder. A raw file in a writable folder (as Cromwell's localized inputs are) is used where it is; one in a
# read-only folder is copied into the working folder. Symbolic links do not work: the Thermo reader fails
# on them ("Could not get ThermoIndex").
mkdir -p "$WORK/spectra"
: > "$WORK/spectra.list"
while IFS= read -r p || [ -n "$p" ]; do
  [ -n "$p" ] || continue
  [ -f "$p" ] || die "raw file not found: $p"
  p="$(cd "$(dirname "$p")" && pwd)/$(basename "$p")"
  if [ -w "$(dirname "$p")" ]; then
    echo "$p" >> "$WORK/spectra.list"
  else
    echo "read-only folder, copying: $p"
    cp "$p" "$WORK/spectra/"
    echo "$WORK/spectra/$(basename "$p")" >> "$WORK/spectra.list"
  fi
done < "$RAW_LIST"
awk -F'\t' -v types="$TYPES" -v rawlist="$WORK/spectra.list" -v manifest="$OUT/fragpipe.manifest" -v map="$OUT/experiments.tsv" '
  BEGIN {
    n = split(types, t, ","); for (i = 1; i <= n; i++) keep[t[i]] = 1
    while ((getline p < rawlist) > 0) { if (p == "") continue; b = p; sub(/.*\//, "", b); if (b in given) { print "raw file given twice: " b > "/dev/stderr"; exit 2 } given[b] = p; ngiven++ }
    print "raw_file\tsample_id\tsample_type\texperiment" > map
  }
  NR == 1 { for (i = 1; i <= NF; i++) col[$i] = i; if (!("raw_file" in col) || !("sample_id" in col) || !("sample_type" in col)) { print "metadata lacks raw_file, sample_id or sample_type" > "/dev/stderr"; exit 2 } next }
  {
    b = $(col["raw_file"]); sub(/.*\//, "", b); listed[b] = 1
    if (!($(col["sample_type"]) in keep)) next
    if (!(b in given)) { print "raw file of a selected sample not given: " b > "/dev/stderr"; exit 2 }
    e = $(col["sample_id"]); gsub(/[^A-Za-z0-9_-]/, "_", e)
    if (e in seen) { print "two samples give the same experiment name: " e > "/dev/stderr"; exit 2 }
    seen[e] = 1; used[b] = 1
    print given[b] "\t" e "\t\tDDA" > manifest
    print b "\t" $(col["sample_id"]) "\t" $(col["sample_type"]) "\t" e > map
    nkeep++
  }
  END { for (b in given) if (!(b in used)) { print "raw file not selected by metadata/sample types: " b > "/dev/stderr"; exit 2 }
        print nkeep " runs in the manifest" }
' "$METADATA"

echo "== 5. FragPipe"
"$FP/bin/fragpipe" --headless --workflow "$WF" --manifest "$OUT/fragpipe.manifest" --workdir "$OUT" \
  --threads "$THREADS" --ram "$RAM" 2>&1 | tee "$OUT/fragpipe_console.log"
status=${PIPESTATUS[0]}
[ "$status" -eq 0 ] || die "FragPipe exited with status $status"
for f in combined_protein.tsv combined_peptide.tsv combined_ion.tsv; do
  [ -s "$OUT/$f" ] || die "FragPipe did not write $f"
done
echo "== done: $(ls "$OUT" | wc -l) entries in $OUT"
