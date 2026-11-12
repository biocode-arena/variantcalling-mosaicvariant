#!/usr/bin/env bash
set -euo pipefail
here="$(cd "$(dirname "$0")" && pwd)"
tmp="$(mktemp "${TMPDIR:-/tmp}/variantcaller.XXXXXXXX.vcf")"
raw=""
cleanup() { rm -f "$tmp"; if [[ -n "$raw" ]]; then rm -f "$raw"; fi; }
trap cleanup EXIT
if (( $4 <= 1 )); then
    raw="$(mktemp "${TMPDIR:-/tmp}/variantcaller.XXXXXXXX.bam")"
    python3 "$here/decompress.py" "$1" > "$raw"
    "$here/caller" "$1" "$2" "$tmp" "$4" < "$raw"
    "$here/realign" "$1" "$2" "$tmp" "$3" "$4" < "$raw"
else
    python3 "$here/decompress.py" "$1" | "$here/caller" "$1" "$2" "$tmp" "$4"
    python3 "$here/decompress.py" "$1" | "$here/realign" "$1" "$2" "$tmp" "$3" "$4"
fi
