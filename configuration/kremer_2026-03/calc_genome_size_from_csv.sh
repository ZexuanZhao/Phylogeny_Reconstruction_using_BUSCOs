#!/usr/bin/env bash
set -euo pipefail

if [[ $# -lt 1 || $# -gt 3 ]]; then
    echo "Usage: $0 input.csv [output.csv] [threads]" >&2
    exit 1
fi

input_csv="$1"
output_csv="${2:-genome_sizes.csv}"
threads="${3:-$(nproc)}"

if [[ ! -f "$input_csv" ]]; then
    echo "ERROR: input file not found: $input_csv" >&2
    exit 1
fi

if ! [[ "$threads" =~ ^[0-9]+$ ]] || [[ "$threads" -lt 1 ]]; then
    echo "ERROR: threads must be a positive integer" >&2
    exit 1
fi

trim_quotes() {
    local s="$1"
    s="${s%$'\r'}"
    s="${s#\"}"
    s="${s%\"}"
    printf '%s' "$s"
}

count_fasta_bases() {
    local fasta="$1"
    awk '
        /^>/ { next }
        {
            gsub(/[[:space:]]/, "", $0)
            total += length($0)
        }
        END {
            print total + 0
        }
    ' "$fasta"
}

process_one() {
    local idx="$1"
    local total="$2"
    local line="$3"
    local tmpdir="$4"

    local raw_label raw_path extra
    IFS=, read -r raw_label raw_path extra <<< "$line"

    # This script assumes 2-column CSV with no commas inside fields.
    if [[ -n "${extra:-}" ]]; then
        echo "[${idx}/${total}] ERROR: extra comma(s) detected in input row: $line" >&2
        printf 'NA,NA,NA,NA\n' > "${tmpdir}/$(printf '%08d' "$idx").csv"
        return
    fi

    local label path bp mbp
    label="$(trim_quotes "$raw_label")"
    path="$(trim_quotes "$raw_path")"

    echo "[${idx}/${total}] START  ${label}" >&2

    if [[ ! -f "$path" ]]; then
        echo "[${idx}/${total}] WARN   missing file: ${path}" >&2
        printf '%s,%s,NA,NA\n' "$label" "$path" > "${tmpdir}/$(printf '%08d' "$idx").csv"
        return
    fi

    bp="$(count_fasta_bases "$path")"
    mbp="$(awk -v n="$bp" 'BEGIN { printf "%.6f", n / 1000000 }')"

    printf '%s,%s,%s,%s\n' "$label" "$path" "$bp" "$mbp" > "${tmpdir}/$(printf '%08d' "$idx").csv"
    echo "[${idx}/${total}] DONE   ${label}  ${bp} bp" >&2
}

export -f trim_quotes
export -f count_fasta_bases
export -f process_one

tmpdir="$(mktemp -d)"
trap 'rm -rf "$tmpdir"' EXIT

mapfile -t lines < <(tail -n +2 "$input_csv" | sed '/^[[:space:]]*$/d')
total="${#lines[@]}"

echo "Found ${total} records; using ${threads} threads." >&2

for i in "${!lines[@]}"; do
    idx=$((i + 1))

    process_one "$idx" "$total" "${lines[$i]}" "$tmpdir" &

    while [[ "$(jobs -rp | wc -l)" -ge "$threads" ]]; do
        wait -n
    done
done

wait

{
    echo "Label,Path,Genome_size_bp,Genome_size_Mbp"
    for f in "$tmpdir"/*.csv; do
        cat "$f"
    done
} > "$output_csv"

echo "Finished. Output written to: $output_csv" >&2
