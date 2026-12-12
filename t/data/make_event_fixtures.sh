#!/usr/bin/env bash
# Writes events/expected/<case>.tsv (or .err for a failing case) for every line of
# events/cases.tsv, with a delplot.R that still calls the events itself (before 1.2.0).
# Needs Rscript with plotrix, RColorBrewer and Biostrings.
#
#   make_event_fixtures.sh <delplot.R> [events dir]
set -euo pipefail
delplot=$1
dir=${2:-$(dirname "$0")/events}
tmp=$(mktemp -d)
trap 'rm -rf "$tmp"' EXIT
mkdir -p "$dir/expected"
Rscript -e 'cat(R.version.string, "Biostrings", format(packageVersion("Biostrings")), "\n")'
tail -n +2 "$dir/cases.tsv" | while IFS=$'\t' read -r case input fasta msize orihs orihe orils orile hplimit flank; do
    rm -f "$dir/expected/$case.tsv" "$dir/expected/$case.err"
    if Rscript "$delplot" "$msize" "$orihs" "$orihe" "$orils" "$orile" \
        "$dir/in/$input.cluster" "$dir/in/$input.breakpoint" "$case" "$hplimit" \
        "$dir/$fasta" "$flank" "$tmp" "$tmp" 2> "$tmp/stderr"; then
        cp "$tmp/$case.tsv" "$dir/expected/$case.tsv"
    else
        grep '^Error' "$tmp/stderr" | sed "s#$dir/in/##g" > "$dir/expected/$case.err"
    fi
    echo "$case: $(ls "$dir/expected/$case".*)"
done
