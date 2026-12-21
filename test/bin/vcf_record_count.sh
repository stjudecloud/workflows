#!/bin/bash
# Usage: vcf_record_count.sh <outputs.json> <output name> <expected count>
# Passes if the output VCF (plain or compressed) has exactly <expected count>
# records. Use `>N` for "more than N" (quote it in YAML).
set -euo pipefail
. "$TEST_BIN/lib.sh"

path=$(output_path "$1" "$2")
expected=$3
# `awk` always exits 0 (unlike `grep -c` with no matches), so with `pipefail`
# a failure here can only come from reading the file, such as truncated gzip.
count=$(read_maybe_gz "$path" | awk '!/^#/ { n++ } END { print n + 0 }') \
    || fail "could not read \`$2\` ($path)"
if [[ "$expected" == ">"* ]]; then
    [ "$count" -gt "${expected#>}" ] \
        || fail "\`$2\` has $count records, expected more than ${expected#>} ($path)"
else
    [ "$count" -eq "$expected" ] \
        || fail "\`$2\` has $count records, expected $expected ($path)"
fi
