#!/bin/bash
# Usage: dict_sequence_count.sh <outputs.json> <output name> <expected count>
# Passes if the output is a sequence dictionary with exactly <expected count>
# `@SQ` lines.
set -euo pipefail
. "$TEST_BIN/lib.sh"

path=$(output_path "$1" "$2")
expected=$3
count=$(grep -c '^@SQ' "$path" || true)
[ "$count" -eq "$expected" ] \
    || fail "\`$2\` has $count @SQ lines, expected $expected ($path)"
