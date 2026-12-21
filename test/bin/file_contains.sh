#!/bin/bash
# Usage: file_contains.sh <outputs.json> <output name> <extended regex>
# Passes if the output file (plain or compressed) has a line matching the
# regular expression.
set -euo pipefail
. "$TEST_BIN/lib.sh"

path=$(output_path "$1" "$2")
# Not `grep -q`: it would stop reading at the first match, and with `pipefail`
# the resulting SIGPIPE in the decompressor would count as a failure.
read_maybe_gz "$path" | grep -E -- "$3" > /dev/null \
    || fail "\`$2\` has no line matching '$3' ($path)"
