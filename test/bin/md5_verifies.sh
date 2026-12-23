#!/bin/bash
# Usage: md5_verifies.sh <outputs.json> <output name> <fixture>
# Passes if the output is an `md5sum` file that names <fixture> by its file
# name alone (no directory) and whose checksum matches it. <fixture> is a path
# relative to `test/fixtures/`.
set -euo pipefail
. "$TEST_BIN/lib.sh"

path=$(output_path "$1" "$2")
fixture=$(fixture_path "$3")
name=$(basename "$fixture")

read -r _ recorded < "$path"
[ "$recorded" = "$name" ] \
    || fail "\`$2\` records file name '$recorded', expected '$name'"
(cd "$(dirname "$fixture")" && md5sum -c --status "$path") \
    || fail "\`$2\` checksum does not match $3"
