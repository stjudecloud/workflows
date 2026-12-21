#!/bin/bash
# Shared helpers for custom assertions. Source with: . "$TEST_BIN/lib.sh"

# output_path <outputs.json> <output name>
# Prints the value of a task or workflow output. Accepts either the bare
# output name or a name qualified with the workflow name.
output_path() {
    python3 -I -c '
import json, sys
outputs = json.load(open(sys.argv[1]))
name = sys.argv[2]
for key, value in outputs.items():
    if key == name or key.endswith("." + name):
        if value is None:
            sys.exit(f"output `{name}` is not defined")
        print(value)
        sys.exit(0)
sys.exit(f"output `{name}` not found; have: {sorted(outputs)}")
' "$1" "$2"
}

# fixture_path <path relative to test/fixtures>
fixture_path() {
    echo "$TEST_BIN/../fixtures/$1"
}

# read_maybe_gz <file>
# Writes the file to stdout, decompressing it if it is gzip or BGZF. With
# `-f`, gzip passes files that aren't compressed through unchanged; it still
# fails on truncated or corrupt gzip.
read_maybe_gz() {
    gzip -dcf "$1"
}

# fail <message>
fail() {
    echo "assertion failed: $*" >&2
    exit 1
}
