import json
import sys

import pysam

# SECURITY: untrusted input, see "Untrusted string inputs" in best-practices.md
# The set of dangerous characters is passed in by the `get_read_groups` task in
# `data_structures/read_group.wdl`.
NO_SPACE_FIELDS = frozenset({"ID", "SM"})


def find_dangerous_values(read_group, dangerous_characters):
    errors = []
    for key, value in read_group.items():
        value = str(value)
        found = sorted(dangerous_characters.intersection(value))
        if found:
            errors.append(
                f"{key} contains disallowed character(s) {' '.join(found)}: {value!r}"
            )
        if key in NO_SPACE_FIELDS and " " in value:
            errors.append(f"{key} must not contain spaces: {value!r}")
    return errors


def main(
    bam_path, outfile_path, dangerous_characters, permit_dangerous_characters=False
):
    sam = pysam.AlignmentFile(bam_path, "rb")

    header = sam.header.to_dict()["RG"]
    modified_header = []
    errors = []
    for read_group in sorted(header, key=lambda d: d["ID"]):
        if not permit_dangerous_characters:
            errors.extend(
                f"Read group {read_group['ID']!r}: {error}"
                for error in find_dangerous_values(read_group, dangerous_characters)
            )
        modified_header.append(
            {k: v.upper() if k == "PL" else v for k, v in read_group.items()}
        )

    if errors:
        for error in errors:
            print(error, file=sys.stderr)
        sys.exit(
            "Read groups contain dangerous characters."
            " Set `permit_dangerous_characters` to allow them."
        )

    with open(outfile_path, "w") as out_file:
        json.dump(modified_header, out_file)


if __name__ == "__main__":
    import argparse

    parser = argparse.ArgumentParser()
    parser.add_argument(
        "bam_path",
        type=str,
    )
    parser.add_argument(
        "outfile_path",
        type=str,
    )
    parser.add_argument(
        "--dangerous-characters",
        type=str,
        required=True,
        help="Characters to reject in any field unless --permit-dangerous-characters is set.",
    )
    parser.add_argument(
        "--permit-dangerous-characters",
        action="store_true",
        help="Allow shell metacharacters in any field and spaces in ID and SM.",
    )
    args = parser.parse_args()

    main(
        args.bam_path,
        args.outfile_path,
        frozenset(args.dangerous_characters),
        args.permit_dangerous_characters,
    )
