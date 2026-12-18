version 1.3

## Read group as defined in the SAM specification.
#@ except: NamingConvention
struct ReadGroup {
    ## Read group identifier. Each Read Group must have a unique ID.
    ##
    ## The value of ID is used in the RG tags of alignment records.
    String ID
    ## Barcode sequence identifying the sample or library.
    ##
    ## This value is the expected barcode bases as read by the sequencing machine in the absence
    ## of errors. If there are several barcodes for the sample/library
    ## (e.g., one on each end of the template), the recommended implementation
    ## concatenates all the barcodes separating them with hyphens (`-`).
    String? BC
    ## Name of sequencing center producing the read.
    String? CN
    ## Description.
    String? DS
    ## Date the run was produced (ISO8601 date or date/time).
    String? DT
    ## Flow order.
    ##
    ## The array of nucleotide bases that correspond to the nucleotides
    ## used for each flow of each read. Multi-base flows are encoded in IUPAC format,
    ## and non-nucleotide flows by various other characters.
    ##
    ## Format: `/\\*|[ACMGRSVTWYHKDBN]+/`
    String? FO
    ## The array of nucleotide bases that correspond to the key sequence of each read.
    String? KS
    ## Library.
    String? LB
    ## Programs used for processing the read group.
    String? PG
    ## Predicted median insert size, rounded to the nearest integer.
    Int? PI
    ## Platform/technology used to produce the reads.
    ##
    ## Valid values: CAPILLARY, DNBSEQ (MGI/BGI), ELEMENT, HELICOS, ILLUMINA, IONTORRENT,
    ## LS454, ONT (Oxford Nanopore), PACBIO (Pacific Biosciences), SINGULAR, SOLID,
    ## and ULTIMA.
    ##
    ## This field should be omitted when the technology is not in this list
    ## (though the PM field may still be present in this case) or is unknown.
    String? PL
    ## Platform model.
    ##
    ## Free-form text providing further details of the platform/technology used.
    String? PM
    ## Platform unit (e.g., flowcell-barcode.lane for Illumina or slide for SOLiD).
    ##
    ## Unique identifier.
    String? PU
    ## Sample. Use pool name where a pool is being sequenced.
    String? SM
}

workflow read_group_to_string {
    meta {
        name: "ReadGroup to String"
        description: "Validates a `ReadGroup` struct is well-formed and then converts it to a `String`"
        category: "Utility"
        warning: "If both `format_as_sam_record` and `split_on_field` are `true`, behavior is undefined. This combination may become an error in the future."
        outputs: {
            validated_read_group: "The validated input `ReadGroup` as a `String`. Undefined if `split_on_field == true`.",
            validated_read_group_array: "The validated input `ReadGroup` as an `Array[String]`, one entry per field. Undefined if `split_on_field == false`.",
        }
    }

    parameter_meta {
        read_group: "Input `ReadGroup` struct"
        required_fields: "Array of read group fields that must be defined. The ID field is always required and does not need to be specified."
        format_as_sam_record: {
            description: "Format the `ReadGroup` as a SAM record?",
            help: "If `true`, the read group string will be prefixed with `@RG` and tab escape sequence (`\t`) delimiters will be used instead of space delimiters.",
        }
        split_on_field: "Split the ReadGroup into separate array elements, one per field, instead of a single `String`. Behavior is undefined if `format_as_sam_record == true`."
        permit_dangerous_characters: {
            description: "Permit shell metacharacters in `ReadGroup` fields?",
            help: "Shell metacharacters are `$`, `` ` ``, `\"`, `'`, `\\`, `;`, `|`, `&`, `<`, `>`, `(`, and `)`. If `false`, these characters are rejected in any field, and spaces are rejected in the `ID` and `SM` fields. If `true`, fields are only checked against the SAM specification.",
            warning: "**Enabling this is dangerous.** The SAM specification permits these characters, but they are a common vector for shell injection in downstream tools. Only enable this for trusted inputs.",
        }
    }

    input {
        ReadGroup read_group
        Array[String] required_fields = ["SM"]
        Boolean format_as_sam_record = false
        Boolean split_on_field = false
        Boolean permit_dangerous_characters = false
    }

    call validate_read_group {
        read_group,
        required_fields,
        permit_dangerous_characters,
    }
    call inner_read_group_to_string after validate_read_group {
        read_group,
        format_as_sam_record,
        split_on_field,
    }

    output {
        String? validated_read_group = inner_read_group_to_string.stringified_read_group
        #@ except: DeclarationName
        Array[String]? validated_read_group_array = inner_read_group_to_string.read_group_array
    }
}

task get_read_groups {
    meta {
        description: "Gets read group information from a BAM file and writes it out as JSON which is converted to a WDL struct."
        warning: "This task will uppercase any lowercase `PL` values it finds, as is required by the [SAM specification](https://samtools.github.io/hts-specs/SAMv1.pdf)."
        outputs: {
            read_groups: "An array of `ReadGroup` structs containing read group information.",
        }
    }

    parameter_meta {
        bam: "Input BAM format file to get read groups from"
        permit_dangerous_characters: {
            description: "Permit shell metacharacters in `ReadGroup` fields?",
            help: "Shell metacharacters are `$`, `` ` ``, `\"`, `'`, `\\`, `;`, `|`, `&`, `<`, `>`, `(`, and `)`. If `false`, these characters are rejected in any field, and spaces are rejected in the `ID` and `SM` fields. If `true`, fields are only checked against the SAM specification.",
            warning: "**Enabling this is dangerous.** The SAM specification permits these characters, but they are a common vector for shell injection in downstream tools. Only enable this for trusted inputs.",
        }
        modify_disk_size_gb: "Add to or subtract from dynamic disk space allocation. Default disk size is determined by the size of the inputs. Specified in GB."
    }

    input {
        File bam
        Boolean permit_dangerous_characters = false
        Int modify_disk_size_gb = 0
    }

    Float bam_size = size(bam, "GB")
    Int disk_size_gb = ceil(bam_size) + 10 + modify_disk_size_gb

    # `dangerous_characters` must stay in sync with `validate_read_group` below.
    env String dangerous_characters = "$`\"'\\;|&<>()"

    command <<<
        set -euo pipefail

        python3 /scripts/data_structures/get_read_groups.py \
            --dangerous-characters "$dangerous_characters" \
            ~{if permit_dangerous_characters then "--permit-dangerous-characters" else ""} \
            "~{bam}" \
            read_groups.json
    >>>

    output {
        Array[ReadGroup] read_groups = read_json("read_groups.json")
    }

    requirements {
        disks: "~{disk_size_gb} GB"
        container: "ghcr.io/stjudecloud/util:3.0.5"
        maxRetries: 1
    }
}

#@ except: EmptyOutputs
task validate_read_group {
    meta {
        description: "Validate a `ReadGroup` struct's fields are defined and well-formed"
    }

    parameter_meta {
        required_fields: "Array of read group fields that must be defined. The ID field is always required and does not need to be specified."
        read_group: "`ReadGroup` struct to validate"
        permit_dangerous_characters: {
            description: "Permit shell metacharacters in `ReadGroup` fields?",
            help: "Shell metacharacters are `$`, `` ` ``, `\"`, `'`, `\\`, `;`, `|`, `&`, `<`, `>`, `(`, and `)`. If `false`, these characters are rejected in any field, and spaces are rejected in the `ID` and `SM` fields. If `true`, fields are only checked against the SAM specification.",
            warning: "**Enabling this is dangerous.** The SAM specification permits these characters, but they are a common vector for shell injection in downstream tools. Only enable this for trusted inputs.",
        }
    }

    input {
        Array[String] required_fields
        ReadGroup read_group
        Boolean permit_dangerous_characters
    }

    # The SAM spec allows any printable ASCII character in header fields.
    String sam_spec_pattern = "[\\ -~]+"
    Array[String] platforms = [
        "CAPILLARY",
        "DNBSEQ",
        "ELEMENT",
        "HELICOS",
        "ILLUMINA",
        "IONTORRENT",
        "LS454",
        "ONT",
        "PACBIO",
        "SINGULAR",
        "SOLID",
        "ULTIMA",
    ]

    # SECURITY: untrusted input, see "Untrusted string inputs" in best-practices.md
    # `dangerous_characters` must stay in sync with `get_read_groups` above.
    env String dangerous_characters = "$`\"'\\;|&<>()"
    env String id = read_group.ID
    env String bc = select_first([read_group.BC, ""])
    env String cn = select_first([read_group.CN, ""])
    env String ds = select_first([read_group.DS, ""])
    env String dt = select_first([read_group.DT, ""])
    env String fo = select_first([read_group.FO, ""])
    env String ks = select_first([read_group.KS, ""])
    env String lb = select_first([read_group.LB, ""])
    env String pg = select_first([read_group.PG, ""])
    env String pi = "~{read_group.PI}"
    env String pl = select_first([read_group.PL, ""])
    env String pm = select_first([read_group.PM, ""])
    env String pu = select_first([read_group.PU, ""])
    env String sm = select_first([read_group.SM, ""])

    command <<<
        set -euo pipefail

        exit_code=0

        validate_field() {
            local tag="$1" value="$2" pattern="$3"
            if [ -z "$value" ]; then
                if [ "$tag" = "ID" ] \
                    || echo "~{sep(" ", required_fields)}" | grep -Ewq "$tag"
                then
                    >&2 echo "$tag is required"
                    exit_code=1
                fi
                return 0
            fi
            if ! ~{permit_dangerous_characters}; then
                if printf '%s' "$value" | grep -q "[$dangerous_characters]"; then
                    >&2 echo "$tag must not contain any of these characters: $dangerous_characters"
                    exit_code=1
                fi
                if [[ "$tag" =~ ^(ID|SM)$ && "$value" == *" "* ]]; then
                    >&2 echo "$tag must not contain spaces"
                    exit_code=1
                fi
            fi
            if [[ ! "$value" =~ ^(${pattern})$ ]]; then
                >&2 echo "$tag must match pattern $pattern"
                exit_code=1
            fi
        }

        validate_field ID "$id" "~{sam_spec_pattern}"
        validate_field BC "$bc" "~{sam_spec_pattern}"
        validate_field CN "$cn" "~{sam_spec_pattern}"
        validate_field DS "$ds" "~{sam_spec_pattern}"
        validate_field DT "$dt" "~{sam_spec_pattern}"
        validate_field FO "$fo" "\*|[ACMGRSVTWYHKDBN]+"
        validate_field KS "$ks" "~{sam_spec_pattern}"
        validate_field LB "$lb" "~{sam_spec_pattern}"
        validate_field PG "$pg" "~{sam_spec_pattern}"
        validate_field PI "$pi" "[0-9]+"
        validate_field PL "$pl" "~{sep("|", platforms)}"
        validate_field PM "$pm" "~{sam_spec_pattern}"
        validate_field PU "$pu" "~{sam_spec_pattern}"
        validate_field SM "$sm" "~{sam_spec_pattern}"

        exit $exit_code
    >>>

    requirements {
        container: "ghcr.io/stjudecloud/util:3.0.5"
        maxRetries: 1
    }
}

task inner_read_group_to_string {
    meta {
        description: "Converts a `ReadGroup` struct to a `String` **without any validation**."
        warning: "Please use the `read_group_to_string` workflow, which has validation of the `ReadGroup` contents. Additionally, if both `format_as_sam_record` and `split_on_field` are `true`, behavior is undefined. This combination may become an error in the future."
        outputs: {
            stringified_read_group: "Input `ReadGroup` as a string. Undefined if `split_on_field == true`.",
            read_group_array: "Input `ReadGroup` as an `Array[String]`. Undefined if `split_on_field == false`.",
        }
    }

    parameter_meta {
        read_group: "`ReadGroup` struct to stringify"
        format_as_sam_record: {
            description: "Format the `ReadGroup` as a SAM record?",
            help: "If `true`, the read group string will be prefixed with `@RG` and tab escape sequence (`\t`) delimiters will be used instead of space delimiters.",
        }
        split_on_field: "Split the ReadGroup into separate lines for each field. Behavior is undefined if `format_as_sam_record == true`."
    }

    input {
        ReadGroup read_group
        Boolean format_as_sam_record = false
        Boolean split_on_field = false
    }

    String delimiter = if format_as_sam_record
        then "\\t"
        else if split_on_field
        then "\n"
        else " "

    # SECURITY: untrusted input, see "Untrusted string inputs" in best-practices.md
    env String id = read_group.ID
    env String bc = select_first([read_group.BC, ""])
    env String cn = select_first([read_group.CN, ""])
    env String ds = select_first([read_group.DS, ""])
    env String dt = select_first([read_group.DT, ""])
    env String fo = select_first([read_group.FO, ""])
    env String ks = select_first([read_group.KS, ""])
    env String lb = select_first([read_group.LB, ""])
    env String pg = select_first([read_group.PG, ""])
    env String pi = "~{read_group.PI}"
    env String pl = select_first([read_group.PL, ""])
    env String pm = select_first([read_group.PM, ""])
    env String pu = select_first([read_group.PU, ""])
    env String sm = select_first([read_group.SM, ""])

    command <<<
        set -euo pipefail

        emit_field() {
            local tag="$1" value="$2"
            if [ -n "$value" ]; then
                printf '%s%s:%s' "~{delimiter}" "$tag" "$value"
            fi
        }

        if ~{format_as_sam_record}; then
            printf '%s' "@RG~{delimiter}" > out.txt
        fi
        {
            printf 'ID:%s' "$id"  # required field. All others optional
            emit_field BC "$bc"
            emit_field CN "$cn"
            emit_field DS "$ds"
            emit_field DT "$dt"
            emit_field FO "$fo"
            emit_field KS "$ks"
            emit_field LB "$lb"
            emit_field PG "$pg"
            emit_field PI "$pi"
            emit_field PL "$pl"
            emit_field PM "$pm"
            emit_field PU "$pu"
            emit_field SM "$sm"
            echo
        } >> out.txt
    >>>

    output {
        String? stringified_read_group = if split_on_field
            then None
            else read_string("out.txt")
        #@ except: DeclarationName
        Array[String]? read_group_array = if split_on_field
            then read_lines("out.txt")
            else None
    }

    requirements {
        container: "ghcr.io/stjudecloud/util:3.0.5"
        maxRetries: 1
    }
}
