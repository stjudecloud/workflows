## [Homepage](https://github.com/ncbi/sra-tools)
version 1.3

task sra_metadata {
    meta {
        description: "Retrieves metadata for an SRA run accession without downloading the run"
        help: "Uses `vdb-dump --info`, `vdb-dump --table_enum`, and `sra-stat --quick` against the remote run. The `sra_size_gb` output is intended to size the disks of the `prefetch` and `download_fastq` tasks. `paired_end` is determined by counting the biological reads in the first spot of the run."
        warning: "This task requires network access to NCBI and is prone to failure due to network issues."
        outputs: {
            sra_size_gb: "Size of the remote SRA file in GB (10^9 bytes)",
            spots: "Number of spots in the run",
            bases: "Number of bases in the run",
            paired_end: "Does the run contain exactly two biological reads per spot? False if `READ_TYPE` is unreadable (with a warning).",
            biological_reads_per_spot: "Number of biological reads in the first spot of the run. `0` if `READ_TYPE` is unreadable.",
            aligned: "Does the run contain alignments (a `PRIMARY_ALIGNMENT` table)?",
            platform: "Sequencing platform of the run (e.g. `ILLUMINA`, `OXFORD_NANOPORE`)",
            info: "Raw output of `vdb-dump --info`. Has the name `~{accession}.info.txt`.",
            stats_xml: "Raw XML output of `sra-stat --quick`. Has the name `~{accession}.sra_stat.xml`.",
        }
    }

    parameter_meta {
        accession: "SRA run accession (e.g. `SRR1553607`, `ERR3240275`, or `DRR000001`)"
        ngc: "dbGaP repository key (`.ngc` file). Required for controlled-access runs."
    }

    input {
        String accession
        File? ngc
    }

    command <<<
        set -euo pipefail

        vdb-dump --info ~{"--ngc '" + ngc + "'"} "~{accession}" \
            > "~{accession}.info.txt"
        sra-stat --quick --xml ~{"--ngc '" + ngc + "'"} "~{accession}" \
            > "~{accession}.sra_stat.xml"

        awk -F ' *: *' '$1 == "size" { gsub(",", "", $2); printf "%.6f\n", $2 / 1e9 }' \
            "~{accession}.info.txt" \
            > size_gb.txt
        awk -F ' *: *' '$1 == "platf" { sub("^SRA_PLATFORM_", "", $2); print $2 }' \
            "~{accession}.info.txt" \
            > platform.txt
        sed -n '/<Run /{s/.* spot_count="\([0-9]*\)".*/\1/p;q;}' \
            "~{accession}.sra_stat.xml" \
            > spots.txt
        sed -n '/<Run /{s/.* base_count="\([0-9]*\)".*/\1/p;q;}' \
            "~{accession}.sra_stat.xml" \
            > bases.txt

        n_bio=$( (vdb-dump -R 1 -C READ_TYPE -f csv ~{"--ngc '" + ngc + "'"} \
            "~{accession}" 2>/dev/null || true) \
            | awk '{ n += gsub(/BIOLOGICAL/, "") } END { print n + 0 }')
        if [ "$n_bio" -eq 0 ]; then
            >&2 echo "WARNING: could not read READ_TYPE for ~{accession};"
            >&2 echo "reporting it as Single-End, which may be wrong"
        elif [ "$n_bio" -gt 2 ]; then
            >&2 echo "NOTE: ~{accession} has $n_bio biological reads per spot;"
            >&2 echo "the FASTQ tasks will output them as 'multi_read_fastqs_gz'"
        fi
        echo "$n_bio" > biological_reads_per_spot.txt
        if [ "$n_bio" -eq 2 ]; then
            echo true > paired_end.txt
        else
            echo false > paired_end.txt
        fi

        vdb-dump --table_enum ~{"--ngc '" + ngc + "'"} "~{accession}" \
            > tables.txt 2>&1 \
            || true
        if grep -q PRIMARY_ALIGNMENT tables.txt; then
            echo true > aligned.txt
        else
            echo false > aligned.txt
        fi

        for f in size_gb.txt platform.txt spots.txt bases.txt; do
            if [ ! -s "$f" ]; then
                >&2 echo "Could not parse '${f%.txt}' from the metadata of ~{accession}"
                exit 1
            fi
        done
    >>>

    output {
        Float sra_size_gb = read_float("size_gb.txt")
        Int spots = read_int("spots.txt")
        Int bases = read_int("bases.txt")
        Boolean paired_end = read_boolean("paired_end.txt")
        Int biological_reads_per_spot = read_int("biological_reads_per_spot.txt")
        Boolean aligned = read_boolean("aligned.txt")
        String platform = read_string("platform.txt")
        File info = accession + ".info.txt"
        File stats_xml = accession + ".sra_stat.xml"
    }

    requirements {
        memory: "4 GB"
        disks: "10 GB"
        container: "ghcr.io/stjudecloud/sra-tools:3.4.1-0"
        maxRetries: 3
    }
}

task prefetch {
    meta {
        description: "Downloads an SRA run with `prefetch`"
        help: "The download is verified after transfer (`--verify yes`). Reference sequences for aligned runs that are not embedded in the SRA file are not included; downstream tools fetch them from NCBI as needed."
        warning: "This task requires network access to NCBI and is prone to failure due to network issues."
        outputs: {
            sra: "The downloaded SRA file. Has the name `~{accession}.sra`.",
        }
    }

    parameter_meta {
        accession: "SRA run accession (e.g. `SRR1553607`, `ERR3240275`, or `DRR000001`)"
        sra_size_gb: {
            description: "Size of the remote SRA file in GB. Used to size the disk.",
            help: "Use the `sra_size_gb` output of the `sra_metadata` task.",
        }
        ngc: "dbGaP repository key (`.ngc` file). Required for controlled-access runs."
        modify_disk_size_gb: "Add to or subtract from dynamic disk space allocation. Default disk size is determined by the size of the inputs. Specified in GB."
    }

    input {
        String accession
        Float sra_size_gb
        File? ngc
        Int modify_disk_size_gb = 0
    }

    Int disk_size_gb = ceil(sra_size_gb * 2) + 10 + modify_disk_size_gb

    command <<<
        set -euo pipefail

        prefetch \
            --max-size u \
            --verify yes \
            ~{"--ngc '" + ngc + "'"} \
            --output-directory sra_download \
            "~{accession}"

        sra_file=$(find sra_download -type f \( -name "*.sra" -o -name "*.sralite" \) \
            | head -n 1)
        if [ -z "$sra_file" ]; then
            >&2 echo "prefetch did not produce an SRA file for ~{accession}"
            exit 1
        fi
        mv "$sra_file" "~{accession}.sra"
        rm -r sra_download
    >>>

    output {
        File sra = accession + ".sra"
    }

    requirements {
        memory: "4 GB"
        disks: "~{disk_size_gb} GB"
        container: "ghcr.io/stjudecloud/sra-tools:3.4.1-0"
        maxRetries: 2
    }
}

task fasterq_dump {
    meta {
        description: "Converts an SRA file to gzipped FASTQ(s) with `fasterq-dump`"
        help: "Reads are split with `--split-3`: Paired-End runs produce `R1` and `R2` FASTQs, plus a singleton FASTQ for any reads whose mate is missing. Single-End runs produce a single FASTQ. An exit-code of `42` indicates that no reads were present in the output FASTQs. Spots with more than two reads, or with a technical read when `include_technical` is true, produce one FASTQ per read, in spot order, in `multi_read_fastqs_gz` instead of `R1`/`R2`. `fasterq-dump` omits zero-length reads, so these files can hold different numbers of records and are not synchronized by spot. An exit-code of `43` indicates that `fasterq-dump` wrote an incomplete set of numbered read files."
        warning: "Reference sequences that are not embedded in an aligned SRA file are fetched from NCBI, so this task may require network access."
        outputs: {
            read_one_fastq_gz: "Gzipped FASTQ file with 1st reads in pair. Only generated for Paired-End runs. Has the name `~{prefix}.R1.fastq.gz`.",
            read_two_fastq_gz: "Gzipped FASTQ file with 2nd reads in pair. Only generated for Paired-End runs. Has the name `~{prefix}.R2.fastq.gz`.",
            singleton_reads_fastq_gz: "Reads from spots missing a mate or other reads. Only generated if any exist and `output_singletons`. Named `~{prefix}.singleton.fastq.gz`.",
            single_end_reads_fastq_gz: "Gzipped FASTQ containing all reads. Only generated for Single-End runs. Has the name `~{prefix}.fastq.gz`.",
            multi_read_fastqs_gz: "One gzipped FASTQ per read, in spot order, for spots with >2 reads or a technical read. Named `~{prefix}.read_<N>.fastq.gz`.",
        }
    }

    parameter_meta {
        sra: "SRA file to convert to FASTQ(s)"
        ngc: "dbGaP repository key (`.ngc` file). Required for controlled-access runs."
        prefix: "Prefix for the FASTQ files. The extensions `[,.R1,.R2,.singleton].fastq.gz` will be added."
        include_technical: {
            description: "Include technical reads (e.g. barcodes and adapters) in the output?",
            help: "Runs whose spots include a technical read are output in `multi_read_fastqs_gz` rather than `R1`/`R2`, so a technical read is never labelled as a mate.",
            tool_default: false,
        }
        output_singletons: "Output reads of Paired-End runs whose mate is missing as their own FASTQ (true) or discard them (false)?"
        use_all_cores: "Use all cores? Recommended for cloud environments."
        ncpu: "Number of cores to allocate for task"
        modify_disk_size_gb: "Add to or subtract from dynamic disk space allocation. Default disk size is determined by the size of the inputs. Specified in GB."
    }

    input {
        File sra
        File? ngc
        String prefix = basename(basename(sra, ".sra"), ".sralite")
        Boolean include_technical = false
        Boolean output_singletons = true
        Boolean use_all_cores = false
        Int ncpu = 4
        Int modify_disk_size_gb = 0
    }

    Float sra_size = size(sra, "GB")
    Int disk_size_gb = ceil(sra_size * 10) + 10 + modify_disk_size_gb

    command <<<
        set -euo pipefail

        n_cores=~{ncpu}
        if ~{use_all_cores}; then
            n_cores=$(nproc)
        fi

        fasterq-dump \
            --split-3 \
            --threads "$n_cores" \
            --temp fasterq_tmp \
            ~{if include_technical then "--include-technical" else ""} \
            ~{"--ngc '" + ngc + "'"} \
            --outfile "~{prefix}.fastq" \
            "~{sra}"

        # With technical reads included, two read files may be one technical and
        # one biological read. Only label them R1/R2 if both reads are biological.
        n_bio=2
        if ~{include_technical}; then
            n_bio=$( (vdb-dump -R 1 -C READ_TYPE -f csv ~{"--ngc '" + ngc + "'"} \
                "~{sra}" 2>/dev/null || true) \
                | awk '{ n += gsub(/BIOLOGICAL/, "") } END { print n + 0 }')
        fi
        rm -rf fasterq_tmp

        # `--split-3` writes `_1`/`_2` for paired reads and a plain `<prefix>.fastq`
        # for unpaired reads. Spots with more than two reads (e.g. when technical
        # reads are included) produce `_1` through `_N`; keep all of them in spot
        # order, listed in `multi_read_fastqs.txt`.
        shopt -s nullglob
        : > multi_read_fastqs.txt
        numbered_reads=false
        if [ -f "~{prefix}_3.fastq" ] \
            || { [ -f "~{prefix}_1.fastq" ] && [ "$n_bio" -ne 2 ]; }
        then
            numbered_reads=true
            n=1
            while [ -f "~{prefix}_${n}.fastq" ]; do
                mv "~{prefix}_${n}.fastq" "~{prefix}.read_${n}.fastq"
                echo "~{prefix}.read_${n}.fastq.gz" >> multi_read_fastqs.txt
                n=$(( n + 1 ))
            done
            leftover=("~{prefix}"_[0-9]*.fastq)
            if [ ${#leftover[@]} -gt 0 ]; then
                >&2 echo "fasterq-dump skipped a read number: ${leftover[*]}"
                exit 43
            fi
        elif [ -f "~{prefix}_1.fastq" ] || [ -f "~{prefix}_2.fastq" ]; then
            numbered_reads=true
            if [ ! -f "~{prefix}_1.fastq" ] || [ ! -f "~{prefix}_2.fastq" ]; then
                >&2 echo "fasterq-dump wrote only one of the two paired read files"
                exit 43
            fi
            mv "~{prefix}_1.fastq" "~{prefix}.R1.fastq"
            mv "~{prefix}_2.fastq" "~{prefix}.R2.fastq"
        fi
        if "$numbered_reads" && [ -f "~{prefix}.fastq" ]; then
            if ~{output_singletons}; then
                mv "~{prefix}.fastq" "~{prefix}.singleton.fastq"
            else
                rm "~{prefix}.fastq"
            fi
        fi

        fastqs=("~{prefix}"*.fastq)
        if [ ${#fastqs[@]} -eq 0 ]; then
            >&2 echo "No reads are in any output FASTQ"
            >&2 echo "Command failed!"
            exit 42
        fi
        pigz --processes "$n_cores" "${fastqs[@]}"
    >>>

    output {
        File? read_one_fastq_gz = prefix + ".R1.fastq.gz"
        File? read_two_fastq_gz = prefix + ".R2.fastq.gz"
        File? singleton_reads_fastq_gz = prefix + ".singleton.fastq.gz"
        File? single_end_reads_fastq_gz = prefix + ".fastq.gz"
        Array[File] multi_read_fastqs_gz = read_lines("multi_read_fastqs.txt")
    }

    requirements {
        cpu: ncpu
        memory: "4 GB"
        disks: "~{disk_size_gb} GB"
        container: "ghcr.io/stjudecloud/sra-tools:3.4.1-0"
        maxRetries: 2
    }
}

task download_fastq {
    meta {
        description: "Downloads an SRA run with `prefetch` and converts it to gzipped FASTQ(s) with `fasterq-dump`"
        help: "Combines the `prefetch` and `fasterq_dump` tasks so the SRA file never leaves the task; it is deleted as soon as conversion finishes. Reads are split with `--split-3`: Paired-End runs produce `R1` and `R2` FASTQs, plus a singleton FASTQ for any reads whose mate is missing. Single-End runs produce a single FASTQ. An exit-code of `42` indicates that no reads were present in the output FASTQs. Spots with more than two reads, or with a technical read when `include_technical` is true, produce one FASTQ per read, in spot order, in `multi_read_fastqs_gz` instead of `R1`/`R2`. `fasterq-dump` omits zero-length reads, so these files can hold different numbers of records and are not synchronized by spot. An exit-code of `43` indicates that `fasterq-dump` wrote an incomplete set of numbered read files."
        warning: "This task requires network access to NCBI and is prone to failure due to network issues."
        outputs: {
            read_one_fastq_gz: "Gzipped FASTQ file with 1st reads in pair. Only generated for Paired-End runs. Has the name `~{prefix}.R1.fastq.gz`.",
            read_two_fastq_gz: "Gzipped FASTQ file with 2nd reads in pair. Only generated for Paired-End runs. Has the name `~{prefix}.R2.fastq.gz`.",
            singleton_reads_fastq_gz: "Reads from spots missing a mate or other reads. Only generated if any exist and `output_singletons`. Named `~{prefix}.singleton.fastq.gz`.",
            single_end_reads_fastq_gz: "Gzipped FASTQ containing all reads. Only generated for Single-End runs. Has the name `~{prefix}.fastq.gz`.",
            multi_read_fastqs_gz: "One gzipped FASTQ per read, in spot order, for spots with >2 reads or a technical read. Named `~{prefix}.read_<N>.fastq.gz`.",
        }
    }

    parameter_meta {
        accession: "SRA run accession (e.g. `SRR1553607`, `ERR3240275`, or `DRR000001`)"
        sra_size_gb: {
            description: "Size of the remote SRA file in GB. Used to size the disk.",
            help: "Use the `sra_size_gb` output of the `sra_metadata` task.",
        }
        ngc: "dbGaP repository key (`.ngc` file). Required for controlled-access runs."
        prefix: "Prefix for the FASTQ files. The extensions `[,.R1,.R2,.singleton].fastq.gz` will be added."
        include_technical: {
            description: "Include technical reads (e.g. barcodes and adapters) in the output?",
            help: "Runs whose spots include a technical read are output in `multi_read_fastqs_gz` rather than `R1`/`R2`, so a technical read is never labelled as a mate.",
            tool_default: false,
        }
        output_singletons: "Output reads of Paired-End runs whose mate is missing as their own FASTQ (true) or discard them (false)?"
        use_all_cores: "Use all cores? Recommended for cloud environments."
        ncpu: "Number of cores to allocate for task"
        modify_disk_size_gb: "Add to or subtract from dynamic disk space allocation. Default disk size is determined by the size of the inputs. Specified in GB."
    }

    input {
        String accession
        Float sra_size_gb
        File? ngc
        String prefix = accession
        Boolean include_technical = false
        Boolean output_singletons = true
        Boolean use_all_cores = false
        Int ncpu = 4
        Int modify_disk_size_gb = 0
    }

    Int disk_size_gb = ceil(sra_size_gb * 10) + 10 + modify_disk_size_gb

    command <<<
        set -euo pipefail

        n_cores=~{ncpu}
        if ~{use_all_cores}; then
            n_cores=$(nproc)
        fi

        prefetch \
            --max-size u \
            --verify yes \
            ~{"--ngc '" + ngc + "'"} \
            --output-directory sra_download \
            "~{accession}"

        sra_file=$(find sra_download -type f \( -name "*.sra" -o -name "*.sralite" \) \
            | head -n 1)
        if [ -z "$sra_file" ]; then
            >&2 echo "prefetch did not produce an SRA file for ~{accession}"
            exit 1
        fi

        fasterq-dump \
            --split-3 \
            --threads "$n_cores" \
            --temp fasterq_tmp \
            ~{if include_technical then "--include-technical" else ""} \
            ~{"--ngc '" + ngc + "'"} \
            --outfile "~{prefix}.fastq" \
            "$sra_file"

        # With technical reads included, two read files may be one technical and
        # one biological read. Only label them R1/R2 if both reads are biological.
        n_bio=2
        if ~{include_technical}; then
            n_bio=$( (vdb-dump -R 1 -C READ_TYPE -f csv ~{"--ngc '" + ngc + "'"} \
                "$sra_file" 2>/dev/null || true) \
                | awk '{ n += gsub(/BIOLOGICAL/, "") } END { print n + 0 }')
        fi
        rm -rf fasterq_tmp sra_download

        # `--split-3` writes `_1`/`_2` for paired reads and a plain `<prefix>.fastq`
        # for unpaired reads. Spots with more than two reads (e.g. when technical
        # reads are included) produce `_1` through `_N`; keep all of them in spot
        # order, listed in `multi_read_fastqs.txt`.
        shopt -s nullglob
        : > multi_read_fastqs.txt
        numbered_reads=false
        if [ -f "~{prefix}_3.fastq" ] \
            || { [ -f "~{prefix}_1.fastq" ] && [ "$n_bio" -ne 2 ]; }
        then
            numbered_reads=true
            n=1
            while [ -f "~{prefix}_${n}.fastq" ]; do
                mv "~{prefix}_${n}.fastq" "~{prefix}.read_${n}.fastq"
                echo "~{prefix}.read_${n}.fastq.gz" >> multi_read_fastqs.txt
                n=$(( n + 1 ))
            done
            leftover=("~{prefix}"_[0-9]*.fastq)
            if [ ${#leftover[@]} -gt 0 ]; then
                >&2 echo "fasterq-dump skipped a read number: ${leftover[*]}"
                exit 43
            fi
        elif [ -f "~{prefix}_1.fastq" ] || [ -f "~{prefix}_2.fastq" ]; then
            numbered_reads=true
            if [ ! -f "~{prefix}_1.fastq" ] || [ ! -f "~{prefix}_2.fastq" ]; then
                >&2 echo "fasterq-dump wrote only one of the two paired read files"
                exit 43
            fi
            mv "~{prefix}_1.fastq" "~{prefix}.R1.fastq"
            mv "~{prefix}_2.fastq" "~{prefix}.R2.fastq"
        fi
        if "$numbered_reads" && [ -f "~{prefix}.fastq" ]; then
            if ~{output_singletons}; then
                mv "~{prefix}.fastq" "~{prefix}.singleton.fastq"
            else
                rm "~{prefix}.fastq"
            fi
        fi

        fastqs=("~{prefix}"*.fastq)
        if [ ${#fastqs[@]} -eq 0 ]; then
            >&2 echo "No reads are in any output FASTQ"
            >&2 echo "Command failed!"
            exit 42
        fi
        pigz --processes "$n_cores" "${fastqs[@]}"
    >>>

    output {
        File? read_one_fastq_gz = prefix + ".R1.fastq.gz"
        File? read_two_fastq_gz = prefix + ".R2.fastq.gz"
        File? singleton_reads_fastq_gz = prefix + ".singleton.fastq.gz"
        File? single_end_reads_fastq_gz = prefix + ".fastq.gz"
        Array[File] multi_read_fastqs_gz = read_lines("multi_read_fastqs.txt")
    }

    requirements {
        cpu: ncpu
        memory: "4 GB"
        disks: "~{disk_size_gb} GB"
        container: "ghcr.io/stjudecloud/sra-tools:3.4.1-0"
        maxRetries: 2
    }
}

task sam_dump {
    meta {
        description: "Converts an aligned SRA file to a coordinate-sorted BAM (or gzipped SAM) with `sam-dump`"
        help: "The original header of the submitted alignments is retained when available. Reference sequences that are not embedded in the SRA file are fetched from NCBI as needed. The task fails if the SRA file contains no alignments, unless `include_unaligned` is true."
        warning: "Reference sequences that are not embedded in an aligned SRA file are fetched from NCBI, so this task may require network access."
        outputs: {
            bam: "Coordinate-sorted BAM. Only generated if `output_sam` is false. Has the name `~{prefix}.bam`.",
            bam_index: "BAM index file corresponding to `bam`. Only generated if `output_sam` is false. Has the name `~{prefix}.bam.bai`.",
            sam_gz: "Gzipped SAM, as written by `sam-dump`. Only generated if `output_sam` is true. Has the name `~{prefix}.sam.gz`.",
        }
    }

    parameter_meta {
        sra: "SRA file to convert to BAM or SAM"
        ngc: "dbGaP repository key (`.ngc` file). Required for controlled-access runs."
        prefix: "Prefix for the output file. The extension `.bam` (and `.bam.bai`) or `.sam.gz` will be added."
        include_unaligned: "Include unaligned reads in the output (true) or only aligned reads (false)?"
        output_sam: {
            description: "Output gzipped SAM (true) or a sorted and indexed BAM (false)?",
            help: "Gzipped SAM skips `samtools`, which can help with runs whose headers `samtools` cannot parse.",
        }
        use_all_cores: "Use all cores? Recommended for cloud environments."
        ncpu: "Number of cores to allocate for task"
        modify_memory_gb: {
            description: "Add to or subtract from dynamic memory allocation. Default memory is determined by the size of the inputs. Specified in GB.",
            help: "The default is `4 + ceil(ncpu * 0.5)` GB. If `use_all_cores` gives more cores than the memory supports at 256 MB per sort thread, fewer sort threads are used.",
        }
        modify_disk_size_gb: "Add to or subtract from dynamic disk space allocation. Default disk size is determined by the size of the inputs. Specified in GB."
    }

    input {
        File sra
        File? ngc
        String prefix = basename(basename(sra, ".sra"), ".sralite")
        Boolean include_unaligned = false
        Boolean output_sam = false
        Boolean use_all_cores = false
        Int ncpu = 4
        Int modify_memory_gb = 0
        Int modify_disk_size_gb = 0
    }

    Float sra_size = size(sra, "GB")
    # Scale memory with cores so `samtools sort` keeps a useful buffer per thread
    Int memory_gb = 4 + ceil(ncpu * 0.5) + modify_memory_gb
    Int disk_size_gb = ceil(sra_size * 5) + 10 + modify_disk_size_gb

    command <<<
        set -euo pipefail

        n_cores=~{ncpu}
        if ~{use_all_cores}; then
            n_cores=$(nproc)
        fi

        vdb-dump --table_enum ~{"--ngc '" + ngc + "'"} "~{sra}" > tables.txt 2>&1 \
            || true
        if ! grep -q PRIMARY_ALIGNMENT tables.txt && ! ~{include_unaligned}; then
            >&2 echo "~{sra} contains no alignments"
            >&2 echo "Set 'include_unaligned = true' to dump its unaligned reads"
            exit 1
        fi
        rm tables.txt

        if ~{output_sam}; then
            sam-dump \
                ~{if include_unaligned then "--unaligned" else ""} \
                ~{"--ngc '" + ngc + "'"} \
                "~{sra}" \
                | pigz --processes "$n_cores" \
                > "~{prefix}.sam.gz"
        else
            # -1 because samtools uses one more core than `--threads` specifies
            samtools_cores=$(( n_cores > 1 ? n_cores - 1 : 1 ))
            # `samtools sort -m` is per thread, so split 75% of the task's memory
            # across every sorting thread. Keep at least 256 MB per thread, using
            # fewer sort threads if needed (e.g. `use_all_cores` on a large node),
            # so the sort neither exceeds memory nor spills thousands of temp files.
            sort_budget_mb=$(( ~{memory_gb} * 1024 * 3 / 4 ))
            min_sort_mem_mb=256
            max_sort_threads=$(( sort_budget_mb / min_sort_mem_mb ))
            if [ "$max_sort_threads" -lt 1 ]; then
                max_sort_threads=1
            fi
            if [ $(( samtools_cores + 1 )) -gt "$max_sort_threads" ]; then
                samtools_cores=$(( max_sort_threads > 1 ? max_sort_threads - 1 : 1 ))
            fi
            sort_mem_mb=$(( sort_budget_mb / (samtools_cores + 1) ))
            sam-dump \
                ~{if include_unaligned then "--unaligned" else ""} \
                ~{"--ngc '" + ngc + "'"} \
                "~{sra}" \
                | samtools sort \
                    --threads "$samtools_cores" \
                    -m "${sort_mem_mb}M" \
                    -T sort_tmp \
                    -o "~{prefix}.bam" \
                    -
            samtools index --threads "$samtools_cores" "~{prefix}.bam"
        fi
    >>>

    output {
        File? bam = prefix + ".bam"
        File? bam_index = prefix + ".bam.bai"
        File? sam_gz = prefix + ".sam.gz"
    }

    requirements {
        cpu: ncpu
        memory: "~{memory_gb} GB"
        disks: "~{disk_size_gb} GB"
        container: "ghcr.io/stjudecloud/sra-tools:3.4.1-0"
        maxRetries: 2
    }
}
