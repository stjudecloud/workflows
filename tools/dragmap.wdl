## [Homepage](https://github.com/Illumina/DRAGMAP)
version 1.3

task build_hash_table {
    meta {
        description: "Builds a DRAGMAP (`dragen-os`) hash table for a reference genome"
        help: "The hash table must be built from exactly the FASTA used for all downstream steps (variant calling, benchmarking). Building a GRCh38-sized hash table needs more than 64 GB of RAM (a GRCh38 + decoy build peaked above 70 GB)."
        outputs: {
            hash_table_tar_gz: "Gzipped tar archive of the DRAGMAP hash table directory. Files are at the root of the archive.",
        }
    }

    parameter_meta {
        reference_fasta: "Reference genome in FASTA format. May be gzipped."
        mask_bed: "Optional BED of regions to mask while building the hash table (passed to `--ht-mask-bed`), e.g. an ALT-contig mask"
        db_name: "Name of the output archive. The extension `.tar.gz` will be added."
        ncpu: "Number of threads to use"
        memory_gb: "RAM to allocate for the task, in GB. A GRCh38 + decoy build peaks above 70 GB."
        modify_disk_size_gb: "Add to or subtract from dynamic disk space allocation. Default disk size is determined by the size of the inputs. Specified in GB."
    }

    input {
        File reference_fasta
        File? mask_bed
        String db_name = "reference.dragmap"
        Int ncpu = 8
        Int memory_gb = 128
        Int modify_disk_size_gb = 0
    }

    Int disk_size_gb = ceil(size(reference_fasta, "GB") * 20) + 20 + modify_disk_size_gb
    String archive_name = db_name + ".tar.gz"

    command <<<
        set -euo pipefail

        ref_fasta=~{basename(reference_fasta, ".gz")}
        gunzip -c "~{reference_fasta}" > "$ref_fasta" \
            || ln -sf "~{reference_fasta}" "$ref_fasta"

        mkdir hash_table
        dragen-os \
            --build-hash-table true \
            --ht-reference "$ref_fasta" \
            --output-directory hash_table \
            --ht-num-threads ~{ncpu} \
            ~{"--ht-mask-bed '" + mask_bed + "'"}

        tar -C hash_table -czf "~{archive_name}" .

        rm -rf "$ref_fasta" hash_table
    >>>

    output {
        File hash_table_tar_gz = archive_name
    }

    requirements {
        container: "ghcr.io/stjudecloud/dragmap:1.3.0-0"
        cpu: ncpu
        memory: "~{memory_gb} GB"
        disks: "~{disk_size_gb} GB"
        maxRetries: 1
    }
}

task align {
    meta {
        description: "Aligns DNA reads to a reference genome with DRAGMAP (`dragen-os`), the open-source DRAGEN mapper"
        help: "DRAGMAP itself only sets the read group `ID` and `SM`. The full `read_group` line (including LB, PL, PU, ...) replaces DRAGMAP's `@RG` header line afterwards; all reads carry the `RG:Z` tag for the same `ID`. Output is unsorted; run it through `alignment-post` like the other aligners."
        outputs: {
            alignments: "The output alignment file in BAM format (unsorted)",
        }
    }

    parameter_meta {
        read_one_fastq_gz: "Input gzipped FASTQ read one file to align"
        hash_table_tar_gz: "Gzipped tar archive of the DRAGMAP hash table, as produced by `build_hash_table`"
        read_group: "The read group string to be included in the SAM header. Must contain `ID:` and `SM:` fields. Format: '@RG\\tID:foo\\tSM:bar'"
        read_two_fastq_gz: "Input gzipped FASTQ read two file to align (for paired-end data)"
        prefix: "Prefix for the BAM file. The extension `.bam` will be added."
        ncpu: "Number of threads to use for alignment"
        memory_gb: "RAM to allocate for the task, in GB. The GRCh38 hash table alone needs ~32 GB."
        modify_disk_size_gb: "Add to or subtract from dynamic disk space allocation. Default disk size is determined by the size of the inputs. Specified in GB."
    }

    input {
        File read_one_fastq_gz
        File hash_table_tar_gz
        String read_group
        File? read_two_fastq_gz
        String prefix = sub(basename(read_one_fastq_gz), "([_\\.][rR][12])?(\\.subsampled)?\\.(fastq|fq)(\\.gz)?$",
            "")
        Int ncpu = 16
        Int memory_gb = 64
        Int modify_disk_size_gb = 0
    }

    String output_name = prefix + ".bam"
    Int disk_size_gb = ceil((size(read_one_fastq_gz, "GB") + size(read_two_fastq_gz, "GB")
    ) * 4) + ceil(size(hash_table_tar_gz, "GB") * 3) + 30 + modify_disk_size_gb

    command <<<
        set -euo pipefail

        # convert the escaped read group string to a tab-delimited SAM header line
        rg_line=$(printf '%b' "~{read_group}")
        rg_id=$(printf '%s\n' "$rg_line" | tr '\t' '\n' | sed -n 's/^ID://p')
        rg_sm=$(printf '%s\n' "$rg_line" | tr '\t' '\n' | sed -n 's/^SM://p')
        if [ -z "$rg_id" ] || [ -z "$rg_sm" ]; then
            >&2 echo "read_group must contain both ID: and SM: fields"
            exit 1
        fi

        mkdir hash_table
        tar -C hash_table -xzf "~{hash_table_tar_gz}" --no-same-owner

        dragen-os \
            -r hash_table \
            -1 "~{read_one_fastq_gz}" \
            ~{if defined(read_two_fastq_gz) then "-2 \"~{read_two_fastq_gz}\"" else ""} \
            --RGID "$rg_id" \
            --RGSM "$rg_sm" \
            --num-threads ~{ncpu} \
            | samtools view -b -o unheadered.bam -

        # replace DRAGMAP's minimal @RG line with the full read group line
        samtools view -H unheadered.bam \
            | awk -v rg="$rg_line" 'BEGIN { done = 0 } /^@RG/ { if (!done) { print rg; done = 1 }; next } { print }' \
            > header.sam
        samtools reheader header.sam unheadered.bam > "~{output_name}"

        rm -rf hash_table unheadered.bam header.sam
    >>>

    output {
        File alignments = output_name
    }

    requirements {
        container: "ghcr.io/stjudecloud/dragmap:1.3.0-0"
        cpu: ncpu
        memory: "~{memory_gb} GB"
        disks: "~{disk_size_gb} GB"
        maxRetries: 1
    }
}
