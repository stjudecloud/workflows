version 1.3

task align {
    meta {
        description: "Align DNA sequences against a large reference database using BWA-MEM2"
        outputs: {
            alignments: "The output alignment file in SAM format",
        }
    }

    parameter_meta {
        read_one_fastq_gz: "Input gzipped FASTQ read one file to align with BWA-MEM2"
        reference_index: "The BWA-MEM2 index file for the reference genome"
        read_group: "The read group string to be included in the SAM header. Format: '@RG\\tID:foo\\tSM:bar'"
        read_two_fastq_gz: "Input gzipped FASTQ read two file to align with BWA-MEM2"
        prefix: "Prefix for the BAM file. The extension `.bam` will be added."
        smart_pairing: "If true, enable smart pairing mode for paired-end reads"
        skip_mate_rescue: "If true, skip mate rescue for paired-end reads"
        seed_length: "Seed value for the BWA-MEM2 aligner"
        min_score: "Minimum score threshold for reporting alignments"
        ncpu: "Number of threads to use for alignment"
        modify_disk_size_gb: "Additional disk space to allocate (in GB)"
        modify_memory_gb: "Add to or subtract from dynamic memory allocation. Default memory is determined by the number of cores. Specified in GB."
    }

    input {
        File read_one_fastq_gz
        File reference_index
        String read_group
        File? read_two_fastq_gz
        String prefix = sub(basename(read_one_fastq_gz), "([_\\.][rR][12])?(\\.subsampled)?\\.(fastq|fq)(\\.gz)?$",
            "")
        Boolean smart_pairing = false
        Boolean skip_mate_rescue = false
        Int seed_length = 19
        Int min_score = 30
        Int ncpu = 4
        Int modify_disk_size_gb = 0
        Int modify_memory_gb = 0
    }

    String output_name = prefix + ".bam"
    Int disk_size_gb = ceil((size(read_one_fastq_gz, "GB") + size(read_two_fastq_gz, "GB")
    ) * 2) + ceil(size(reference_index, "GB")) + 30 + modify_disk_size_gb
    Int memory_gb = 4 * ncpu + modify_memory_gb

    command <<<
        set -euo pipefail

        mkdir bwa_db
        tar -C bwa_db -xzf "~{reference_index}" --no-same-owner
        PREFIX=$(basename bwa_db/*.ann ".ann")

        bwa-mem2 mem \
            -t ~{ncpu} \
            -R "~{read_group}" \
            -k ~{seed_length} \
            -T ~{min_score} \
            ~{if smart_pairing then "-p" else ""} \
            ~{if skip_mate_rescue then "-S" else ""} \
            bwa_db/"$PREFIX" \
            "~{read_one_fastq_gz}" \
            ~{if defined(read_two_fastq_gz) then "\"~{read_two_fastq_gz}\"" else ""} \
            | samtools view -b -o "~{output_name}" -

        rm -r bwa_db
    >>>

    output {
        File alignments = output_name
    }

    requirements {
        container: "ghcr.io/stjudecloud/bwamem2:2.3-0"
        cpu: ncpu
        memory: "~{memory_gb} GB"
        disks: "~{disk_size_gb} GB"
    }
}

task index {
    meta {
        description: "Index a reference genome for alignment with BWA-MEM2"
        outputs: {
            reference_index: "The BWA-MEM2 index files for the reference genome, in a gzipped tarball",
        }
    }

    parameter_meta {
        reference_fasta: "The reference genome in FASTA format to be indexed"
        db_name: "The base name for the output index files"
        modify_disk_size_gb: "Additional disk space to allocate (in GB)"
    }

    input {
        File reference_fasta
        String db_name = "reference"
        Int modify_disk_size_gb = 0
    }

    Float input_fasta_size = size(reference_fasta, "GB")
    # Size disk from the uncompressed genome (about 4x a gzipped FASTA):
    # the bwa-mem2 index is about 5-6x the genome size, and the tarball adds more.
    String fasta_name = basename(reference_fasta)
    Boolean fasta_is_gzipped = basename(fasta_name, ".gz") != fasta_name
    Float uncompressed_fasta_size = if fasta_is_gzipped
        then input_fasta_size * 4
        else input_fasta_size
    Int disk_size_gb = ceil(uncompressed_fasta_size * 10) + 10 + modify_disk_size_gb
    String bwa_db_out_name = db_name + ".tar.gz"

    command <<<
        set -euo pipefail

        ref_fasta=~{basename(reference_fasta, ".gz")}
        if [[ "~{reference_fasta}" == *.gz ]]; then
            gunzip -c "~{reference_fasta}" > "$ref_fasta"
        else
            ln -sf "~{reference_fasta}" "$ref_fasta"
        fi

        bwa-mem2 index \
            "$ref_fasta"

        tar -czf "~{bwa_db_out_name}" "$ref_fasta"*

        rm -r "$ref_fasta"
    >>>

    output {
        File reference_index = bwa_db_out_name
    }

    requirements {
        container: "ghcr.io/stjudecloud/bwamem2:2.3-0"
        cpu: 1
        memory: "80 GB"
        disks: "~{disk_size_gb} GB"
    }
}
