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
        alt_contigs: {
            description: "Optional ALT contig file (e.g. GATK's `Homo_sapiens_assembly38.fasta.64.alt`, or one contig name per line). Enables ALT-aware mapping.",
            help: "BWA-MEM2 is ALT-aware only when `<index prefix>.alt` sits next to the index. Without it, reads in regions duplicated on ALT or HLA contigs (e.g. MHC, KIR) get MAPQ 0 on a full reference. The file is placed next to the unpacked index, replacing any `.alt` file inside `reference_index`.",
        }
        prefix: "Prefix for the BAM file. The extension `.bam` will be added."
        smart_pairing: "If true, enable smart pairing mode for paired-end reads"
        skip_mate_rescue: "If true, skip mate rescue for paired-end reads"
        copy_comments: {
            description: "Copy each FASTQ comment to the BAM record (`-C`)",
            help: "The comment must already be SAM-formatted tags, e.g. from `samtools fastq -T`. Use this to carry per-read tags, such as Ultima's `tp` and `t0`, through realignment.",
        }
        seed_length: "Seed value for the BWA-MEM2 aligner"
        min_score: "Minimum score threshold for reporting alignments"
        chunk_size: {
            description: "Number of input bases to process per batch (`-K`)",
            help: "Paired-end insert size statistics are estimated per batch, so the alignments depend on the batch size. Without `-K`, BWA-MEM2 uses 10,000,000 bases per thread, which makes the output depend on `ncpu`. The fixed default gives the same alignments regardless of thread count, and is the value NVIDIA Parabricks `fq2bam` documents for matching CPU output.",
        }
        ncpu: "Number of threads to use for alignment"
        modify_disk_size_gb: "Additional disk space to allocate (in GB)"
        modify_memory_gb: "Add to or subtract from dynamic memory allocation. Default memory is determined by the number of cores. Specified in GB."
    }

    input {
        File read_one_fastq_gz
        File reference_index
        String read_group
        File? read_two_fastq_gz
        File? alt_contigs
        String prefix = sub(basename(read_one_fastq_gz), "([_\\.][rR][12])?(\\.subsampled)?\\.(fastq|fq)(\\.gz)?$",
            "")
        Boolean smart_pairing = false
        Boolean skip_mate_rescue = false
        Boolean copy_comments = false
        Int seed_length = 19
        Int min_score = 30
        Int chunk_size = 10000000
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
        ~{if defined(alt_contigs)
            then "cp \"~{alt_contigs}\" bwa_db/\"$PREFIX\".alt"
            else ""}

        bwa-mem2 mem \
            -t ~{ncpu} \
            -R "~{read_group}" \
            -k ~{seed_length} \
            -T ~{min_score} \
            -K ~{chunk_size} \
            ~{if smart_pairing then "-p" else ""} \
            ~{if skip_mate_rescue then "-S" else ""} \
            ~{if copy_comments then "-C" else ""} \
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
        description: "Index a reference genome for alignment with minimap2"
        outputs: {
            reference_index: "The minimap2 index file for the reference genome",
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
    Int disk_size_gb = ceil(input_fasta_size * 2) + 10 + modify_disk_size_gb
    String bwa_db_out_name = db_name + ".tar.gz"

    command <<<
        set -euo pipefail

        ref_fasta=~{basename(reference_fasta, ".gz")}
        gunzip -c "~{reference_fasta}" > "$ref_fasta" \
            || ln -sf "~{reference_fasta}" "$ref_fasta"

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
