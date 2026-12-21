## [Homepage](https://docs.nvidia.com/clara/parabricks/latest/index.html)
version 1.3

task fq2bam {
    meta {
        description: "Align paired-end or single-end FASTQs with NVIDIA Parabricks `fq2bam` (GPU BWA-MEM), then coordinate-sort and mark duplicates"
        help: "`fq2bam` reproduces BWA-MEM 0.7.17 followed by coordinate sorting and GATK MarkDuplicates. Alignments depend on the BWA batch size (`-K`); the default `chunk_size` matches the `bwamem2.align` default, so CPU runs with the same value can be compared read by read."
        outputs: {
            bam: "Coordinate-sorted BAM, with duplicates marked unless `mark_duplicates` is false",
            bam_index: "Index for `bam`",
            duplicate_metrics: "Duplicate marking metrics. Only produced when `mark_duplicates` is true.",
        }
    }

    parameter_meta {
        bwa_db_tar_gz: "Gzipped tar archive of the reference FASTA and its BWA index, as made by `bwa.build_bwa_db`"
        reference_fasta_index: "samtools faidx index of the reference FASTA in `bwa_db_tar_gz`"
        read_one_fastqs_gz: "Gzipped FASTQ read one files, one per read group"
        read_groups: "SAM read group records, one per FASTQ (pair), in the same order as `read_one_fastqs_gz`. Format: '@RG\\tID:foo\\tSM:bar\\tPU:baz'"
        prefix: "Prefix for the output files. The extension `.bam` will be added."
        read_two_fastqs_gz: {
            description: "Gzipped FASTQ read two files, in the same order as `read_one_fastqs_gz`",
            help: "Leave empty for single-end reads: each `read_one_fastqs_gz` file is then aligned with `--in-se-fq`.",
        }
        mark_duplicates: "Whether to mark duplicates"
        copy_comments: {
            description: "Copy each FASTQ comment to the BAM record (BWA `-C`)",
            help: "The comment must already be SAM-formatted tags, e.g. from `samtools fastq -T`. Use this to carry per-read tags, such as Ultima's `tp` and `t0`, through realignment.",
        }
        low_memory: "Use Parabricks low-memory mode, for GPUs with less GPU memory than the default mode needs"
        chunk_size: {
            description: "Number of input bases BWA processes per batch (`-K`)",
            help: "Paired-end insert size statistics are estimated per batch, so the alignments depend on the batch size. The default, 10000000, is the value NVIDIA documents for matching CPU BWA-MEM output and the `bwamem2.align` default.",
        }
        ngpu: "Number of GPUs to use"
        ncpu: "Number of CPU threads to allocate"
        memory_gb: {
            description: "RAM to allocate for the task, in GB",
            help: "Sorting is capped at 60% of this (`--memory-limit`). Parabricks otherwise uses 70% of the node's total RAM, which exceeds the job's allocation on shared nodes.",
        }
        modify_disk_size_gb: "Additional disk space to allocate (in GB)"
    }

    input {
        File bwa_db_tar_gz
        File reference_fasta_index
        Array[File]+ read_one_fastqs_gz
        Array[String]+ read_groups
        String prefix
        Array[File] read_two_fastqs_gz = []
        Boolean mark_duplicates = true
        Boolean copy_comments = false
        Boolean low_memory = false
        Int chunk_size = 10000000
        Int ngpu = 1
        Int ncpu = 16
        Int memory_gb = 96
        Int modify_disk_size_gb = 0
    }

    Float read_one_size = size(read_one_fastqs_gz, "GB")
    Float input_fastq_size = read_one_size + size(read_two_fastqs_gz, "GB")
    Int disk_size_gb = ceil(input_fastq_size * 3) + ceil(size(bwa_db_tar_gz, "GB") * 2) + 50
        + modify_disk_size_gb
    Int sort_memory_limit_gb = floor(memory_gb * 0.6)

    command <<<
        set -euo pipefail

        mkdir bwa_db
        tar -C bwa_db -xzf "~{bwa_db_tar_gz}" --no-same-owner
        PREFIX=$(basename bwa_db/*.ann ".ann")
        ln -sf "~{reference_fasta_index}" bwa_db/"$PREFIX".fai

        mapfile -t read_one < "~{write_lines(read_one_fastqs_gz)}"
        mapfile -t read_two < "~{write_lines(read_two_fastqs_gz)}"
        mapfile -t read_group < "~{write_lines(read_groups)}"
        if [ "${#read_one[@]}" -ne "${#read_group[@]}" ] \
            || { [ "${#read_two[@]}" -ne 0 ] && [ "${#read_two[@]}" -ne "${#read_one[@]}" ]; }
        then
            >&2 echo "read_groups (and read_two_fastqs_gz, if given) must be as long as read_one_fastqs_gz"
            exit 1
        fi
        in_fq=()
        for i in "${!read_one[@]}"; do
            if [ "${#read_two[@]}" -eq 0 ]; then
                in_fq+=(--in-se-fq "${read_one[$i]}" "${read_group[$i]}")
            else
                in_fq+=(--in-fq "${read_one[$i]}" "${read_two[$i]}" "${read_group[$i]}")
            fi
        done

        mkdir tmp
        pbrun fq2bam \
            --ref bwa_db/"$PREFIX" \
            "${in_fq[@]}" \
            --out-bam "~{prefix}.bam" \
            ~{if mark_duplicates
                then "--out-duplicate-metrics '" + prefix + ".duplicate_metrics.txt'"
                else "--no-markdups"} \
            --bwa-options='-K ~{chunk_size}~{if copy_comments then " -C" else ""}' \
            ~{if low_memory then "--low-memory" else ""} \
            --memory-limit ~{sort_memory_limit_gb} \
            --num-gpus ~{ngpu} \
            --tmp-dir "$(pwd)/tmp"

        rm -r bwa_db tmp
    >>>

    output {
        File bam = "~{prefix}.bam"
        File bam_index = "~{prefix}.bam.bai"
        File? duplicate_metrics = "~{prefix}.duplicate_metrics.txt"
    }

    requirements {
        container: "nvcr.io/nvidia/clara/clara-parabricks:4.8.0-1"
        cpu: ncpu
        memory: "~{memory_gb} GB"
        disks: "~{disk_size_gb} GB"
        gpu: true
        maxRetries: 1
    }

    hints {
        gpu: ngpu
    }
}

task deepvariant {
    meta {
        description: "Call germline variants with NVIDIA Parabricks `deepvariant` (GPU DeepVariant)"
        help: "Reproduces Google DeepVariant 1.9.0 (Parabricks 4.8.0). NVIDIA reports differences only from TensorRT scoring (about 1e-5 in model output) and alt-aligned pileup handling."
        outputs: {
            vcf_output: "VCF file containing called variants",
            vcf_output_index: "Index file for the called variants VCF",
            gvcf_output: "gVCF file containing called variants. Only produced when `gvcf` is true.",
            gvcf_output_index: "Index file for the gVCF. Only produced when `gvcf` is true.",
        }
    }

    parameter_meta {
        reference_fasta: "Reference genome in FASTA format. May be gzipped."
        reference_fasta_index: "Index file for the reference genome FASTA"
        bam: "Input BAM file with aligned reads for sample"
        bam_index: "Index for input BAM file"
        haploid_chromosomes: "List of chromosomes to be treated as haploid during variant calling"
        output_prefix: "Prefix for output VCF and gVCF files"
        use_wes_model: "Use the short-read whole-exome model instead of the whole-genome model"
        use_window_selector_model: {
            description: "Use Parabricks' default window selector model (allele count linear) to choose regions for local realignment",
            help: "Google DeepVariant runs with `ws_use_window_selector_model=false` by default (the WGS and WES model files do not change it), while Parabricks enables the model unless `--disable-use-window-selector-model` is passed. The default here (false) matches Google DeepVariant; NVIDIA reports that the model is faster but slightly less accurate.",
        }
        gvcf: "Also write a gVCF"
        ngpu: "Number of GPUs to use"
        ncpu: "Number of CPU threads to allocate"
        memory_gb: "RAM to allocate for the task, in GB"
        modify_disk_size_gb: "Additional disk size in GB to allocate"
    }

    input {
        File reference_fasta
        File reference_fasta_index
        File bam
        File bam_index
        Array[String] haploid_chromosomes = ["chrX", "chrY"]
        String output_prefix = "deepvariant_output"
        Boolean use_wes_model = false
        Boolean use_window_selector_model = false
        Boolean gvcf = true
        Int ngpu = 1
        Int ncpu = 16
        Int memory_gb = 64
        Int modify_disk_size_gb = 0
    }

    Int disk_size_gb = ceil(size(reference_fasta, "GB") * 4) + ceil(size(bam, "GB")) + 50
        + modify_disk_size_gb
    String filename = basename(bam)

    command <<<
        set -euo pipefail

        ref_fasta=~{basename(reference_fasta, ".gz")}
        gunzip -c "~{reference_fasta}" > "$ref_fasta" \
            || ln -sf "~{reference_fasta}" "$ref_fasta"
        ln -sf "~{reference_fasta_index}" "$ref_fasta.fai"

        ln -s "~{bam}" "~{filename}"
        ln -s "~{bam_index}" "~{filename}.bai"

        mkdir tmp
        pbrun deepvariant \
            --ref "$ref_fasta" \
            --in-bam "~{filename}" \
            --out-variants "~{output_prefix}~{if gvcf then ".g.vcf.gz" else ".vcf.gz"}" \
            ~{if gvcf then "--gvcf" else ""} \
            ~{if use_wes_model then "--use-wes-model" else ""} \
            ~{if use_window_selector_model
                then ""
                else "--disable-use-window-selector-model"} \
            ~{if length(haploid_chromosomes) > 0
                then "--haploid-contigs '" + sep(",", haploid_chromosomes) + "'"
                else ""} \
            --num-gpus ~{ngpu} \
            --tmp-dir "$(pwd)/tmp"

        rm -rf tmp "$ref_fasta" "$ref_fasta.fai" "~{filename}" "~{filename}.bai"
    >>>

    output {
        File vcf_output = "~{output_prefix}.vcf.gz"
        File vcf_output_index = "~{output_prefix}.vcf.gz.tbi"
        File? gvcf_output = "~{output_prefix}.g.vcf.gz"
        File? gvcf_output_index = "~{output_prefix}.g.vcf.gz.tbi"
    }

    requirements {
        container: "nvcr.io/nvidia/clara/clara-parabricks:4.8.0-1"
        cpu: ncpu
        memory: "~{memory_gb} GB"
        disks: "~{disk_size_gb} GB"
        gpu: true
        maxRetries: 1
    }

    hints {
        gpu: ngpu
    }
}
