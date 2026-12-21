## [Homepage](https://github.com/lh3/bwa)
version 1.3

task bwa_aln {
    meta {
        description: "Maps Single-End FASTQ files to BAM format using bwa aln"
        outputs: {
            bam: "Aligned BAM format file",
        }
    }

    parameter_meta {
        fastq: "Input FASTQ file to align with bwa"
        bwa_db_tar_gz: "Gzipped tar archive of the bwa reference files. Files should be at the root of the archive."
        read_group: {
            description: "Read group information for BWA to insert into the header. BWA format: '@RG\tID:foo\tSM:bar'",
        }
        prefix: {
            description: "Prefix for the BAM file. The extension `.bam` will be added.",
            help: "See `../README.md` for more information on the default prefix evaluation.",
            group: "Common",
        }
        use_all_cores: {
            description: "Use all cores? Recommended for cloud environments.",
            group: "Common",
        }
        ncpu: {
            description: "Number of cores to allocate for task",
            group: "Common",
        }
        modify_disk_size_gb: "Add to or subtract from dynamic disk space allocation. Default disk size is determined by the size of the inputs. Specified in GB."
    }

    input {
        File fastq
        File bwa_db_tar_gz
        # SECURITY: untrusted input, see "Untrusted string inputs" in best-practices.md
        env String read_group
        String prefix = sub(basename(fastq), "(([_.][rR](?:ead)?[12])((?:[_.-][^_.-]*?)*?))?\\.(fastq|fq)(\\.gz)?$",
            ""  # Once replacing with capturing groups is supported, replace with group 3
        )
        Boolean use_all_cores = false
        Int ncpu = 2
        Int modify_disk_size_gb = 0
    }

    String output_bam = prefix + ".bam"

    Float input_fastq_size = size(fastq, "GB")
    Float reference_size = size(bwa_db_tar_gz, "GB")
    Int disk_size_gb = (ceil((input_fastq_size + reference_size) * 2) + 10 + modify_disk_size_gb
    )

    command <<<
        set -euo pipefail

        n_cores=~{ncpu}
        if ~{use_all_cores}; then
            n_cores=$(nproc)
        fi
        # -1 because samtools uses one more core than `--threads` specifies
        samtools_cores=$(( n_cores - 1 ))

        mkdir bwa_db
        tar -C bwa_db -xzf "~{bwa_db_tar_gz}" --no-same-owner
        PREFIX=$(basename bwa_db/*.ann ".ann")

        bwa aln -t "$n_cores" bwa_db/"$PREFIX" "~{fastq}" > sai

        bwa samse \
            -r  "$read_group" \
            bwa_db/"$PREFIX" \
            sai \
            "~{fastq}" \
            | samtools view --threads "$samtools_cores" -hb - \
            > "~{output_bam}"

        rm -r bwa_db sai
    >>>

    output {
        File bam = output_bam
    }

    requirements {
        cpu: ncpu
        memory: "5 GB"
        disks: "~{disk_size_gb} GB"
        container: "ghcr.io/stjudecloud/bwa:0.7.17-2"
        maxRetries: 1
    }
}

task bwa_aln_pe {
    meta {
        description: "Maps Paired-End FASTQ files to BAM format using bwa aln"
        outputs: {
            bam: "Aligned BAM format file",
        }
    }

    parameter_meta {
        read_one_fastq_gz: {
            description: "Input gzipped FASTQ read one file to align with bwa",
            stream: false,
        }
        read_two_fastq_gz: {
            description: "Input gzipped FASTQ read two file to align with bwa",
            stream: false,
        }
        bwa_db_tar_gz: "Gzipped tar archive of the bwa reference files. Files should be at the root of the archive."
        read_group: {
            description: "Read group information for BWA to insert into the header. BWA format: '@RG\tID:foo\tSM:bar'",
        }
        prefix: "Prefix for the BAM file. The extension `.bam` will be added."
        use_all_cores: {
            description: "Use all cores? Recommended for cloud environments.",
            group: "Common",
        }
        ncpu: {
            description: "Number of cores to allocate for task",
            group: "Common",
        }
        modify_disk_size_gb: "Add to or subtract from dynamic disk space allocation. Default disk size is determined by the size of the inputs. Specified in GB."
    }

    input {
        File read_one_fastq_gz
        File read_two_fastq_gz
        File bwa_db_tar_gz
        # SECURITY: untrusted input, see "Untrusted string inputs" in best-practices.md
        env String read_group
        String prefix = sub(basename(read_one_fastq_gz), "([_\\.][rR][12])?(\\.subsampled)?\\.(fastq|fq)(\\.gz)?$",
            "")
        Boolean use_all_cores = false
        Int ncpu = 4
        Int modify_disk_size_gb = 0
    }

    String output_bam = prefix + ".bam"

    Float input_fastq_size = (size(read_one_fastq_gz, "GB") + size(read_two_fastq_gz, "GB"
    ))
    Float reference_size = size(bwa_db_tar_gz, "GB")
    Int disk_size_gb = (ceil((input_fastq_size + reference_size) * 2) + 5 + modify_disk_size_gb
    )

    command <<<
        set -euo pipefail

        n_cores=~{ncpu}
        if ~{use_all_cores}; then
            n_cores=$(nproc)
        fi
        # -1 because samtools uses one more core than `--threads` specifies
        samtools_cores=$(( n_cores - 1 ))

        mkdir bwa_db
        tar -C bwa_db -xzf "~{bwa_db_tar_gz}" --no-same-owner
        PREFIX=$(basename bwa_db/*.ann ".ann")

        CWD_R1='~{basename(read_one_fastq_gz)}'
        CWD_R2='~{basename(read_two_fastq_gz)}'

        ln -s "~{read_one_fastq_gz}" "$CWD_R1"
        ln -s "~{read_two_fastq_gz}" "$CWD_R2"

        # Align each read to a `.sai` file first and check both succeeded.
        # Feeding `bwa sampe` through process substitution hid `bwa aln`
        # failures, which could leave a truncated BAM.
        bwa aln -t "$n_cores" bwa_db/"$PREFIX" "$CWD_R1" > read_one.sai &
        read_one_pid=$!
        bwa aln -t "$n_cores" bwa_db/"$PREFIX" "$CWD_R2" > read_two.sai &
        read_two_pid=$!
        wait "$read_one_pid"
        wait "$read_two_pid"

        bwa sampe \
           -r "$read_group" \
            bwa_db/"$PREFIX" \
            read_one.sai \
            read_two.sai \
            "$CWD_R1" "$CWD_R2" \
            | samtools view --no-PG --threads "$samtools_cores" -hb - \
            > "~{output_bam}"

        rm -r bwa_db
        rm "$CWD_R1" "$CWD_R2" read_one.sai read_two.sai
    >>>

    output {
        File bam = output_bam
    }

    requirements {
        cpu: ncpu
        memory: "17 GB"
        disks: "~{disk_size_gb} GB"
        container: "ghcr.io/stjudecloud/bwa:0.7.17-2"
        maxRetries: 1
    }
}

task bwa_mem {
    meta {
        description: "Maps FASTQ files to BAM format using bwa mem"
        outputs: {
            bam: "Aligned BAM format file",
        }
    }

    parameter_meta {
        read_one_fastq_gz: "Input gzipped FASTQ read one file to align with bwa"
        bwa_db_tar_gz: "Gzipped tar archive of the bwa reference files. Files should be at the root of the archive."
        read_group: {
            description: "Read group information for BWA to insert into the header. BWA format: '@RG\tID:foo\tSM:bar'",
        }
        read_two_fastq_gz: "Input gzipped FASTQ read two file to align with bwa"
        prefix: "Prefix for the BAM file. The extension `.bam` will be added."
        use_all_cores: {
            description: "Use all cores? Recommended for cloud environments.",
            group: "Common",
        }
        ncpu: {
            description: "Number of cores to allocate for task",
            group: "Common",
        }
        modify_disk_size_gb: "Add to or subtract from dynamic disk space allocation. Default disk size is determined by the size of the inputs. Specified in GB."
    }

    input {
        File read_one_fastq_gz
        File bwa_db_tar_gz
        # SECURITY: untrusted input, see "Untrusted string inputs" in best-practices.md
        env String read_group
        File? read_two_fastq_gz
        String prefix = sub(basename(read_one_fastq_gz), "([_\\.][rR][12])?(\\.subsampled)?\\.(fastq|fq)(\\.gz)?$",
            "")
        Boolean use_all_cores = false
        Int ncpu = 4
        Int modify_disk_size_gb = 0
    }

    String output_bam = prefix + ".bam"

    Float input_fastq_size = size(read_one_fastq_gz, "GB") + size(read_two_fastq_gz, "GB")
    Float reference_size = size(bwa_db_tar_gz, "GB")
    Int disk_size_gb = (ceil((input_fastq_size + reference_size) * 2) + 10 + modify_disk_size_gb
    )

    command <<<
        set -euo pipefail

        n_cores=~{ncpu}
        if ~{use_all_cores}; then
            n_cores=$(nproc)
        fi
        # -1 because samtools uses one more core than `--threads` specifies
        samtools_cores=$(( n_cores - 1 ))

        mkdir bwa_db
        tar -C bwa_db -xzf "~{bwa_db_tar_gz}" --no-same-owner
        PREFIX=$(basename bwa_db/*.ann ".ann")

        ln -sf "~{read_one_fastq_gz}" .
        ~{"ln -sf '" + read_two_fastq_gz + "' ."}

        bwa mem \
            -t "$n_cores" \
            -R "$read_group" \
            bwa_db/"$PREFIX" \
            "~{basename(read_one_fastq_gz)}" \
            ~{if defined(read_two_fastq_gz)
                then "'" + basename(select_first([
                    read_two_fastq_gz,
                ])) + "'"
                else ""} \
            | samtools view --no-PG --threads "$samtools_cores" -hb - \
            > "~{output_bam}"

        rm -r bwa_db
        rm "~{basename(read_one_fastq_gz)}"
        ~{if defined(read_two_fastq_gz)
            then "rm '" + basename(select_first([
                read_two_fastq_gz,
            ])) + "'"
            else ""}
    >>>

    output {
        File bam = output_bam
    }

    requirements {
        cpu: ncpu
        memory: "25 GB"
        disks: "~{disk_size_gb} GB"
        container: "ghcr.io/stjudecloud/bwa:0.7.17-2"
        maxRetries: 1
    }
}

task build_bwa_db {
    meta {
        description: "Creates a BWA index and returns it as a compressed tar archive"
        outputs: {
            bwa_db_tar_gz: "Tarballed bwa reference files",
        }
    }

    parameter_meta {
        reference_fasta: "Input reference Fasta file to index with bwa. Should be compressed with gzip."
        db_name: {
            description: "Name of the output gzipped tar archive of the bwa reference files. The extension `.tar.gz` will be added.",
            group: "Common",
        }
        modify_disk_size_gb: "Add to or subtract from dynamic disk space allocation. Default disk size is determined by the size of the inputs. Specified in GB."
    }

    input {
        File reference_fasta
        String db_name = "bwa_db"
        Int modify_disk_size_gb = 0
    }

    Float input_fasta_size = size(reference_fasta, "GB")
    # Size disk from the uncompressed genome (about 4x a gzipped FASTA):
    # the BWA index is about 1.5x the genome size, and the tarball adds about as much again.
    String fasta_name = basename(reference_fasta)
    Boolean fasta_is_gzipped = basename(fasta_name, ".gz") != fasta_name
    Float uncompressed_fasta_size = if fasta_is_gzipped
        then input_fasta_size * 4
        else input_fasta_size
    Int disk_size_gb = ceil(uncompressed_fasta_size * 4) + 10 + modify_disk_size_gb
    String bwa_db_out_name = db_name + ".tar.gz"

    command <<<
        set -euo pipefail

        ref_fasta=~{basename(reference_fasta, ".gz")}
        if [[ "~{reference_fasta}" == *.gz ]]; then
            gunzip -c "~{reference_fasta}" > "$ref_fasta"
        else
            ln -sf "~{reference_fasta}" "$ref_fasta"
        fi

        bwa index "$ref_fasta"

        tar -czf "~{bwa_db_out_name}" "$ref_fasta"*
    >>>

    output {
        File bwa_db_tar_gz = bwa_db_out_name
    }

    requirements {
        memory: "5 GB"
        disks: "~{disk_size_gb} GB"
        container: "ghcr.io/stjudecloud/bwa:0.7.17-2"
        maxRetries: 1
    }
}
