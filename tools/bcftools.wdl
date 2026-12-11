## [Homepage](https://samtools.github.io/bcftools/)
version 1.3

task view {
    meta {
        description: "Subsets a VCF with `bcftools view` and writes a bgzipped, tabix-indexed VCF"
        help: "Set at most one of `include` and `exclude`, each a bcftools filtering expression (https://samtools.github.io/bcftools/bcftools.html#expressions). For example, `exclude = 'ALT=\"*\"'` removes records with a `*` (spanning deletion) ALT allele, which truvari bench misclassifies. Expressions must not contain single quotes."
        external_help: "https://samtools.github.io/bcftools/bcftools.html#view"
        outputs: {
            filtered_vcf: "Bgzipped VCF with only the selected records",
            filtered_vcf_index: "Tabix index for `filtered_vcf`",
        }
    }

    parameter_meta {
        vcf: "Input VCF. May be bgzipped."
        include: "Keep only records matching this expression (`--include`)"
        exclude: "Remove records matching this expression (`--exclude`)"
        prefix: "Prefix for the output VCF. The extension `.vcf.gz` will be added."
        pass_only: "Keep only records whose FILTER is `PASS` or `.` (`--apply-filters PASS,.`)?"
        modify_disk_size_gb: "Add to or subtract from dynamic disk space allocation. Default disk size is determined by the size of the inputs. Specified in GB."
    }

    input {
        File vcf
        String? include
        String? exclude
        String prefix = basename(basename(vcf, ".gz"), ".vcf") + ".filtered"
        Boolean pass_only = false
        Int modify_disk_size_gb = 0
    }

    Int disk_size_gb = ceil(size(vcf, "GB") * 2) + 10 + modify_disk_size_gb

    command <<<
        set -euo pipefail

        if ~{defined(include) && defined(exclude)}; then
            echo "set at most one of include and exclude" >&2
            exit 1
        fi

        bcftools view \
            ~{"--include '" + include + "'"} \
            ~{"--exclude '" + exclude + "'"} \
            ~{if pass_only then "--apply-filters PASS,." else ""} \
            --output-type z \
            --output "~{prefix}.vcf.gz" \
            "~{vcf}"
        bcftools index --tbi "~{prefix}.vcf.gz"
        echo "kept $(bcftools index -n "~{prefix}.vcf.gz") records" >&2
    >>>

    output {
        File filtered_vcf = prefix + ".vcf.gz"
        File filtered_vcf_index = prefix + ".vcf.gz.tbi"
    }

    requirements {
        container: "quay.io/biocontainers/bcftools:1.22--h3a4d415_1"
        cpu: 1
        memory: "4 GB"
        disks: "~{disk_size_gb} GB"
        maxRetries: 1
    }
}
