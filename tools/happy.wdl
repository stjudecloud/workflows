## [Homepage](https://github.com/Illumina/hap.py)
version 1.3

#@ except: NamingConvention
enum HappyEngine {
    xcmp,
    vcfeval,
}

task hap_py {
    meta {
        description: "Compares a query VCF against a truth VCF with hap.py and reports stratified precision/recall for SNVs and indels"
        help: "Follows the GA4GH small-variant benchmarking definitions. The summary reports both `ALL` and `PASS` filter rows, so non-PASS query records do not need to be removed beforehand. Pass a stratification TSV (e.g. the GIAB genome stratifications) to obtain per-region metrics in the extended CSV."
        external_help: "https://github.com/Illumina/hap.py/blob/master/doc/happy.md"
        outputs: {
            summary: "Summary CSV with TRUTH.TOTAL, TP, FN, FP, recall, precision and F1 for SNP and INDEL at ALL and PASS filter levels",
            extended: "Extended CSV with metrics for every stratification region and variant subtype",
            metrics_json: "Gzipped JSON with all computed metrics",
            annotated_vcf: "VCF of truth and query records annotated with benchmarking decisions (TP/FP/FN)",
            roc_all: "ROC curve data across the quality score given by `roc_feature`",
        }
    }

    parameter_meta {
        truth_vcf: "Truth (benchmark) VCF. For pipeline-vs-pipeline concordance, this is the reference pipeline's callset."
        truth_vcf_index: "Tabix index for the truth VCF"
        query_vcf: "Query VCF to evaluate"
        query_vcf_index: "Tabix index for the query VCF"
        reference_fasta: "Reference genome FASTA. Must be the exact reference the query was called against. May be gzipped."
        reference_fasta_index: "FASTA index (.fai) for the uncompressed reference"
        confident_regions_bed: "Benchmark (confident) regions BED. Passed to `-f`. Outside these regions, query calls are not counted as FPs."
        target_regions_bed: "Optional BED to restrict the comparison to (e.g. exome capture targets). Passed to `-T`."
        stratifications_tar_gz: "Optional gzipped tarball of stratification BEDs plus a TSV index (e.g. GIAB genome-stratifications)"
        vcfeval_template_tar_gz: "Optional gzipped tarball of an RTG SDF of the reference (from `rtg format`); used with the `vcfeval` engine"
        stratifications_tsv: "Path, relative to the root of `stratifications_tar_gz`, of the stratification TSV index"
        engine: {
            description: "Comparison engine. `vcfeval` (RTG Tools, included in the container) is the GA4GH/GIAB-recommended engine.",
            choices: [
                "xcmp",
                "vcfeval",
            ],
        }
        prefix: "Prefix for the output files"
        roc_feature: "Query INFO/FORMAT field used to compute ROC curves (passed to `--roc`)"
        threads: "Number of threads to use"
        memory_gb: {
            description: "RAM to allocate for the task, in GB",
            help: "The default suits a 30x whole-genome callset scored with 8 threads and the full GIAB stratification set, which peaked at 77-139 GB. Small inputs (exome callsets, single chromosomes) need far less.",
        }
        modify_disk_size_gb: "Add to or subtract from dynamic disk space allocation. Default disk size is determined by the size of the inputs. Specified in GB."
    }

    input {
        File truth_vcf
        File truth_vcf_index
        File query_vcf
        File query_vcf_index
        File reference_fasta
        File reference_fasta_index
        File? confident_regions_bed
        File? target_regions_bed
        File? stratifications_tar_gz
        File? vcfeval_template_tar_gz
        String? stratifications_tsv
        HappyEngine engine = HappyEngine.vcfeval
        String prefix = basename(query_vcf, ".vcf.gz")
        String roc_feature = "QUAL"
        Int threads = 8
        Int memory_gb = 160
        Int modify_disk_size_gb = 0
    }

    Int disk_size_gb = ceil(size(reference_fasta, "GB") * 4) + ceil(size(truth_vcf, "GB")
        * 4) + ceil(size(query_vcf, "GB") * 4) + ceil(size(stratifications_tar_gz, "GB") * 3
    ) + 20 + modify_disk_size_gb

    String ref_name = basename(reference_fasta, ".gz")
    Boolean use_vcfeval = (engine == HappyEngine.vcfeval)

    command <<<
        set -euo pipefail

        # check assumptions before the (long) comparison
        ~{if defined(stratifications_tar_gz) != defined(stratifications_tsv)
            then "echo 'stratifications_tar_gz and stratifications_tsv must be given together' >&2; exit 1"
            else ""}
        ~{if use_vcfeval && !defined(vcfeval_template_tar_gz)
            then "command -v rtg > /dev/null || { echo 'engine=vcfeval requires rtg on the PATH or vcfeval_template_tar_gz' >&2; exit 1; }"
            else ""}

        ref_fasta="~{ref_name}"
        gunzip -c "~{reference_fasta}" > "$ref_fasta" \
            || ln -sf "~{reference_fasta}" "$ref_fasta"
        ln -sf "~{reference_fasta_index}" "$ref_fasta.fai"

        ln -s "~{truth_vcf}" truth.vcf.gz
        ln -s "~{truth_vcf_index}" truth.vcf.gz.tbi
        ln -s "~{query_vcf}" query.vcf.gz
        ln -s "~{query_vcf_index}" query.vcf.gz.tbi

        strata_arg=""
        if [ -n "~{select_first([stratifications_tsv, ""])}" ]; then
            mkdir strata
            tar -xzf "~{stratifications_tar_gz}" -C strata
            strata_arg="--stratification strata/~{stratifications_tsv}"
        fi

        sdf_arg=""
        if [ -n "~{if defined(vcfeval_template_tar_gz) then "yes" else ""}" ]; then
            mkdir sdf
            tar -xzf "~{vcfeval_template_tar_gz}" -C sdf --strip-components 1
            sdf_arg="--engine-vcfeval-template sdf"
        fi

        # shellcheck disable=SC2086
        hap.py \
            truth.vcf.gz \
            query.vcf.gz \
            -r "$ref_fasta" \
            -o "~{prefix}" \
            ~{"-f '" + confident_regions_bed + "'"} \
            ~{"-T '" + target_regions_bed + "'"} \
            $strata_arg \
            --engine ~{engine} \
            $sdf_arg \
            --roc "~{roc_feature}" \
            --threads ~{threads}

        rm -rf "$ref_fasta" "$ref_fasta.fai" truth.vcf.gz truth.vcf.gz.tbi \
            query.vcf.gz query.vcf.gz.tbi strata sdf
    >>>

    output {
        File summary = prefix + ".summary.csv"
        File extended = prefix + ".extended.csv"
        File metrics_json = prefix + ".metrics.json.gz"
        File? annotated_vcf = prefix + ".vcf.gz"
        File? roc_all = prefix + ".roc.all.csv.gz"
    }

    requirements {
        container: "ghcr.io/stjudecloud/hap.py:0.3.14-0"
        cpu: threads
        memory: "~{memory_gb} GB"
        disks: "~{disk_size_gb} GB"
        maxRetries: 1
    }
}

task som_py {
    meta {
        description: "Compares a somatic query VCF against a somatic truth VCF with som.py (distributed with hap.py)"
        help: "som.py matches records at the site level and does not use genotypes, which suits tumor/normal VCFs. Callers that split SNVs and indels into separate files (e.g. Strelka2) should be evaluated once per file. Non-PASS query records are excluded unless `include_nonpass` is set."
        external_help: "https://github.com/Illumina/hap.py/blob/master/doc/sompy.md"
        outputs: {
            stats: "CSV with TP, FP, FN, recall and precision per variant type",
            metrics_json: "JSON with all computed metrics",
        }
    }

    parameter_meta {
        truth_vcf: "Somatic truth VCF (e.g. SEQC2 HCC1395 high-confidence somatic SNVs/indels)"
        truth_vcf_index: "Tabix index for the truth VCF"
        query_vcf: "Somatic query VCF to evaluate"
        query_vcf_index: "Tabix index for the query VCF"
        reference_fasta: "Reference genome FASTA. May be gzipped."
        reference_fasta_index: "FASTA index (.fai) for the uncompressed reference"
        confident_regions_bed: "High-confidence regions BED for the truth set. Passed to `-f`; query calls outside it are not counted as FPs."
        restrict_regions_bed: "Optional BED to restrict both truth and query to (passed to `-R`), e.g. exome targets"
        prefix: "Prefix for the output files"
        include_nonpass: "Include non-PASS query records in the comparison?"
        memory_gb: "RAM to allocate for the task, in GB"
        modify_disk_size_gb: "Add to or subtract from dynamic disk space allocation. Default disk size is determined by the size of the inputs. Specified in GB."
    }

    input {
        File truth_vcf
        File truth_vcf_index
        File query_vcf
        File query_vcf_index
        File reference_fasta
        File reference_fasta_index
        File? confident_regions_bed
        File? restrict_regions_bed
        String prefix = basename(query_vcf, ".vcf.gz")
        Boolean include_nonpass = false
        Int memory_gb = 16
        Int modify_disk_size_gb = 0
    }

    Int disk_size_gb = ceil(size(reference_fasta, "GB") * 4) + ceil(size(truth_vcf, "GB")
        * 2) + ceil(size(query_vcf, "GB") * 2) + 10 + modify_disk_size_gb

    String ref_name = basename(reference_fasta, ".gz")

    command <<<
        set -euo pipefail

        ref_fasta="~{ref_name}"
        gunzip -c "~{reference_fasta}" > "$ref_fasta" \
            || ln -sf "~{reference_fasta}" "$ref_fasta"
        ln -sf "~{reference_fasta_index}" "$ref_fasta.fai"

        ln -s "~{truth_vcf}" truth.vcf.gz
        ln -s "~{truth_vcf_index}" truth.vcf.gz.tbi
        ln -s "~{query_vcf}" query.vcf.gz
        ln -s "~{query_vcf_index}" query.vcf.gz.tbi

        som.py \
            truth.vcf.gz \
            query.vcf.gz \
            -r "$ref_fasta" \
            -o "~{prefix}" \
            ~{"-f '" + confident_regions_bed + "'"} \
            ~{"-R '" + restrict_regions_bed + "'"} \
            ~{if include_nonpass then "--include-nonpass" else ""}

        rm -f "$ref_fasta" "$ref_fasta.fai" truth.vcf.gz truth.vcf.gz.tbi \
            query.vcf.gz query.vcf.gz.tbi
    >>>

    output {
        File stats = prefix + ".stats.csv"
        File? metrics_json = prefix + ".metrics.json"
    }

    requirements {
        container: "ghcr.io/stjudecloud/hap.py:0.3.14-0"
        cpu: 1
        memory: "~{memory_gb} GB"
        disks: "~{disk_size_gb} GB"
        maxRetries: 1
    }
}

task build_vcfeval_template {
    meta {
        description: "Converts a reference FASTA to an RTG Tools SDF for use as the hap.py `vcfeval` template"
        help: "hap.py with `engine: vcfeval` builds this SDF itself on every run unless a template is supplied. Build it once per reference and pass it as `vcfeval_template_tar_gz`. The SDF must come from the exact FASTA used for calling and benchmarking."
        external_help: "https://cdn.jsdelivr.net/gh/RealTimeGenomics/rtg-tools@master/installer/resources/tools/RTGOperationsManual.pdf"
        outputs: {
            sdf_tar_gz: "Gzipped tar archive containing a single top-level SDF directory",
        }
    }

    parameter_meta {
        reference_fasta: "Reference genome in FASTA format. May be gzipped."
        sdf_name: "Name of the SDF directory. The extension `.tar.gz` will be added to the archive."
        memory_gb: "RAM to allocate for the task, in GB"
        modify_disk_size_gb: "Add to or subtract from dynamic disk space allocation. Default disk size is determined by the size of the inputs. Specified in GB."
    }

    input {
        File reference_fasta
        String sdf_name = basename(basename(reference_fasta, ".gz"), ".fa") + ".sdf"
        Int memory_gb = 8
        Int modify_disk_size_gb = 0
    }

    Int disk_size_gb = ceil(size(reference_fasta, "GB") * 4) + 10 + modify_disk_size_gb

    command <<<
        set -euo pipefail

        rtg RTG_MEM=~{memory_gb - 1}g format -o "~{sdf_name}" "~{reference_fasta}"
        tar -czf "~{sdf_name}.tar.gz" "~{sdf_name}"
        rm -rf "~{sdf_name}"
    >>>

    output {
        File sdf_tar_gz = sdf_name + ".tar.gz"
    }

    requirements {
        container: "ghcr.io/stjudecloud/hap.py:0.3.14-0"
        cpu: 1
        memory: "~{memory_gb} GB"
        disks: "~{disk_size_gb} GB"
        maxRetries: 1
    }
}
