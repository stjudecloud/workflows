version 1.3

import "../../tools/bcftools.wdl"
import "../../tools/happy.wdl"
import "../../tools/truvari.wdl"

struct Callset {
    meta {
        description: "A named, indexed VCF produced by one aligner + caller combination"
    }

    parameter_meta {
        name: "Unique label for the callset, e.g. `bwamem2.deepvariant`. Used to prefix output files."
        vcf: "bgzipped VCF"
        vcf_index: "Tabix index for the VCF"
    }

    String name
    File vcf
    File vcf_index
}

workflow benchmark_variant_calls {
    meta {
        name: "Variant call benchmarking"
        description: "Scores outputs of the evaluation alignment/variant-calling workflows against truth sets and against each other"
        help: "Germline small variants are scored with hap.py (optionally stratified, e.g. by GIAB genome stratifications), somatic SNVs/indels with som.py, and structural variants with truvari (after removing `ALT=*` records, which truvari misclassifies). When `run_pairwise_concordance` is true, every pair of germline small-variant callsets is also compared with hap.py (the first of the pair as truth), giving the pipeline-vs-pipeline discordance used for functional-equivalence testing (Regier et al. 2018). All callsets must be on the same reference as the truth sets."
        category: "Utility"
        outputs: {
            germline_summaries: "hap.py summary CSVs, one per germline callset",
            germline_extended: "hap.py extended (stratified) CSVs, one per germline callset",
            concordance_summaries: "hap.py summary CSVs for each pair of germline callsets",
            somatic_stats: "som.py stats CSVs, one per somatic callset",
            sv_summaries: "truvari summary JSONs, one per SV callset",
            sv_outputs: "truvari output directory tarballs, one per SV callset",
        }
        allowNestedInputs: true
    }

    parameter_meta {
        reference_fasta: "Reference genome FASTA used for all callsets and truth sets"
        reference_fasta_index: "FASTA index (.fai) for the uncompressed reference"
        germline_truth_vcf: "Germline small-variant truth VCF (e.g. GIAB HG002 v4.2.1 or the Q100 benchmark)"
        germline_truth_vcf_index: "Tabix index for the germline truth VCF"
        germline_truth_bed: "Benchmark regions BED for the germline truth set"
        somatic_truth_vcf: "Somatic truth VCF (e.g. SEQC2 HCC1395)"
        somatic_truth_vcf_index: "Tabix index for the somatic truth VCF"
        somatic_truth_bed: "High-confidence regions BED for the somatic truth set"
        sv_truth_vcf: "Structural variant truth VCF"
        sv_truth_vcf_index: "Tabix index for the SV truth VCF"
        sv_truth_bed: "Benchmark regions BED for the SV truth set"
        target_regions_bed: "Optional BED restricting all small-variant comparisons, e.g. exome capture targets"
        stratifications_tar_gz: "Optional gzipped tarball of stratification BEDs plus a TSV index (e.g. GIAB genome-stratifications)"
        vcfeval_template_tar_gz: "Optional gzipped RTG SDF of `reference_fasta`, reused by every hap.py comparison"
        stratifications_tsv: "Path, relative to the root of `stratifications_tar_gz`, of the stratification TSV index"
        germline_callsets: "Germline small-variant callsets to score (single-sample VCFs)"
        somatic_callsets: "Somatic SNV/indel callsets to score. List Strelka2 SNV and indel VCFs as separate entries."
        sv_callsets: "Structural variant callsets to score (e.g. Manta `diploidSV.vcf.gz`)"
        run_pairwise_concordance: "Compare every pair of germline callsets with each other?"
        concordance_uses_truth_bed: "Restrict pairwise concordance to `germline_truth_bed`? If false, the comparison is genome-wide (or limited to `target_regions_bed`)."
    }

    input {
        File reference_fasta
        File reference_fasta_index
        File? germline_truth_vcf
        File? germline_truth_vcf_index
        File? germline_truth_bed
        File? somatic_truth_vcf
        File? somatic_truth_vcf_index
        File? somatic_truth_bed
        File? sv_truth_vcf
        File? sv_truth_vcf_index
        File? sv_truth_bed
        File? target_regions_bed
        File? stratifications_tar_gz
        File? vcfeval_template_tar_gz
        String? stratifications_tsv
        Array[Callset] germline_callsets = []
        Array[Callset] somatic_callsets = []
        Array[Callset] sv_callsets = []
        Boolean run_pairwise_concordance = true
        Boolean concordance_uses_truth_bed = false
    }

    Boolean score_germline = length(germline_callsets) > 0 && defined(germline_truth_vcf)
        && defined(germline_truth_vcf_index)
    Boolean score_somatic = length(somatic_callsets) > 0 && defined(somatic_truth_vcf) && defined(
        somatic_truth_vcf_index
    )
    Boolean score_sv = length(sv_callsets) > 0 && defined(sv_truth_vcf) && defined(
        sv_truth_vcf_index
    )

    if (score_germline) {
        scatter (callset in germline_callsets) {
            call happy.hap_py as germline_happy {
                truth_vcf = select_first([germline_truth_vcf]),
                truth_vcf_index = select_first([germline_truth_vcf_index]),
                query_vcf = callset.vcf,
                query_vcf_index = callset.vcf_index,
                reference_fasta,
                reference_fasta_index,
                confident_regions_bed = germline_truth_bed,
                target_regions_bed,
                stratifications_tar_gz,
                stratifications_tsv,
                vcfeval_template_tar_gz,
                prefix = callset.name,
            }
        }
    }

    if (run_pairwise_concordance && length(germline_callsets) > 1) {
        scatter (i in range(length(germline_callsets))) {
            scatter (j in range(length(germline_callsets))) {
                if (j > i) {
                    call happy.hap_py as pairwise_happy {
                        truth_vcf = germline_callsets[i].vcf,
                        truth_vcf_index = germline_callsets[i].vcf_index,
                        query_vcf = germline_callsets[j].vcf,
                        query_vcf_index = germline_callsets[j].vcf_index,
                        reference_fasta,
                        reference_fasta_index,
                        confident_regions_bed = if concordance_uses_truth_bed
                            then germline_truth_bed
                            else None,
                        target_regions_bed,
                        vcfeval_template_tar_gz,
                        prefix = "~{germline_callsets[i].name}__vs__~{germline_callsets[j].name}",
                    }
                }
            }
        }
    }

    if (score_somatic) {
        scatter (callset in somatic_callsets) {
            call happy.som_py as somatic_sompy {
                truth_vcf = select_first([somatic_truth_vcf]),
                truth_vcf_index = select_first([somatic_truth_vcf_index]),
                query_vcf = callset.vcf,
                query_vcf_index = callset.vcf_index,
                reference_fasta,
                reference_fasta_index,
                confident_regions_bed = somatic_truth_bed,
                restrict_regions_bed = target_regions_bed,
                prefix = callset.name,
            }
        }
    }

    if (score_sv) {
        call bcftools.view as sv_truth_no_star {
            vcf = select_first([sv_truth_vcf]),
            exclude = "ALT=\"*\"",
        }

        scatter (callset in sv_callsets) {
            call bcftools.view as sv_callset_no_star {
                vcf = callset.vcf,
                exclude = "ALT=\"*\"",
            }

            call truvari.bench as sv_truvari {
                base_vcf = sv_truth_no_star.filtered_vcf,
                base_vcf_index = sv_truth_no_star.filtered_vcf_index,
                comp_vcf = sv_callset_no_star.filtered_vcf,
                comp_vcf_index = sv_callset_no_star.filtered_vcf_index,
                reference_fasta,
                reference_fasta_index,
                include_bed = sv_truth_bed,
                prefix = callset.name,
            }
        }
    }

    output {
        Array[File] germline_summaries = select_first([germline_happy.summary, []])
        Array[File] germline_extended = select_first([germline_happy.extended, []])
        Array[File] concordance_summaries = select_all(flatten(select_first([
            pairwise_happy.summary,
            [],
        ])))
        Array[File] somatic_stats = select_first([somatic_sompy.stats, []])
        Array[File] sv_summaries = select_first([sv_truvari.summary, []])
        Array[File] sv_outputs = select_first([sv_truvari.results_tar_gz, []])
    }
}
