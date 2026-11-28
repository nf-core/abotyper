/*
  SUBWORKFLOW: VARIANTS_QUANTIFICATION
*/

//   Description: Calls small variants (with phasing) from each sample's aligned BAM using
//   Clair3 (--gvcf --enable_phasing), then converts its gVCF and phased VCF
//   into the per-position metrics / haplotype table PREDICTABOPHENOTYPE
//   expects (ABOTYPERCORE_CLAIR2METRICS, ABOTYPERCORE_CLAIR2HAPLOTYPES). Also regenerates the
//   ABO panel BED from the panel YAML once per run (ABOTYPERCORE_PANELTOBED), broadcast
//   to every sample here and to the sibling VARIANTS_QC subworkflow.

include { CLAIR3                        } from '../../../modules/nf-core/clair3/main'
include { CLAIR3_DOWNLOADMODEL          } from '../../../modules/local/clair3/downloadmodel/main'
include { ABOTYPERCORE_PANELTOBED       } from '../../../modules/local/abotypercore/paneltobed/main'
include { ABOTYPERCORE_CLAIR2METRICS    } from '../../../modules/local/abotypercore/clair2metrics/main'
include { ABOTYPERCORE_CLAIR2HAPLOTYPES } from '../../../modules/local/abotypercore/clair2haplotypes/main'
include { SAMTOOLS_MPILEUP              } from '../../../modules/nf-core/samtools/mpileup/main'
include { ABOTYPERCORE_PILEUP2METRICS   } from '../../../modules/local/abotypercore/pileup2metrics/main'

workflow VARIANTS_QUANTIFICATION {
    take:
    ch_bam     // channel: [ val(meta),  path(bam)   ]
    ch_bai     // channel: [ val(meta),  path(bai)   ]
    ch_fasta   // channel: [ val(meta1), path(fasta) ]
    ch_fai     // channel: [ val(meta1), path(fai)   ]
    clair3_model // map: url (download), else path (channel of a model folder), else packaged (model name)
    panel_file // path: variant panel (--abo_panel), or [] for the panel bundled with abotyper-core
    region_bed // channel: BED of the region Clair3 calls in (abo_clair3_region.bed), or [] for none

    main:

    // Join BAM and BAI (metadata matches exactly)
    ch_bam_bai = ch_bam.join(ch_bai, by: 0)

    // .combine always returns a queue channel; .first() makes it a reusable
    // value channel so it can be broadcast to every sample.
    ch_fasta_fai = ch_fasta
        .combine(ch_fai)
        .map { fasta_meta, fasta, _fai_meta, fai -> [fasta_meta, fasta, fai] }
        .first()

    //
    // Clair3 model: [packaged model name, user model folder] -- exactly one is set
    //
    if (clair3_model.url) {
        // MODULE: CLAIR3_DOWNLOADMODEL
        CLAIR3_DOWNLOADMODEL(clair3_model.url)
        ch_model = CLAIR3_DOWNLOADMODEL.out.model_dir.map { model_dir -> ["", model_dir] }
    } else if (clair3_model.path) {
        ch_model = clair3_model.path.map { model_dir -> ["", model_dir] }
    } else {
        ch_model = channel.value([clair3_model.packaged, []])
    }

    //
    // MODULE: CLAIR3
    //
    ch_clair3_input = ch_bam_bai
        .combine(ch_model)
        // wrapped so that "no BED" ([]) still adds one element to the tuple
        .combine(region_bed.map { bed -> [bed] })
        // The model folder stays a Path: turning it into a string drops the s3:// / gs:// / az:// scheme,
        // so the model could not be staged when the work directory is in cloud storage.
        .map { meta, bam, bai, packaged_model, model_dir, bed -> [meta, bam, bai, bed, packaged_model, model_dir, "ont"] }

    CLAIR3(
        ch_clair3_input,
        ch_fasta.map { meta1, fasta -> [meta1, fasta] }.first(), // convert to value channel
        ch_fai.map { meta1, fai -> [meta1, fai] }.first(), // convert to value channel
    )

    // CLAIR3 runs with errorStrategy 'ignore': say so at run time when a sample gets no gVCF.
    // (Such samples are still typed from the BAM pileup by ABOTYPERCORE_PILEUP2METRICS, and flagged REVIEW.)
    ch_bam_bai
        .join(CLAIR3.out.gvcf, by: 0, remainder: true)
        .filter { row -> row[3] == null }
        .subscribe { row -> log.warn "Clair3 produced no gVCF for sample '${row[0].id}': relying on the BAM pileup alone (flagged REVIEW)" }

    //
    // MODULE: ABOTYPERCORE_PANELTOBED
    //
    ABOTYPERCORE_PANELTOBED(panel_file)

    //
    // MODULE: ABOTYPERCORE_CLAIR2METRICS
    //
    // Converts Clair3's gVCF into HAPLOSCAN-format metrics, replacing
    // HAPLOSCAN as the ABOTYPERCORE_PREDICTPHENOTYPE (abotyper-predict-phenotype) input.
    ABOTYPERCORE_CLAIR2METRICS(
        CLAIR3.out.gvcf,
        panel_file,
    )

    //
    // MODULE: ABOTYPERCORE_CLAIR2HAPLOTYPES
    //
    // Converts Clair3's phased VCF into HAPLOSCAN-format Haplotypes.tsv,
    // driving PREDICTABOPHENOTYPE's PhaseConfidence scoring. Synthesized
    // from phase-set allele depths, not literal per-read observations --
    // see the abotyper-core clair2haplotypes docstring.
    ABOTYPERCORE_CLAIR2HAPLOTYPES(
        CLAIR3.out.phased_vcf,
        panel_file,
    )

    //
    // MODULE: SAMTOOLS_MPILEUP
    //
    // Second, independent line of evidence: a BAM pileup over the panel positions, for
    // every sample. (CLAIR3 also runs with errorStrategy 'ignore', so a failed Clair3 job
    // emits nothing; the pileup keeps such a sample from silently disappearing.)
    SAMTOOLS_MPILEUP(
        ch_bam_bai.combine(ABOTYPERCORE_PANELTOBED.out.bed),
        ch_fasta_fai,
    )

    //
    // MODULE: ABOTYPERCORE_PILEUP2METRICS
    //
    // Compares the two lines of evidence at every panel position (concordance table and
    // status file) and writes the table that is scored: Clair3 is the primary line, the
    // BAM pileup fills positions Clair3 had no evidence for. remainder:true keeps samples
    // with no Clair3 metrics (clair_metrics -> null -> []), which are then BAM-only.
    ch_evidence_input = SAMTOOLS_MPILEUP.out.mpileup
        .join(ABOTYPERCORE_CLAIR2METRICS.out.tsv, by: 0, remainder: true)
        .map { meta, pileup, clair_tsv -> [meta, pileup, clair_tsv ?: []] }

    ABOTYPERCORE_PILEUP2METRICS(
        ch_evidence_input,
        panel_file,
    )

    emit:
    metrics         = ABOTYPERCORE_PILEUP2METRICS.out.tsv
    evidence_status = ABOTYPERCORE_PILEUP2METRICS.out.status
    concordance     = ABOTYPERCORE_PILEUP2METRICS.out.concordance
    haplotypes = ABOTYPERCORE_CLAIR2HAPLOTYPES.out.tsv

    clair3_vcf        = CLAIR3.out.vcf
    clair3_tbi        = CLAIR3.out.tbi
    clair3_phased_vcf = CLAIR3.out.phased_vcf
    clair3_phased_tbi = CLAIR3.out.phased_tbi
    clair3_gvcf       = CLAIR3.out.gvcf
    clair3_gtbi       = CLAIR3.out.gtbi
    panel_bed         = ABOTYPERCORE_PANELTOBED.out.bed
}
