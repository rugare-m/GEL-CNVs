nextflow.enable.dsl = 2

include { CANVAS } from './modules/canvas.nf'

workflow {

    // ==========================================
    // Validate parameters
    // ==========================================

    required_params = [
        'bam_dir',
        'kmer',
        'genome_folder',
        'filter_bed',
        'ballele_vcf'
    ]

    required_params.each { p ->
        if (!params[p]) {
            error "Missing required parameter: --${p}"
        }
    }

    log.info """
    ==========================================
    CANVAS SOMATIC CNV PIPELINE
    ==========================================
    BAM directory : ${params.bam_dir}
    Kmer FASTA    : ${params.kmer}
    Genome folder : ${params.genome_folder}
    Filter BED    : ${params.filter_bed}
    B-allele VCF  : ${params.ballele_vcf}
    Output        : ${params.outdir}
    ==========================================
    """.stripIndent()

    // ==========================================
    // Discover BAM files and indexes
    // ==========================================

    bam_ch = Channel
        .fromPath(
            "${params.bam_dir}/*.bam",
            checkIfExists: true,
            type: 'file'
        )
        .map { bam ->

            def sample_id = bam.baseName

            def bai = bam.resolveSibling(
                "${bam.name}.bai"
            )

            // Alternative index naming convention
            if (!bai.exists()) {
                bai = bam.resolveSibling(
                    "${sample_id}.bai"
                )
            }

            if (!bai.exists()) {
                error "BAM index missing for ${bam}"
            }

            tuple(sample_id, bam, bai)
        }

    // ==========================================
    // Shared reference files
    // ==========================================

    genome_dir = file(
        params.genome_folder,
        checkIfExists: true
    )

    if (!genome_dir.resolve('GenomeSize.xml').exists()) {
        error "GenomeSize.xml missing from ${genome_dir}"
    }

    if (!genome_dir.resolve('genome.fa').exists()) {
        error "genome.fa missing from ${genome_dir}"
    }

    if (!params.ballele_vcf.toString().endsWith('.vcf')) {
        error "Please provide an uncompressed population SNP VCF"
    }

    kmer_ch = Channel.value(
        file(params.kmer, checkIfExists: true)
    )

    genome_ch = Channel.value(genome_dir)

    filter_ch = Channel.value(
        file(params.filter_bed, checkIfExists: true)
    )

    ballele_ch = Channel.value(
        file(params.ballele_vcf, checkIfExists: true)
    )

    // ==========================================
    // Run Canvas
    // ==========================================

    CANVAS(
        bam_ch,
        kmer_ch,
        genome_ch,
        filter_ch,
        ballele_ch
    )
}