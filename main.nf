nextflow.enable.dsl = 2

include { FILTER_BAM_FOR_CANVAS } from './modules/filter_bam.nf'
include { GENERATE_KMER } from './modules/generate_kmer.nf'
include { PREPARE_CANVAS_INPUTS; CANVAS } from './modules/canvas.nf'

workflow {
    def required = [
        'bam_dir', 'reference', 'reference_fai', 'reference_dict',
        'genome_size', 'filter_bed', 'ballele_vcf'
    ]
    required.each { p ->
        if (!params[p]) error "Missing required parameter: --${p}"
    }

    def allow_unfiltered = params.accept_unfiltered_catalog.toString()
    if (!(allow_unfiltered in ['true', 'false'])) {
        error 'accept_unfiltered_catalog must be true or false'
    }

    reference      = file(params.reference, checkIfExists: true)
    reference_fai  = file(params.reference_fai, checkIfExists: true)
    reference_dict = file(params.reference_dict, checkIfExists: true)
    genome_size    = file(params.genome_size, checkIfExists: true)
    filter_bed     = file(params.filter_bed, checkIfExists: true)
    ballele_vcf    = file(params.ballele_vcf, checkIfExists: true)

    // One explicit template for a homogeneous cohort, or a TSV mapping
    // sample IDs (= BAM basenames) to their expected XX/XY karyotype.
    def shared_ploidy = null
    def ploidy_by_sample = [:]
    def ploidy_templates = [:]
    if (params.ploidy_vcf) {
        if (params.ploidy_samplesheet || params.ploidy_xx || params.ploidy_xy) {
            error 'Use --ploidy_vcf alone, or use --ploidy_samplesheet with --ploidy_xx and --ploidy_xy'
        }
        shared_ploidy = file(params.ploidy_vcf, checkIfExists: true)
    } else {
        if (!params.ploidy_samplesheet || !params.ploidy_xx || !params.ploidy_xy) {
            error 'Supply --ploidy_vcf or all of --ploidy_samplesheet, --ploidy_xx, --ploidy_xy'
        }
        ploidy_templates = [
            XX: file(params.ploidy_xx, checkIfExists: true),
            XY: file(params.ploidy_xy, checkIfExists: true)
        ]
        def lines = file(params.ploidy_samplesheet, checkIfExists: true).text.readLines()
        if (!lines || lines[0] != 'sample_id\tkaryotype') {
            error 'Ploidy samplesheet must be a TSV with header: sample_id<TAB>karyotype'
        }
        lines.drop(1).each { line ->
            if (line.trim()) {
                def fields = line.split('\t', -1)
                if (fields.size() != 2) error "Invalid ploidy samplesheet row: ${line}"
                def id = fields[0].trim()
                def karyotype = fields[1].trim().toUpperCase()
                if (!(id ==~ /[A-Za-z0-9][A-Za-z0-9_.-]*/) || !(karyotype in ['XX', 'XY'])) {
                    error "Invalid sample ID or karyotype in ploidy samplesheet: ${line}"
                }
                if (ploidy_by_sample.containsKey(id)) error "Duplicate ploidy samplesheet ID: ${id}"
                ploidy_by_sample[id] = ploidy_templates[karyotype]
            }
        }
        if (!ploidy_by_sample) error 'Ploidy samplesheet has no samples'
    }

    // Shared inputs are value channels, not queues.
    reference_ch      = Channel.value(reference)
    reference_fai_ch  = Channel.value(reference_fai)
    reference_dict_ch = Channel.value(reference_dict)
    genome_size_ch    = Channel.value(genome_size)
    filter_bed_ch     = Channel.value(filter_bed)
    ballele_vcf_ch    = Channel.value(ballele_vcf)

    // BAMs must be coordinate-sorted and indexed. Non-recursive discovery.
    bam_ch = Channel.fromPath(
        "${params.bam_dir}/${params.bam_glob}",
        checkIfExists: true, type: 'file'
    ).map { bam ->
        if (!bam.name.endsWith('.bam')) error "Not a BAM: ${bam}"
        def sample_id = bam.baseName
        if (!(sample_id ==~ /[A-Za-z0-9][A-Za-z0-9_.-]*/)) {
            error "Unsupported sample ID: ${sample_id}"
        }
        if (!shared_ploidy && !ploidy_by_sample.containsKey(sample_id)) {
            error "No ploidy supplied for sample: ${sample_id}"
        }
        def bai = bam.resolveSibling("${bam.name}.bai")
        if (!bai.exists()) bai = bam.resolveSibling("${sample_id}.bai")
        if (!bai.exists()) error "Missing BAM index: ${bam}"
        tuple(sample_id, bam, bai)
    }

    // Filter real BAMs before Canvas; keep the original BAMs unchanged.
    def filter_bams = params.filter_bams.toString()
    if (!(filter_bams in ['true', 'false'])) error 'filter_bams must be true or false'
    if (filter_bams == 'true') {
        FILTER_BAM_FOR_CANVAS(bam_ch, reference_fai_ch, reference_dict_ch)
        canvas_bam_ch = FILTER_BAM_FOR_CANVAS.out.bams
    } else {
        log.info 'BAM filtering disabled; using the original BAMs.'
        canvas_bam_ch = bam_ch
    }

    // Attach the selected VCF *after* optional per-BAM filtering. Keep all
    // sample-specific inputs in one tuple (never zip independent queues).
    canvas_inputs_ch = canvas_bam_ch.map { sample_id, bam, bai ->
        tuple(sample_id, bam, bai, shared_ploidy ?: ploidy_by_sample[sample_id])
    }

    // Persistent cache in addition to Nextflow -resume.
    // Reference ID must change if the FASTA is replaced in place.
    cache_root = params.kmer_cache ?: "${params.outdir}/reference"
    reference_identity = [
        reference.toUri().toString(), reference.size(),
        params.canvas_container, params.reference_id
    ].join('|')
    reference_key = java.security.MessageDigest.getInstance('SHA-256')
        .digest(reference_identity.getBytes('UTF-8')).encodeHex().toString().take(16)
    cache_dir = "${cache_root}/${reference_key}"
    cached_kmer = file("${cache_dir}/kmer.fa")
    cached_size = file("${cache_dir}/kmer.bytes")

    log.info """
    CANVAS Somatic-WGS
    BAM directory : ${params.bam_dir}
    BAM glob      : ${params.bam_glob}
    Reference     : ${reference}
    FAI           : ${reference_fai}
    Dictionary    : ${reference_dict}
    Genome XML    : ${genome_size}
    Filter BED    : ${filter_bed}
    SNP VCF       : ${ballele_vcf}
    Kmer cache    : ${cache_dir}
    Container     : ${params.canvas_container}
    Results       : ${params.outdir}
    """.stripIndent()

    // Fail on incompatible CLI / inputs before expensive k-mer generation.
    PREPARE_CANVAS_INPUTS(
        reference_ch, reference_fai_ch, reference_dict_ch,
        genome_size_ch, filter_bed_ch, ballele_vcf_ch,
        Channel.value(allow_unfiltered)
    )

    if (params.kmer) {
        log.info "Using supplied kmer: ${params.kmer}"
        kmer_ch = Channel.value(file(params.kmer, checkIfExists: true))
    } else if (cached_kmer.exists() && cached_size.exists() &&
               cached_kmer.size() > 0 &&
               cached_kmer.size().toString() == cached_size.text.trim()) {
        log.info "Reusing completed kmer: ${cached_kmer}"
        kmer_ch = Channel.value(cached_kmer)
    } else {
        log.info 'No complete kmer cache found; generating once.'
        GENERATE_KMER(
            reference_ch, reference_fai_ch,
            PREPARE_CANVAS_INPUTS.out.flag,
            Channel.value(cache_dir)
        )
        kmer_ch = GENERATE_KMER.out.kmer
    }

    CANVAS(
        canvas_inputs_ch, kmer_ch, reference_ch, reference_fai_ch,
        reference_dict_ch, genome_size_ch, filter_bed_ch,
        PREPARE_CANVAS_INPUTS.out.vcf, PREPARE_CANVAS_INPUTS.out.flag
    )
}