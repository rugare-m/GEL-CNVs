process CANVAS {

    tag "${sample_id}"

    label 'process_canvas'

    publishDir "${params.outdir}/canvas", mode: 'copy'

    input:
    tuple val(sample_id),
          path(bam, stageAs: 'sample.bam'),
          path(bai, stageAs: 'sample.bam.bai')

    path(kmer, stageAs: 'kmer.fa')
    path(genome_folder, stageAs: 'canvas_reference')
    path(filter_bed, stageAs: 'filter.bed')
    path(ballele_vcf, stageAs: 'population.vcf')

    output:
    tuple val(sample_id), path("${sample_id}"), emit: results

    script:
    """
    CANVAS=/opt2/canvas/1.40.0.1613.master/Canvas.sh

    # Verify Canvas installation
    bash "\$CANVAS" --version

    # Determine supported population SNP argument
    bash "\$CANVAS" Somatic-WGS --help > canvas_help.txt 2>&1 || true

    if grep -Fq -- '--population-b-allele-vcf' canvas_help.txt; then
        BAF_FLAG="--population-b-allele-vcf"
    elif grep -Fq -- '--b-allele-vcf' canvas_help.txt; then
        BAF_FLAG="--b-allele-vcf"
    else
        cat canvas_help.txt
        echo "Cannot identify population B-allele VCF option" >&2
        exit 1
    fi

    mkdir -p "${sample_id}"

    bash "\$CANVAS" Somatic-WGS \\
        --bam "${bam}" \\
        --sample-name "${sample_id}" \\
        --reference "${kmer}" \\
        --genome-folder "${genome_folder}" \\
        --filter-bed "${filter_bed}" \\
        "\$BAF_FLAG" "${ballele_vcf}" \\
        --output "${sample_id}" \\
        > "${sample_id}/canvas.stdout.log" \\
        2> "${sample_id}/canvas.stderr.log"

    # Check that a VCF was generated
    if [ -z "\$(find "${sample_id}" -type f \\
        \\( -name '*.vcf' -o -name '*.vcf.gz' \\) -print -quit)" ]; then

        echo "Canvas did not generate a VCF" >&2
        exit 1

    fi
    """
}