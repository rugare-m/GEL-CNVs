process GENERATE_KMER {
    tag 'Canvas reference generation'
    label 'process_canvas_kmer'

    publishDir "${cache_dir}", mode: 'copy', overwrite: true, failOnError: true

    input:
    path(reference_fasta, stageAs: 'genome.fa')
    path(reference_fai, stageAs: 'genome.fa.fai')
    path(preflight_flag, stageAs: 'canvas.baf.flag')
    val(cache_dir)

    output:
    path('kmer.fa'), emit: kmer
    path('kmer.bytes'), emit: size
    path('flag_kmers.log'), emit: log

    script:
    '''
    set -euo pipefail
    ulimit -c 0
    KMER_TOOL=/opt2/canvas/1.40.0.1613.master/Canvas-1.40.0.1613+master_x64/Tools/FlagUniqueKmers/FlagUniqueKmers
    test -s canvas.baf.flag
    test -r "$KMER_TOOL"

    # The wrapper needs Bash (not /bin/sh).
    /bin/bash "$KMER_TOOL" "$PWD/genome.fa" "$PWD/kmer.partial.fa" \
        2>&1 | tee flag_kmers.log
    test -s kmer.partial.fa

    # Validate contig names and lengths before declaring the cache complete.
    samtools faidx kmer.partial.fa
    diff <(cut -f1,2 genome.fa.fai) <(cut -f1,2 kmer.partial.fa.fai)
    mv kmer.partial.fa kmer.fa
    wc -c < kmer.fa > kmer.bytes
    ls -lh kmer.fa
    '''
}
