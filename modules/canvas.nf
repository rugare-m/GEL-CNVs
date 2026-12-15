// One preflight task per run (shared by all BAMs).
process PREPARE_CANVAS_INPUTS {
    tag 'Canvas input validation'
    label 'process_canvas_preflight'

    publishDir "${params.outdir}/reference_qc", mode: 'copy', overwrite: true

    input:
    path(reference_fasta, stageAs: 'genome.fa')
    path(reference_fai, stageAs: 'genome.fa.fai')
    path(reference_dict, stageAs: 'genome.dict')
    path(genome_size, stageAs: 'GenomeSize.xml')
    path(filter_bed, stageAs: 'filter.bed')
    path(ballele_vcf, stageAs: 'population.input')
    val(accept_unfiltered)

    output:
    path('population.ready.vcf'), emit: vcf
    path('canvas.baf.flag'), emit: flag
    path('canvas.help.txt'), emit: help
    path('population.validation.log'), emit: validation
    path('population.counts.tsv'), emit: counts

    script:
    """
    set -euo pipefail
    CANVAS=/opt2/canvas/1.40.0.1613.master/Canvas.sh
    KMER_TOOL=/opt2/canvas/1.40.0.1613.master/Canvas-1.40.0.1613+master_x64/Tools/FlagUniqueKmers/FlagUniqueKmers
    test -r "\$CANVAS"
    test -r "\$KMER_TOOL"
    command -v bcftools
    command -v samtools

    # Some releases return a non-zero code for --help.
    /bin/bash "\$CANVAS" Somatic-WGS --help > canvas.help.txt 2>&1 || true
    cat canvas.help.txt
    if grep -Eq -- '(^|[[:space:],])--population-b-allele-vcf([=[:space:],]|\$)' canvas.help.txt; then
        echo --population-b-allele-vcf > canvas.baf.flag
    elif grep -Eq -- '(^|[[:space:],])--b-allele-vcf([=[:space:],]|\$)' canvas.help.txt; then
        echo --b-allele-vcf > canvas.baf.flag
    else
        echo 'ERROR: No supported population SNP option found in Somatic-WGS help' >&2
        exit 1
    fi
    for flag in --bam --reference --genome-folder --filter-bed --output; do
        if ! grep -Fq -- "\$flag" canvas.help.txt; then
            echo "ERROR: Expected option \$flag missing from Canvas help" >&2
            exit 1
        fi
    done
    for f in genome.fa genome.fa.fai genome.dict GenomeSize.xml filter.bed population.input; do
        test -s "\$f"
    done

    # Check BED coordinates against the supplied FASTA index.
    awk 'BEGIN {FS="\\t"}
        NR==FNR {len[\$1]=\$2; next}
        /^#/ || /^track([[:space:]]|\$)/ || /^browser([[:space:]]|\$)/ || NF==0 {next}
        NF<3 || !(\$1 in len) || \$2 !~ /^[0-9]+\$/ || \$3 !~ /^[0-9]+\$/ || \$2>=\$3 || \$3>len[\$1] {
            print "Invalid BED interval: " \$0 > "/dev/stderr"; bad=1; next
        }
        {n++}
        END {if (bad || !n) exit 1}
    ' genome.fa.fai filter.bed

    # Validate sequence dictionary names/lengths against the FAI.
    awk 'BEGIN {FS=OFS="\\t"}
        /^@SQ\\t/ {
            sn=""; ln="";
            for(i=2;i<=NF;i++) {
                if(\$i ~ /^SN:/) sn=substr(\$i,4);
                if(\$i ~ /^LN:/) ln=substr(\$i,4);
            }
            if(sn!="" && ln!="") print sn,ln;
        }
    ' genome.dict | sort > dict.contigs.tsv
    cut -f1,2 genome.fa.fai | sort > fasta.contigs.tsv
    diff fasta.contigs.tsv dict.contigs.tsv

    # Accept PASS and, optionally, unfiltered catalog SNPs (FILTER=.).
    # Existing non-PASS failure filters are never overridden.
    if [ '${accept_unfiltered}' = 'true' ]; then
        FILTERS='PASS,.'
    elif [ '${accept_unfiltered}' = 'false' ]; then
        FILTERS='PASS'
    else
        echo 'accept_unfiltered_catalog must be true or false' >&2
        exit 1
    fi

    # bcftools detects gzip/VCF content without a filename extension.
    # Remove genotypes, retain biallelic SNPs, and strictly check REF alleles.
    bcftools view -G -m2 -M2 -v snps -f "\$FILTERS" -Ou population.input | \\
    bcftools norm -f genome.fa -c e -Ov 2> population.validation.log | \\
    awk 'BEGIN {FS=OFS="\\t"}
        /^#/ {print; next}
        {if (\$7==".") {\$7="PASS"; relabel++}; print; n++}
        END {
            print "metric\\tcount" > "population.counts.tsv";
            print "retained_snps",n+0 >> "population.counts.tsv";
            print "unfiltered_relabelled_pass",relabel+0 >> "population.counts.tsv";
            if (!n) exit 1;
        }
    ' > population.partial.vcf
    test -s population.partial.vcf
    mv population.partial.vcf population.ready.vcf
    cat population.counts.tsv
    """
}

process CANVAS {
    tag "${sample_id}"
    label 'process_canvas'

    publishDir "${params.outdir}/canvas/${sample_id}", mode: 'copy', overwrite: true, failOnError: true,
        saveAs: { name -> name.startsWith('canvas_output/') ? name.substring(14) : name }

    input:
    tuple val(sample_id), path(bam, stageAs: 'sample.bam'), path(bai, stageAs: 'sample.bam.bai')
    path(kmer, stageAs: 'kmer.fa')
    path(reference_fasta, stageAs: 'genome/genome.fa')
    path(reference_fai, stageAs: 'genome/genome.fa.fai')
    path(reference_dict, stageAs: 'genome/genome.dict')
    path(genome_size, stageAs: 'genome/GenomeSize.xml')
    path(filter_bed, stageAs: 'filter.bed')
    path(ballele_vcf, stageAs: 'population.vcf')
    path(baf_flag, stageAs: 'canvas.baf.flag')

    output:
    tuple val(sample_id), path('canvas_output/*'), emit: results
    tuple val(sample_id), path('canvas.log'), emit: log

    script:
    """
    set -euo pipefail
    ulimit -c 0
    CANVAS=/opt2/canvas/1.40.0.1613.master/Canvas.sh
    BAF_FLAG=\$(cat canvas.baf.flag)
    case "\$BAF_FLAG" in
        --population-b-allele-vcf|--b-allele-vcf) ;;
        *) echo 'ERROR: Unsupported B-allele flag' >&2; exit 1 ;;
    esac

    for f in sample.bam sample.bam.bai kmer.fa genome/genome.fa genome/genome.fa.fai genome/genome.dict genome/GenomeSize.xml filter.bed population.vcf; do
        test -s "\$f"
    done

    samtools quickcheck -v sample.bam

    # Ensure kmer names/lengths match the reference, including supplied/cache files.
    samtools faidx kmer.fa
    diff <(cut -f1,2 genome/genome.fa.fai) <(cut -f1,2 kmer.fa.fai)

    # Verify all BAM @SQ entries exist with the same length in the FASTA.
    samtools view -H sample.bam | awk 'BEGIN {FS=OFS="\\t"}
        /^@SQ\\t/ {
            sn=""; ln="";
            for(i=2;i<=NF;i++) {
                if(\$i ~ /^SN:/) sn=substr(\$i,4);
                if(\$i ~ /^LN:/) ln=substr(\$i,4);
            }
            if(sn!="" && ln!="") print sn,ln;
        }
    ' > bam.contigs.tsv
    test -s bam.contigs.tsv
    awk 'NR==FNR {len[\$1]=\$2; next}
        !(\$1 in len) || len[\$1]!=\$2 {
            print "BAM/reference mismatch: " \$0 > "/dev/stderr"; bad=1
        }
        END {exit (bad ? 1 : 0)}' genome/genome.fa.fai bam.contigs.tsv

    mkdir -p canvas_output
    /bin/bash "\$CANVAS" Somatic-WGS \\
        -b "\$PWD/sample.bam" \\
        -n '${sample_id}' \\
        -r "\$PWD/kmer.fa" \\
        -g "\$PWD/genome" \\
        -f "\$PWD/filter.bed" \\
        "\$BAF_FLAG=\$PWD/population.vcf" \\
        -o "\$PWD/canvas_output" \\
        2>&1 | tee canvas.log

    if [ -s canvas_output/CNV.vcf.gz ]; then
        bcftools view -h canvas_output/CNV.vcf.gz > /dev/null
    elif [ -s canvas_output/CNV.vcf ]; then
        bcftools view -h canvas_output/CNV.vcf > /dev/null
    else
        echo 'ERROR: Canvas final CNV VCF not found' >&2
        exit 1
    fi
    """
}
