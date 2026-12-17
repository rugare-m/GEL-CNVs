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
    tuple val(sample_id), path(bam, stageAs: 'sample.bam'), path(bai, stageAs: 'sample.bam.bai'),
        path(ploidy_vcf, stageAs: 'ploidy.template.vcf')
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
    tuple val(sample_id), path('sample.ploidy.vcf'), emit: ploidy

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

    for f in sample.bam sample.bam.bai kmer.fa genome/genome.fa genome/genome.fa.fai genome/genome.dict genome/GenomeSize.xml filter.bed population.vcf ploidy.template.vcf; do
        test -s "\$f"
    done

    samtools quickcheck -v sample.bam

    # Ensure kmer names/lengths match the reference, including supplied/cache files.
    samtools faidx kmer.fa
    diff <(cut -f1,2 genome/genome.fa.fai) <(cut -f1,2 kmer.fa.fai)

    # Validate primary chromosomes and all shared contig lengths.
    # Extra BAM contigs are allowed only when they contain no mapped or
    # assigned unmapped records. Do not change the BAM or its header.
    samtools idxstats sample.bam > bam.idxstats.tsv
    test -s bam.idxstats.tsv

    awk '
        BEGIN {
            for (i=1; i<=22; i++) primary["chr" i]=1
            primary["chrX"]=1
            primary["chrY"]=1
        }

        NR==FNR {
            len[\$1]=\$2
            next
        }

        NF!=4 {
            print "ERROR: Invalid BAM idxstats record:", \$0 > "/dev/stderr"
            bad=1
            next
        }

        # The "*" row counts unmapped records without a reference contig.
        \$1=="*" {next}

        {seen[\$1]=1}

        # Every shared contig must have the same length.
        (\$1 in len) {
            if (len[\$1]!=\$2) {
                print "ERROR: Contig length mismatch:", \$1, "BAM:", \$2, "FASTA:", len[\$1] > "/dev/stderr"
                bad=1
            }
            next
        }

        # Never ignore a missing primary chromosome.
        (\$1 in primary) {
            print "ERROR: Missing primary chromosome in FASTA:", \$1 > "/dev/stderr"
            bad=1
            next
        }

        # Only completely empty additional contigs are tolerated.
        \$3==0 && \$4==0 {
            empty_contigs++
            next
        }

        {
            print "ERROR: Unsupported contig:", \$1, "Mapped:", \$3, "Unmapped:", \$4 > "/dev/stderr"
            bad=1
        }

        END {
            for (c in primary) {
                if (!(c in seen) || !(c in len)) {
                    print "ERROR: Missing primary chromosome:", c > "/dev/stderr"
                    bad=1
                }
            }
            print "Additional empty contigs:", empty_contigs+0
            if (bad) exit 1
            print "BAM/reference compatibility check passed"
        }
    ' genome/genome.fa.fai bam.idxstats.tsv

    # The documented GRCh38 Canvas ploidy templates use POS=0 for
    # intervals beginning at the chromosome start. Do not run them through
    # bcftools norm, which expects standard VCF coordinates.
    # Validate both chromosome lengths, one sample, CN and END, and set the
    # sample column to the same ID passed to Canvas with -n.
    awk -v sample='${sample_id}' '
        BEGIN {FS=OFS="\\t"}
        NR==FNR {len[\$1]=\$2; next}
        /^##/ {print; next}
        /^#CHROM\\t/ {
            if (NF!=10 || \$9!="FORMAT" || header++) {
                print "ERROR: Expected one sample in ploidy VCF" > "/dev/stderr"
                bad=1
            }
            \$10=sample
            print
            next
        }
        /^#/ || NF==0 {next}
        {
            stop=-1
            ninfo=split(\$8, info, ";")
            for(i=1;i<=ninfo;i++) {
                if(info[i]~/^END=[0-9]+\$/) stop=substr(info[i],5)+0
            }
            if (!header || NF!=10 || !(\$1 in len) ||
                \$1 !~ /^chr[XY]\$/ || \$2 !~ /^[0-9]+\$/ ||
                stop<=\$2 || stop>len[\$1] || \$9!="CN" ||
                \$10 !~ /^[012]\$/ || \$7!="PASS") {
                print "ERROR: Invalid reference ploidy record:", \$0 > "/dev/stderr"
                bad=1
                next
            }
            if ((\$1 in last_end) && \$2<last_end[\$1]) {
                print "ERROR: Unsorted/overlapping ploidy intervals:", \$0 > "/dev/stderr"
                bad=1
            }
            last_end[\$1]=stop
            print
            records++
        }
        END {
            if (len["chrX"]!=156040895 || len["chrY"]!=57227415) {
                print "ERROR: Ploidy templates require GRCh38 chrX/chrY lengths" > "/dev/stderr"
                bad=1
            }
            if (bad || header!=1 || !records) exit 1
        }
    ' genome/genome.fa.fai ploidy.template.vcf > sample.ploidy.vcf
    test -s sample.ploidy.vcf

    mkdir -p canvas_output
    /bin/bash "\$CANVAS" Germline-WGS \\
        -b "\$PWD/sample.bam" \\
        -n '${sample_id}' \\
        -r "\$PWD/kmer.fa" \\
        -g "\$PWD/genome" \\
        -f "\$PWD/filter.bed" \\
        --ploidy-vcf="\$PWD/sample.ploidy.vcf" \\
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
