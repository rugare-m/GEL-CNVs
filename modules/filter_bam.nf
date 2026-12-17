// Prepare a Canvas-specific derivative of each coordinate-sorted BAM.
// Never reheader a binary BAM after deleting @SQ lines: its numeric
// reference IDs must be remapped by decoding and re-encoding records.
process FILTER_BAM_FOR_CANVAS {
    tag "${sample_id}"
    label 'process_filter_bam'

    publishDir "${params.outdir}/bam_qc/${sample_id}",
        mode: 'copy', overwrite: true, failOnError: true, pattern: '*.tsv'

    publishDir "${params.outdir}/filtered_bams/${sample_id}",
        mode: 'copy', overwrite: true, failOnError: true,
        pattern: 'filtered.bam*', enabled: params.save_filtered_bams.toString() == 'true'

    input:
    tuple val(sample_id),
          path(bam, stageAs: 'input.bam'),
          path(bai, stageAs: 'input.bam.bai')
    path(reference_fai, stageAs: 'reference.fai')
    path(reference_dict, stageAs: 'reference.dict')

    output:
    tuple val(sample_id), path('filtered.bam'), path('filtered.bam.bai'), emit: bams
    tuple val(sample_id), path('bam_filter.tsv'), path('contig_compatibility.tsv'),
          path('compatible_contigs.tsv'), emit: qc

    script:
    def threads = Math.max(0, task.cpus.toInteger() - 3)
    """
    set -euo pipefail
    ulimit -c 0
    export LC_ALL=C

    samtools --version
    test -s input.bam.bai
    test -s reference.fai
    test -s reference.dict
    samtools quickcheck -v input.bam
    samtools view -H input.bam > input.header.sam

    # Establish compatible contigs from the actual reference, not from
    # naming conventions. Never discard a length or checksum mismatch
    # silently. All 24 primary human chromosomes must be present.
    awk -v qc=contig_compatibility.tsv '
        BEGIN {
            FS=OFS="\\t"
            for (i=1; i<=22; i++) primary["chr" i]=1
            primary["chrX"]=1
            primary["chrY"]=1
            print "contig","bam_length","fasta_length","status","md5_check" > qc
        }

        FILENAME==ARGV[1] {
            if (NF<2 || \$1 in len || \$2 !~ /^[0-9]+\$/ || \$2<=0) {
                print "ERROR: Malformed or duplicate FASTA index entry:", \$0 > "/dev/stderr"
                bad=1
            }
            len[\$1]=\$2
            next
        }

        FILENAME==ARGV[2] {
            if (\$1!="@SQ") next
            sn=ln=m5=""
            for (i=2; i<=NF; i++) {
                if (\$i~/^SN:/) sn=substr(\$i,4)
                if (\$i~/^LN:/) ln=substr(\$i,4)
                if (\$i~/^M5:/) m5=tolower(substr(\$i,4))
            }
            if (sn=="" || ln !~ /^[0-9]+\$/ || !(sn in len) || len[sn]!=ln || sn in dictseen) {
                print "ERROR: Reference dictionary/FAI mismatch:", \$0 > "/dev/stderr"
                bad=1
            }
            dictseen[sn]=1
            md5[sn]=m5
            next
        }

        \$1=="@SQ" {
            sn=ln=m5=""
            for (i=2; i<=NF; i++) {
                if (\$i~/^SN:/) sn=substr(\$i,4)
                if (\$i~/^LN:/) ln=substr(\$i,4)
                if (\$i~/^M5:/) m5=tolower(substr(\$i,4))
            }
            if (sn=="" || ln !~ /^[0-9]+\$/ || ln<=0 || sn in bamseen) {
                print "ERROR: Invalid BAM sequence dictionary entry:", \$0 > "/dev/stderr"
                bad=1
                next
            }
            bamseen[sn]=1

            if (!(sn in len)) {
                print sn,ln,"NA","EXCLUDED_NOT_IN_REFERENCE","NA" > qc
                if (sn in primary) {
                    print "ERROR: Primary chromosome absent from FASTA:", sn > "/dev/stderr"
                    bad=1
                }
                next
            }

            if (len[sn]!=ln) {
                print sn,ln,len[sn],"ERROR_LENGTH_MISMATCH","NA" > qc
                print "ERROR: BAM/FASTA contig length mismatch:", sn,ln,len[sn] > "/dev/stderr"
                bad=1
                next
            }

            check="NOT_AVAILABLE"
            if (m5!="" && md5[sn]!="") {
                if (m5!=md5[sn]) {
                    print sn,ln,len[sn],"ERROR_MD5_MISMATCH","MISMATCH" > qc
                    print "ERROR: BAM/reference sequence MD5 mismatch:", sn > "/dev/stderr"
                    bad=1
                    next
                }
                check="MATCH"
            }

            print sn,ln,len[sn],"RETAINED",check > qc
            # Keep original BAM contig order in the header and record stream.
            print sn,ln
            kept++
        }

        END {
            for (c in len) {
                if (!(c in dictseen)) {
                    print "ERROR: FASTA contig absent from reference dictionary:", c > "/dev/stderr"
                    bad=1
                }
            }
            for (c in primary) {
                if (!(c in len) || !(c in bamseen)) {
                    print "ERROR: Missing primary chromosome:", c > "/dev/stderr"
                    bad=1
                }
            }
            if (bad || !kept) exit 1
        }
    ' reference.fai reference.dict input.header.sam > compatible_contigs.tsv

    test -s compatible_contigs.tsv

    # Stream SAM through a contig-aware filter, then encode into a new BAM.
    # No intermediate SAM file and no binary reheader operation.
    # Unmapped records are not needed for Canvas coverage or BAF.
    # A mapped record whose explicit RNEXT is excluded is discarded as
    # well rather than altering mate flags or fabricating mate coordinates.
    samtools view -h input.bam | \\
    awk -v qc=bam_filter.tsv '
        BEGIN {FS=OFS="\\t"}
        FILENAME==ARGV[1] {
            allowed[\$1]=1
            next
        }

        \$1=="@SQ" {
            sn=""
            for (i=2; i<=NF; i++) {
                if (\$i~/^SN:/) sn=substr(\$i,4)
            }
            if (sn in allowed) print
            next
        }

        /^@/ {print; next}

        {
            total++
            if (NF<11 || \$2 !~ /^[0-9]+\$/) {
                print "ERROR: Malformed alignment record at line", FNR > "/dev/stderr"
                bad=1
                next
            }

            # Bit 0x4 denotes an unmapped read (POSIX awk bit test).
            if (int(\$2/4)%2) {
                unmapped++
                next
            }

            mapped++
            if (!(\$3 in allowed)) {
                bad_rname++
                next
            }

            if (\$7!="=" && \$7!="*" && !(\$7 in allowed)) {
                bad_mate++
                next
            }

            # Preserve flags, positions, sequence, qualities and tags.
            # Remove unsupported reference names from SA/XA alternate
            # alignment lists; remove CC/CP together if CC is excluded.
            out=\$1
            for (i=2; i<=11; i++) out=out OFS \$i

            bad_cc=0
            for (i=12; i<=NF; i++) {
                if (\$i~/^CC:Z:/) {
                    c=substr(\$i,6)
                    if (c!="=" && c!="*" && !(c in allowed)) bad_cc=1
                }
            }

            for (i=12; i<=NF; i++) {
                tag=\$i
                if (tag~/^(SA|XA):Z:/) {
                    n=split(substr(tag,6), entries, ";")
                    value=""
                    for (j=1; j<=n; j++) {
                        if (entries[j]=="") continue
                        split(entries[j], fields, ",")
                        if (fields[1] in allowed) value=value entries[j] ";"
                        else removed_hit_tags++
                    }
                    if (value!="") out=out OFS substr(tag,1,5) value
                } else if (bad_cc && tag~/^(CC|CP):/) {
                    removed_cc_cp++
                } else {
                    out=out OFS tag
                }
            }

            print out
            retained++
        }

        END {
            print "metric","count" > qc
            print "input_alignment_records",total+0 >> qc
            print "input_mapped_records",mapped+0 >> qc
            printf "retained_mapped_records\\t%.0f\\n",retained+0 >> qc
            print "dropped_unmapped_records",unmapped+0 >> qc
            print "dropped_unsupported_rname",bad_rname+0 >> qc
            print "dropped_unsupported_mate",bad_mate+0 >> qc
            print "removed_SA_XA_entries",removed_hit_tags+0 >> qc
            print "removed_CC_CP_tags",removed_cc_cp+0 >> qc
            if (mapped) print "retention_percent_of_mapped",100*retained/mapped >> qc
            if (bad || !retained) {
                print "ERROR: BAM filtering failed or no mapped alignments retained" > "/dev/stderr"
                exit 1
            }
        }
    ' compatible_contigs.tsv - | \\
    samtools view -b -@ ${threads} -o filtered.partial.bam -

    # Filtering retains the original coordinate order and only removes
    # contigs; therefore no sort is needed for a coordinate-sorted input.
    # Index creation will fail if that order is invalid.
    samtools quickcheck -v filtered.partial.bam
    mv filtered.partial.bam filtered.bam
    samtools index -@ ${threads} filtered.bam
    test -s filtered.bam.bai
    samtools idxstats filtered.bam > filtered.idxstats.tsv

    # Verify the new BAM dictionary, and cross-check retained records
    # against the new index before handing the BAM to Canvas.
    awk '
        BEGIN {FS="\\t"}
        NR==FNR {len[\$1]=\$2; next}
        \$1=="*" {if (\$3!=0 || \$4!=0) bad=1; next}
        {
            if (!(\$1 in len) || len[\$1]!=\$2 || \$4!=0) bad=1
            seen[\$1]=1
        }
        END {
            for (c in len) if (!(c in seen)) bad=1
            if (bad) {
                print "ERROR: Filtered BAM dictionary or record counts invalid" > "/dev/stderr"
                exit 1
            }
        }
    ' compatible_contigs.tsv filtered.idxstats.tsv

    expected=\$(awk '\$1=="retained_mapped_records" {print \$2}' bam_filter.tsv)
    observed=\$(awk '\$1!="*" {n+=\$3} END {printf "%.0f",n}' filtered.idxstats.tsv)
    if [ "\$expected" != "\$observed" ]; then
        echo "ERROR: Retained alignment record count does not match BAM index: \$expected vs \$observed" >&2
        exit 1
    fi

    cat bam_filter.tsv
    """
}
