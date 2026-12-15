# Canvas Somatic-WGS — GEL CloudOS

Use the `cloud` profile with the CloudOS-managed executor. The Docker image is
`skchronicles/genome-seek_cnv:v0.3.0` (no `docker://` prefix for Docker).
No external reference downloads are performed.

## First test (one indexed, coordinate-sorted BAM)

Use paths accessible to the managed execution environment (e.g. authorised
project storage URIs). Replace all placeholder paths and the BAM filename:

```bash
REF=/path/to/persistent/canvas_reference
nextflow run main.nf \
    -profile cloud \
    --bam_dir /path/to/bams \
    --bam_glob 'sample001.bam' \
    --reference "$REF/genome.fa" \
    --reference_fai "$REF/genome.fa.fai" \
    --reference_dict "$REF/genome.dict" \
    --genome_size "$REF/GenomeSize.xml" \
    --filter_bed "$REF/filter13.bed" \
    --ballele_vcf "$REF/population.vcf" \
    --kmer_cache "$REF/kmer_cache" \
    --outdir /path/to/persistent/canvas_results \
    -resume
```

Omit `--bam_glob` to run every `*.bam` in the input directory. Both `sample.bai`
and `sample.bam.bai` are supported. A supplied `--kmer /path/to/kmer.fa` bypasses
k-mer generation; otherwise a size-checked persistent cache is used. Keep the
same reference URI, reference ID, image tag and cache directory across runs.
The cache key is not a sequence checksum. Change `--reference_id` if you replace
the reference in place. Do not run concurrent first-time builds of the same
cache key. Use `-resume` where the Nextflow work directory and task cache persist.

## Tasks

- PREPARE_CANVAS_INPUTS: confirms the installed Somatic-WGS help contains a
  supported population SNP option, checks BED bounds and FASTA/dictionary
  contigs, and creates one shared sites-only, biallelic SNP VCF with strict
  REF validation. For your prefiltered dbSNP catalog, FILTER `.` is accepted and
  relabelled PASS by default; explicitly failed records are removed. Set
  `--accept_unfiltered_catalog false` to retain only original PASS records.
  The input VCF is not modified.
- GENERATE_KMER: waits for preflight, generates a k-mer FASTA once if required,
  checks its contig names and lengths, and publishes a size marker for reuse.
- CANVAS: runs tumour-only Somatic-WGS per BAM, using task-local absolute paths,
  verifies BAM and k-mer contigs against the reference, and checks for the
  final CNV VCF.

Outputs are under `reference_qc/`, `canvas/<sample_id>/`, `pipeline_info/`, and
 the persistent k-mer cache (or `reference/` within the output directory).

## Limitations

The Bash script bodies were syntax-checked after substituting the Groovy
interpolations. Nextflow and Docker are not installed in the review environment,
so the workflow and exact pinned container have not been execution-tested.
The preflight checks files but does not interpret all GenomeSize.xml fields or
establish biological suitability of the BED. Confirm the XML names/lengths and
sequence file references match genome.fa. CloudOS must allow the selected image,
provide enough task disk and memory, and grant read/write access to the relevant
paths. Resource settings are provisional and can be adjusted in config or via
parameters. Canvas performance on ONT/low tumour-fraction cfDNA is not established
by these software checks.
