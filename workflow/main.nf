#!/usr/bin/env nextflow
/*
 * per-sample steps (align/filter, strandedness, REDItools3 discovery, JACUSA2, AEI).
 * Batches may be launched separately; cohort steps are in cohort.nf (reads the published outputs).
 * Run:
 *   nextflow run workflow/main.nf -c workflow/nextflow.config --sheet <samples.tsv> --fastq_root <dir> --outdir <dir> -resume
 * Sample sheet columns: sample_id ... runs (';'-separated SRR accessions) — FASTQs at
 *   <fastq_root>/<run>/<run>_1.fastq.gz / _2.fastq.gz
 */
nextflow.enable.dsl = 2

params.sheet       = null
params.fastq_root  = null
params.outdir      = null
params.cohort      = 'pilot'
params.star_index  = null   // STAR 2.7.11b index of GRCh38 + GENCODE v50 (sjdbOverhang 100)
params.ref_fasta   = null   // GRCh38 primary assembly (GENCODE v50)
params.alu_bed     = null   // genic strand-unique Alu intervals (workflow/reference/build_gene_annotation.py)
params.editing_params  = "${projectDir}/../config/editing_params.json"
params.skip_aei    = false
params.twopass     = 'Basic'   // 'None' = one-pass STAR (sa1-v3, Gate 3; D-023)

process ALIGN {
    tag "$sample"
    label 'local_data'
    cpus 12; memory '56 GB'; time '24h'
    publishDir "${params.outdir}/align", mode: 'copy', pattern: "*.{bam,bai,tab,out,json,txt,log}"
    input:  tuple val(sample), val(r1), val(r2)
    output: tuple val(sample), path("${sample}.bam"), path("${sample}.bam.bai"), emit: bam
            tuple val(sample), path("${sample}.SJ.out.tab"), emit: sj
            tuple val(sample), path("${sample}.ReadsPerGene.out.tab"), emit: rpg
            path "${sample}.{Log.final.out,flagstat.star.txt,flagstat.final.txt,markdup.txt}", emit: qc
            path "${sample}.fastp.*.json", emit: fastp
    script:
    """
    TWOPASS=${params.twopass} align_filter.sh ${sample} ${r1} ${r2} ${params.star_index} ${task.cpus} \$PWD
    """
}

process STRAND {
    tag "$sample"
    cpus 1; memory '2 GB'; time '10m'
    publishDir "${params.outdir}/strand", mode: 'copy'
    input:  tuple val(sample), path(rpg)
    output: path "${sample}.strand.tsv"
    script: "infer_strand.py ${sample} ${rpg} > ${sample}.strand.tsv"
}

process DISCOVER {
    tag "$sample"
    label 'local_data'
    cpus 8; memory '24 GB'; time '24h'
    publishDir "${params.outdir}/discover", mode: 'copy'
    input:  tuple val(sample), path(bam), path(bai)
    output: tuple val(sample), path("${sample}.reditools.txt.gz")
    script: "discover.sh ${sample} \$PWD/${bam} ${task.cpus} \$PWD"
}

process JACUSA {
    tag "$sample"
    label 'local_data'
    cpus 8; memory '28 GB'; time '24h'
    publishDir "${params.outdir}/jacusa", mode: 'copy'
    input:  tuple val(sample), path(bam), path(bai)
    output: tuple val(sample), path("${sample}.jacusa2.out.gz")
    script: "jacusa.sh ${sample} \$PWD/${bam} ${params.ref_fasta} ${task.cpus} \$PWD"
}

process AEI {
    tag "$sample"
    label 'local_data'
    cpus 4; memory '8 GB'; time '24h'
    publishDir "${params.outdir}/aei", mode: 'copy'
    input:  tuple val(sample), path(bam), path(bai)
    output: path "${sample}.aei.tsv"
    script: "aei.sh ${sample} \$PWD/${bam} ${params.alu_bed} ${params.ref_fasta} ${task.cpus} \$PWD"
}




def pub(s, f) { file("${params.outdir}/align/${s}.${f}") }
def missing(s, dir, suffix) { !file("${params.outdir}/${dir}/${s}.${suffix}").exists() }

workflow {
    rows = Channel.fromPath(params.sheet).splitCsv(header: true, sep: '\t')
    reads = rows.map { r ->
        def runs = r.runs.tokenize(';')
        def r1 = runs.collect { "${params.fastq_root}/${it}/${it}_1.fastq.gz" }.join(',')
        def r2 = (r.containsKey('layout') && r.layout == 'SE') ? '-' : runs.collect { "${params.fastq_root}/${it}/${it}_2.fastq.gz" }.join(',')
        tuple(r.sample_id, r1, r2)
    }
    // Reuse a BAM already published by an earlier batch (resumability across launch dirs, D-024):
    // samples whose <outdir>/align/<s>.bam exists skip ALIGN and only run the downstream steps.
    branched = reads.branch {
        done:  pub(it[0], 'bam').exists() && pub(it[0], 'bam.bai').exists() && pub(it[0], 'ReadsPerGene.out.tab').exists()
        fresh: true
    }
    ALIGN(branched.fresh)
    reused_bam = branched.done.map { s, r1, r2 -> tuple(s, pub(s, 'bam'), pub(s, 'bam.bai')) }
    reused_rpg = branched.done.map { s, r1, r2 -> tuple(s, pub(s, 'ReadsPerGene.out.tab')) }
    bams = ALIGN.out.bam.mix(reused_bam)
    STRAND(ALIGN.out.rpg.mix(reused_rpg).filter { missing(it[0], 'strand', 'strand.tsv') })
    DISCOVER(bams.filter { missing(it[0], 'discover', 'reditools.txt.gz') })
    JACUSA(bams.filter { missing(it[0], 'jacusa', 'jacusa2.out.gz') })
    if (!params.skip_aei) AEI(bams.filter { missing(it[0], 'aei', 'aei.tsv') })

    // cohort steps (CANDIDATES → QUANT → MATRIX) live in cohort.nf and read the published outputs
}
