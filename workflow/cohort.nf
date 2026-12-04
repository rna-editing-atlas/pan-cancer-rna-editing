#!/usr/bin/env nextflow
/*
 * cohort steps over published per-sample outputs of main.nf:
 *   CANDIDATES (union + filters + QC spectrum) → QUANT (every sample at union HC A>G sites) → MATRIX
 * Run:
 *   nextflow run workflow/cohort.nf -c workflow/nextflow.config --samples <ids.txt> --sa1_dir <published outdir> --outdir <dir> -resume
 */
nextflow.enable.dsl = 2
params.samples    = null     // one sample_id per line
params.sa1_dir    = null     // main.nf --outdir
params.outdir     = null
params.editing_params = "${projectDir}/../config/editing_params.json"
params.ref_fasta  = null   // GRCh38 primary assembly (GENCODE v50)

process CANDIDATES {
    label 'local_data'
    cpus 4; memory '160 GB'; time '72h'
    publishDir "${params.outdir}/candidates", mode: 'copy'
    input:  path(sheet)
    output: path "hc_ag_sites.bed", emit: bed
            path "*.{tsv,tsv.gz,json}", emit: tables
    script: "candidates.py --params ${params.editing_params} --samples ${sheet} --out \$PWD"
}

process QUANT {
    tag "$sample"
    label 'local_data'
    cpus 4; memory '8 GB'; time '6h'
    publishDir "${params.outdir}/quant", mode: 'copy'
    input:  tuple val(sample), val(bam), path(bed)
    output: tuple val(sample), path("${sample}.quant.txt.gz")
    script: "quantify_mpileup.sh ${sample} ${bam} \$PWD/${bed} ${params.ref_fasta} ${task.cpus} \$PWD"   // D-026
}

process MATRIX {
    label 'local_data'
    cpus 2; memory '64 GB'; time '6h'
    publishDir "${params.outdir}/matrix", mode: 'copy'
    input:  path(qsheet)
            path(bed)
            path(files)
    output: path "*"
    script: "build_matrix.py --params ${params.editing_params} --sites ${bed} --quant ${qsheet} --out \$PWD"
}

workflow {
    ids = Channel.fromPath(params.samples).splitText().map { it.trim() }.filter { it }
    d = params.sa1_dir
    sheet = ids.map { s -> "${s}\t${d}/discover/${s}.reditools.txt.gz\t${d}/align/${s}.SJ.out.tab\t${d}/jacusa/${s}.jacusa2.out.gz" }
               .collectFile(name: 'cand_samples.tsv', seed: "sample\tdiscovery\tsj\tjacusa", newLine: true, sort: true)
    CANDIDATES(sheet)
    QUANT(ids.map { s -> tuple(s, "${d}/align/${s}.bam") }.combine(CANDIDATES.out.bed))
    qsheet = QUANT.out.map { s, q -> "${s}\t${q.name}" }
                  .collectFile(name: 'quant_samples.tsv', seed: "sample\tquant", newLine: true, sort: true)
    MATRIX(qsheet, CANDIDATES.out.bed, QUANT.out.map { it[1] }.collect())
}
