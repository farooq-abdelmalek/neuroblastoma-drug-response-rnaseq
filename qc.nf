nextflow.enable.dsl = 2

params.reads = null
params.fastqc_image = null
params.multiqc_image = null

process RAW_FASTQC {
    tag "$reads"
    container params.fastqc_image
    cpus 1
    memory '2 GB'
    maxForks 2
    publishDir "${params.outdir}/fastqc", mode: 'copy', overwrite: true

    input:
    path reads

    output:
    path '*_fastqc.zip', emit: archives
    path '*_fastqc.html', emit: pages

    script:
    """
    fastqc --threads 1 --memory 768 --noextract --outdir . "$reads"
    """
}

process QC_SUMMARY {
    container params.multiqc_image
    cpus 2
    memory '4 GB'
    publishDir "${params.outdir}/multiqc", mode: 'copy', overwrite: true

    input:
    path archives

    output:
    path 'multiqc_report.html'
    path 'multiqc_data'

    script:
    """
    export HOME="\$PWD"
    multiqc --module fastqc --no-ansi --outdir . .
    """
}

workflow {
    if (!params.reads || !params.fastqc_image || !params.multiqc_image) {
        error 'Use bash scripts/qc.sh pilot or batch'
    }
    RAW_FASTQC(channel.fromPath(params.reads, checkIfExists: true))
    QC_SUMMARY(RAW_FASTQC.out.archives.collect())
}
