nextflow.enable.dsl = 2
params.de_image = null
params.source_qc = null
params.receipt = null

process OMIT {
    tag "$run"
    cpus 4
    memory '8 GB'
    time '20m'
    maxForks 1
    container params.de_image
    containerOptions '--network none --pull=never --cpus=4 --memory=8g --memory-swap=8g'
    stageInMode 'copy'
    publishDir params.outdir, mode: 'copy', overwrite: false, failOnError: true

    input:
    val run
    val receipt
    path code
    path fitCode
    path qcCode
    path samples
    path dataset

    output:
    path "${run}"

    script:
    """
    export HOME=/tmp LC_ALL=C TZ=UTC OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
    set -o pipefail
    Rscript --vanilla omission.R ${run} 2>&1 | tee analysis.log
    mv analysis.log ${run}/
    cat /sys/fs/cgroup/memory.peak > ${run}/peak.txt
    """
}

workflow {
    if (!params.receipt || !params.source_qc || !params.de_image) {
        error 'Use bash scripts/omission.sh'
    }
    def sampleFile = file("${projectDir}/metadata/quantification/primary_qc.tsv",checkIfExists:true)
    def runs = channel.of(sampleFile)
                      .splitCsv(header:true,sep:'\t').map { row -> row.run }
    OMIT(runs,params.receipt,
         file("${projectDir}/scripts/omission.R",checkIfExists:true),
         file("${projectDir}/scripts/differential.R",checkIfExists:true),
         file("${projectDir}/scripts/gene_qc.R",checkIfExists:true),
         sampleFile,file("${params.source_qc}/qc/coding_normalized.rds",checkIfExists:true))
}
