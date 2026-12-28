nextflow.enable.dsl = 2
params.de_image = null
params.ape_image = null
params.source_qc = null
params.receipt = null

process FIT_WALD {
    cpus 4
    memory '8 GB'
    time '20m'
    container params.de_image
    containerOptions '--network none --pull=never --cpus=4 --memory=8g --memory-swap=8g'
    stageInMode 'copy'
    publishDir params.outdir, mode: 'copy', overwrite: false, failOnError: true

    input:
    val receipt
    path code
    path qcCode
    path samples
    path dataset
    path decisions

    output:
    path 'fit'

    script:
    """
    export HOME=/tmp LC_ALL=C TZ=UTC OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
    set -o pipefail
    Rscript --vanilla differential.R fit study 2>&1 | tee analysis.log
    mv analysis.log fit/
    cat /sys/fs/cgroup/memory.peak > fit/peak.txt
    """
}

process SHRINK_INTERACTION {
    cpus 4
    memory '8 GB'
    time '20m'
    container params.ape_image
    containerOptions '--network none --pull=never --cpus=4 --memory=8g --memory-swap=8g'
    stageInMode 'copy'
    publishDir params.outdir, mode: 'copy', overwrite: false, failOnError: true

    input:
    path fit
    path code

    output:
    path 'display'

    script:
    """
    export HOME=/tmp LC_ALL=C TZ=UTC OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
    set -o pipefail
    Rscript --vanilla differential.R shrink study 2>&1 | tee analysis.log
    mv analysis.log display/
    cat /sys/fs/cgroup/memory.peak > display/peak.txt
    """
}

workflow {
    if (!params.receipt || !params.source_qc || !params.de_image || !params.ape_image) {
        error 'Use bash scripts/differential.sh'
    }
    def scriptFile = file("${projectDir}/scripts/differential.R",checkIfExists:true)
    def qcFile = file("${projectDir}/scripts/gene_qc.R",checkIfExists:true)
    def sampleFile = file("${projectDir}/metadata/quantification/primary_qc.tsv",checkIfExists:true)
    def datasetFile = file("${params.source_qc}/qc/coding_normalized.rds",checkIfExists:true)
    def auditFile = file("${params.source_qc}/qc/gene_filter.tsv",checkIfExists:true)
    FIT_WALD(params.receipt,scriptFile,qcFile,sampleFile,datasetFile,auditFile)
    SHRINK_INTERACTION(FIT_WALD.out,scriptFile)
}
