nextflow.enable.dsl = 2

params.tx_image = null
params.de_image = null
params.primary = null
params.txmap = null
params.receipt = null

// The two R installations exchange a plain list of numerical matrices and metadata.
process IMPORT_GENES {
    container params.tx_image
    cpus 4
    memory '8 GB'
    time '20m'
    containerOptions "--network none --pull=never --cpus=4 --memory=8g --memory-swap=8g --mount type=bind,src=${params.primary},dst=/quant,readonly --mount type=bind,src=${params.txmap},dst=/tx2gene.tsv,readonly"
    publishDir params.outdir, mode: 'copy', overwrite: false, failOnError: true
    stageInMode 'copy'

    input:
    val receipt
    path code
    path samples

    output:
    path 'imported'

    script:
    """
    export HOME=/tmp LC_ALL=C TZ=UTC OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
    set -o pipefail
    Rscript --vanilla gene_qc.R import 2>&1 | tee import.log
    mv import.log imported/
    cat /sys/fs/cgroup/memory.peak > imported/peak.txt
    """
}

process SAMPLE_QC {
    container params.de_image
    cpus 4
    memory '8 GB'
    time '20m'
    containerOptions '--network none --pull=never --cpus=4 --memory=8g --memory-swap=8g'
    publishDir params.outdir, mode: 'copy', overwrite: false, failOnError: true
    stageInMode 'copy'

    input:
    path imported
    path code
    path samples

    output:
    path 'qc'

    script:
    """
    export HOME=/tmp LC_ALL=C TZ=UTC OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
    set -o pipefail
    Rscript --vanilla gene_qc.R qc 2>&1 | tee qc.log
    mv qc.log qc/
    cat /sys/fs/cgroup/memory.peak > qc/peak.txt
    """
}

workflow {
    if (!params.receipt || !params.primary || !params.txmap || !params.tx_image || !params.de_image) {
        error 'Use bash scripts/gene_qc.sh'
    }
    def scriptFile = file("${projectDir}/scripts/gene_qc.R", checkIfExists: true)
    def metadataFile = file("${projectDir}/metadata/quantification/primary_qc.tsv", checkIfExists: true)
    IMPORT_GENES(params.receipt, scriptFile, metadataFile)
    SAMPLE_QC(IMPORT_GENES.out, scriptFile, metadataFile)
}
