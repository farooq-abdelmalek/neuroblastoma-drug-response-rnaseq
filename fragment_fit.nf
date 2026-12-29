nextflow.enable.dsl = 2
params.tx_image = null
params.de_image = null
params.quant_dir = null
params.txmap = null
params.receipt = null
params.fld = null
params.source_qc = null

process FRAGMENT_IMPORT {
    container params.tx_image
    cpus 4
    memory '8 GB'
    time '20m'
    containerOptions "--network none --pull=never --cpus=4 --memory=8g --memory-swap=8g --mount type=bind,src=${params.quant_dir},dst=/quant,readonly --mount type=bind,src=${params.txmap},dst=/tx2gene.tsv,readonly"
    publishDir params.outdir, mode: 'copy', overwrite: false, failOnError: true
    stageInMode 'copy'

    input:
    val receipt
    val mean_bp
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
    echo ${mean_bp} > imported/mean.txt
    cat /sys/fs/cgroup/memory.peak > imported/peak.txt
    """
}

process FRAGMENT_WALD {
    container params.de_image
    cpus 4
    memory '8 GB'
    time '20m'
    containerOptions '--network none --pull=never --cpus=4 --memory=8g --memory-swap=8g'
    publishDir params.outdir, mode: 'copy', overwrite: false, failOnError: true
    stageInMode 'copy'

    input:
    path imported
    val mean_bp
    path code
    path deCode
    path qcCode
    path samples
    path genes

    output:
    path 'fit'

    script:
    """
    export HOME=/tmp LC_ALL=C TZ=UTC OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
    set -o pipefail
    grep -qx '${mean_bp}' imported/mean.txt
    Rscript --vanilla fragment_fit.R ${mean_bp} 2>&1 | tee analysis.log
    mv analysis.log fit/
    cat /sys/fs/cgroup/memory.peak > fit/peak.txt
    """
}

workflow {
    if (!params.receipt || !params.source_qc || !params.quant_dir || !params.txmap ||
        !params.tx_image || !params.de_image || !params.fld.toString().matches('140|190')) {
        error 'Use bash scripts/fragment_fit.sh'
    }
    def qc = file("${projectDir}/scripts/gene_qc.R",checkIfExists:true)
    def samples = file("${projectDir}/metadata/quantification/primary_qc.tsv",checkIfExists:true)
    FRAGMENT_IMPORT(params.receipt,params.fld,qc,samples)
    FRAGMENT_WALD(FRAGMENT_IMPORT.out,params.fld,
        file("${projectDir}/scripts/fragment_fit.R",checkIfExists:true),
        file("${projectDir}/scripts/differential.R",checkIfExists:true),qc,samples,
        file("${params.source_qc}/qc/gene_filter.tsv",checkIfExists:true))
}
