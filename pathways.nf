nextflow.enable.dsl = 2
params.fgsea_image = null

process PATHWAYS {
    cpus 1
    memory '4 GB'
    time '30m'
    container params.fgsea_image
    containerOptions '--network none --pull=never --cpus=1 --memory=4g --memory-swap=4g'
    stageInMode 'copy'
    cache 'deep'
    publishDir params.outdir, mode: 'copy', overwrite: false, failOnError: true

    input:
    path code
    path ranking
    path members

    output:
    path 'fit'

    script:
    """
    export HOME=/tmp LC_ALL=C TZ=UTC OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
    set -o pipefail
    Rscript --vanilla pathways.R 2>&1 | tee analysis.log
    mv analysis.log fit/
    cat /sys/fs/cgroup/memory.peak > fit/peak.txt
    """
}

workflow {
    if (!params.fgsea_image) {
        error 'Use bash scripts/pathways.sh'
    }
    PATHWAYS(file("${projectDir}/scripts/pathways.R",checkIfExists:true),
             file("${params.outdir}/ranking.tsv",checkIfExists:true),
             file("${params.outdir}/membership.tsv",checkIfExists:true))
}
