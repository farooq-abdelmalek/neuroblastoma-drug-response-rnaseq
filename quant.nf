nextflow.enable.dsl = 2

params.fingerprint = null

// The host-side supervisor launches one bounded offline Docker container.
// Only the verified FASTQ and index are mounted as read-only inputs.
process SALMON_PILOT {
    tag 'SRR6127388'
    executor 'local'
    cpus 4
    memory '8 GB'
    maxForks 1
    publishDir params.outdir, mode: 'copy', overwrite: false, failOnError: true

    input:
    val fingerprint

    output:
    path 'SRR6127388'

    script:
    """
    python3 -u '${projectDir}/scripts/quant_pilot.py' run '$fingerprint'
    """
}

workflow {
    if (!params.fingerprint || !(params.fingerprint ==~ /[0-9a-f]{64}/)) {
        error 'Use bash scripts/quant.sh to verify the pilot inputs'
    }
    SALMON_PILOT(params.fingerprint)
}
