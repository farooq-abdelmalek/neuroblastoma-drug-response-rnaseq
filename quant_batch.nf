nextflow.enable.dsl = 2

params.jobs = null

// The Python supervisor installs verified checkpoints in the results directory.
// The small task receipt alone is insufficient to resume a quantification.
process SALMON_PRIMARY {
    tag "$accession"
    executor 'local'
    cpus 4
    memory '8 GB'
    maxForks 1
    cache false
    debug true

    input:
    val accession

    output:
    path 'receipt.json'

    script:
    """
    exec python3 -u '${projectDir}/scripts/quant_batch.py' task '$accession'
    """
}

workflow {
    if (!params.jobs) {
        error 'Use bash scripts/quant_batch.sh'
    }
    def ids = params.jobs.tokenize(',')
    if (ids.size() != ids.toSet().size() || !ids.every { it ==~ /SRR[0-9]{7}/ }) {
        error 'Invalid accessions'
    }
    SALMON_PRIMARY(channel.fromList(ids))
}
