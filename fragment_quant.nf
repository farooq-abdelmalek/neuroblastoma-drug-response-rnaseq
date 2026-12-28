nextflow.enable.dsl = 2

params.jobs = null
params.fld = null

process FRAGMENT {
    tag "$accession"
    executor 'local'
    cpus 4
    memory '8 GB'
    maxForks 1
    cache false
    debug true

    input:
    val accession
    val mean_bp

    output:
    path 'receipt.json'

    script:
    """
    exec python3 -u '${projectDir}/scripts/fragment_quant.py' task '$mean_bp' '$accession'
    """
}

workflow {
    if (!params.jobs || !(params.fld.toString() in ['140','190'])) {
        error 'Use bash scripts/fragment_quant.sh with a planned fragment mean'
    }
    def ids = params.jobs.tokenize(',')
    if (ids.size() != ids.toSet().size() || !ids.every { it ==~ /SRR[0-9]{7}/ }) {
        error 'Invalid accessions'
    }
    FRAGMENT(channel.fromList(ids), params.fld)
}
