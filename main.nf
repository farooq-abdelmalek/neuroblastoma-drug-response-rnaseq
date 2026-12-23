nextflow.enable.dsl = 2

include { SMOKE_COPY } from './modules/smoke_copy'

workflow {
    if (!params.smoke) {
        error 'Only infrastructure smoke testing is implemented. Use --smoke.'
    }
    SMOKE_COPY(Channel.value(file("${projectDir}/tests/fixtures/smoke.txt", checkIfExists: true)))
}
