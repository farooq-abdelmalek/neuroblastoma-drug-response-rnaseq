process SMOKE_COPY {
    container params.smoke_image
    publishDir params.outdir, mode: 'copy', overwrite: true

    input:
    path fixture

    output:
    path 'smoke-output.txt'

    script:
    """
    cp "${fixture}" smoke-output.txt
    """
}
