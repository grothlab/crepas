process PARTITION_SIGNAL_OVER_INPUT {
    tag "${meta.id}"
    label 'process_single'

    conda "${moduleDir}/environment.yml"
    container "${workflow.containerEngine in ['singularity', 'apptainer'] && !task.ext.singularity_pull_docker_container
        ? 'https://community-cr-prod.seqera.io/docker/registry/v2/blobs/sha256/e4/e4733e27a0c96155d1405ddb1bcb173c68367c0fc396faac8bf7ad1f95436727/data'
        : 'community.wave.seqera.io/library/coreutils_gawk_ripgrep_sed:0be2a714bf896bff'}"

    input:
    tuple val(meta), path(signal), path(input)

    output:
    tuple val(meta), path("*.tab"), emit: tab
    tuple val("${task.process}"), val('awk'), eval("awk -Wversion 2>&1 | head -1 | sed 's/^GNU Awk //; s/,.*//'"), emit: versions_awk, topic: versions

    when:
    task.ext.when == null || task.ext.when

    script:
    def args  = task.ext.args ?: ''
    def args2 = task.ext.args2 ?: ''
    def prefix = task.ext.prefix ?: "${meta.id}.soi"
    def relative_pseudocount = args2.contains('--relative_pseudocount ') ? args2.split('--relative_pseudocount ')[1].split(' ')[0] : '0.5'
    if ("${signal}" == "${prefix}.tab" || "${input}" == "${prefix}.tab") {
        error("Input and output names are the same, set prefix in module configuration to disambiguate!")
    }
    """
    # Column 4 of each window becomes signal / (input + pseudocount), matching the windows by name (column 1).
    # The pseudocount is relative_pseudocount times the mean value of a window and strand, 1e6 / (2 x windows),
    # since the normalized values of a library (both strands) add up to one million.
    awk ${args} \\
        -v relative_pseudocount=${relative_pseudocount} \\
        'BEGIN { FS = OFS = "\\t" }
        NR == FNR { input_val[\$1] = \$4; n++; next }
        FNR == 1 { pseudocount = relative_pseudocount * 1e6 / (2 * n) }
        {
            if (!(\$1 in input_val)) {
                printf "Error: window %s is not in the input table\\n", \$1 > "/dev/stderr"
                failed = 1
                exit 1
            }
            \$4 = \$4 / (input_val[\$1] + pseudocount)
            print
        }
        END { if (failed) exit 1; if (FNR != n) { printf "Error: the signal table has %d windows and the input table %d\\n", FNR, n > "/dev/stderr"; exit 1 } }' \\
        ${input} \\
        ${signal} \\
        > ${prefix}.tab
    """

    stub:
    def prefix = task.ext.prefix ?: "${meta.id}.soi"
    """
    touch ${prefix}.tab
    """
}
