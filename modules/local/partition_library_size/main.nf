process PARTITION_LIBRARY_SIZE {
    tag "${meta.id}"
    label 'process_single'

    conda "${moduleDir}/environment.yml"
    container "${workflow.containerEngine in ['singularity', 'apptainer'] && !task.ext.singularity_pull_docker_container
        ? 'https://community-cr-prod.seqera.io/docker/registry/v2/blobs/sha256/e4/e4733e27a0c96155d1405ddb1bcb173c68367c0fc396faac8bf7ad1f95436727/data'
        : 'community.wave.seqera.io/library/coreutils_gawk_ripgrep_sed:0be2a714bf896bff'}"

    input:
    tuple val(meta), path(tabs)

    output:
    tuple val(meta), path("*.txt"), emit: txt
    tuple val("${task.process}"), val('awk'), eval("awk -Wversion 2>&1 | head -1 | sed 's/^GNU Awk //; s/,.*//'"), emit: versions_awk, topic: versions

    when:
    task.ext.when == null || task.ext.when

    script:
    def args = task.ext.args ?: ''
    def prefix = task.ext.prefix ?: "${meta.id}"
    """
    # Library size: the window sums (column 4) of all the tables, plus one pseudocount per window and table
    awk ${args} '{ total += \$4 + 1 } END { printf "%.0f\\n", total }' ${tabs} > ${prefix}.library_size.txt
    """

    stub:
    def prefix = task.ext.prefix ?: "${meta.id}"
    """
    echo 1000000 > ${prefix}.library_size.txt
    """
}
