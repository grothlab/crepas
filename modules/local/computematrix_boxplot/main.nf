process COMPUTEMATRIX_BOXPLOT {
    tag "${meta.id}"
    label 'process_single'

    conda "${moduleDir}/environment.yml"
    container "${ workflow.containerEngine in ['singularity', 'apptainer'] && !task.ext.singularity_pull_docker_container ?
        'https://depot.galaxyproject.org/singularity/deeptools:3.5.6--pyhdfd78af_0':
        'quay.io/biocontainers/deeptools:3.5.6--pyhdfd78af_0' }"

    input:
    tuple val(meta), path(matrix)

    output:
    tuple val(meta), path("*.region_values.tsv")  , emit: values
    tuple val(meta), path("*.region_summary.tsv") , emit: summary
    tuple val(meta), path("*.region_boxplot.pdf") , emit: plot
    tuple val("${task.process}"), val('python'), eval("python3 --version | sed 's/Python //'"), emit: versions_python, topic: versions
    tuple val("${task.process}"), val('numpy'), eval("python3 -c 'import numpy; print(numpy.__version__)'"), emit: versions_numpy, topic: versions
    tuple val("${task.process}"), val('matplotlib'), eval("MPLCONFIGDIR=\$PWD/.mplconfig python3 -c 'import matplotlib; print(matplotlib.__version__)'"), emit: versions_matplotlib, topic: versions

    when:
    task.ext.when == null || task.ext.when

    script:
    def args = task.ext.args ?: ''
    def prefix = task.ext.prefix ?: "${meta.id}"
    """
    export MPLCONFIGDIR=\$PWD/.mplconfig

    computematrix_boxplot.py \\
        --matrix ${matrix} \\
        --prefix ${prefix} \\
        ${args}
    """

    stub:
    def prefix = task.ext.prefix ?: "${meta.id}"
    """
    touch ${prefix}.region_values.tsv
    touch ${prefix}.region_summary.tsv
    touch ${prefix}.region_boxplot.pdf
    """
}
