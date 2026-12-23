process FILTER_TCS {
    tag "${meta.id}"
    label 'process_single'

    // filter_tcs.py (bin/) only needs Python: same environment as the other local Python modules
    conda "${moduleDir}/environment.yml"
    container "${ workflow.containerEngine in ['singularity', 'apptainer'] && !task.ext.singularity_pull_docker_container ?
        'https://community-cr-prod.seqera.io/docker/registry/v2/blobs/sha256/aa/aaeafa5f99898cc1b41777bfed07006f0c64f4597acddb8d9552926054e975d2/data' :
        'community.wave.seqera.io/library/python_newick:f842e1918c19151d' }"

    input:
    tuple val(meta), path(tcs), path(alignment)

    output:
    tuple val(meta), path("*_tcs_filtered.fas"), emit: alignment
    tuple val(meta), path("*_tcs_removed.tsv") , emit: removed
    tuple val("${task.process}"), val('python'), eval("python3 --version | sed 's/Python //'"), topic: versions, emit: versions_python

    script:
    def args   = task.ext.args   ?: ''
    def prefix = task.ext.prefix ?: "${meta.id}"
    """
    filter_tcs.py \\
        ${tcs} \\
        ${alignment} \\
        --output ${prefix}_tcs_filtered.fas \\
        --removed ${prefix}_tcs_removed.tsv \\
        ${args}
    """

    stub:
    def prefix = task.ext.prefix ?: "${meta.id}"
    """
    touch ${prefix}_tcs_filtered.fas
    printf 'sequence\\tlongest_low_tcs_run\\n' > ${prefix}_tcs_removed.tsv
    """
}
