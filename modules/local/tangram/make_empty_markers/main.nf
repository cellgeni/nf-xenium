process TANGRAM_MAKE_EMPTY_MARKERS {
    label 'process_low'

    output:
    path "markers.tsv",                                                                            emit: markers
    tuple val("${task.process}"), val('bash'), eval('bash --version | head -1 | cut -d" " -f4'),  emit: versions, topic: versions

    when:
    task.ext.when == null || task.ext.when

    script:
    """
    touch markers.tsv
    """

    stub:
    """
    touch markers.tsv
    """
}
