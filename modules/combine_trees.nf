process COMBINE_TREES {
    label "small"

    input:
    path trees

    output:
    path "gene_trees.nwk", emit: trees

    script:
    """
    cat ${trees} > gene_trees.nwk
    """
}
