process ASTRAL4 {

    input:
    path gene_trees

    output:
    path "species_tree.nwk", emit: tree
    path "astral.log",       emit: log

    script:
    """
    astral4 -i ${gene_trees} -o species_tree.nwk 2> astral.log
    """
}
