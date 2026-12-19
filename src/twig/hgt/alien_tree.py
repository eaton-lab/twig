#!/usr/bin/env python

"""Tree-based statistics to detect HGT.


"""

from toytree.core import ToyTree, Node


def nsamples_in_hgt_containing_clade(species_tree: ToyTree, gene_tree: ToyTree, node: Node) -> int:
    """Count host-clade samples after pruning a candidate transfer from a gene tree.

    Args
    ----
    species_tree : ToyTree
        Rooted species tree with unique species names.
    gene_tree : ToyTree
        Rooted binary gene tree whose tip names identify species, including paralogs.
    node : Node
        Non-root candidate transfer subtree in the input gene tree.

    Returns
    -------
    int
        Distinct surrounding species absent from the transfer subtree.

    Raises
    ------
    ValueError
        If the attachment is ambiguous or species labels cannot be reconciled.
    """
    sisters = node.get_sisters()
    if node not in gene_tree or len(sisters) != 1:
        raise ValueError(
            "Select a non-root node with one sister in the input gene tree"
        )
    tree = gene_tree.copy()
    tree[sisters[0].idx].twig_sister = True
    # Reconciliation needs unique gene tips even when several belong to one species.
    imap = {}
    for tip in tree[: tree.ntips]:
        identifier = f"copy_{tip.idx}"
        imap[identifier] = tip.name
        tip.name = identifier
    _, remainder = tree.mod.bisect(node.idx)
    if remainder.ntips == 1:
        return len({imap[remainder[0].name]} - set(node.get_leaf_names()))
    try:
        from toytree.infer.src.dlc_reconcile import reconcile_gene_tree_dlc
    except ImportError:
        from toytree.infer.src.mul_trees import get_duplication_loss_coalescence

        for tip in remainder[: remainder.ntips]:
            tip.name = imap[tip.name]
        mapped = get_duplication_loss_coalescence(remainder, species_tree)["tree"]
        duplication, species = "duplication", "ns"
        translate_labels = False
    else:
        mapped = reconcile_gene_tree_dlc(
            remainder, species_tree, imap, return_data=False
        )["tree"]
        duplication, species = "dlc_dups", "dlc_ns"
        translate_labels = True
    host = next(n for n in mapped if getattr(n, "twig_sister", False))
    for ancestor in host.iter_ancestors():
        if (
            getattr(ancestor, duplication)
            or getattr(ancestor, species) == species_tree.treenode.idx
        ):
            break
        host = ancestor
    labels = set(host.get_leaf_names())
    if translate_labels:
        labels = {imap[name] for name in labels}
    return len(labels - set(node.get_leaf_names()))


def alien_tree_metric(species_tree: ToyTree, gene_tree: ToyTree, topology_only: bool) -> float:
    """

    """
    for node in gene_tree[:-1]:

        # get the sptree node that is mrca to this assembly set
        set_n = set(node.get_leaf_names())
        mrca_n = species_tree.get_mrca_node(*set_n)

        # get the sptree node that is mrca to the assembly set one gtree node up
        set_u = set(node.up.get_leaf_names())
        mrca_u = species_tree.get_mrca_node(*set_u)

        # get the sptree node that is mrca to the assembly set one gtree node up without this node
        set_o = set_u - set_n
        mrca_o = species_tree.get_mrca_node(*set_o)
        
        # 1: how much farther up the species tree does it cause to go up one gtree node?
        # higher values suggest this node is discordant with sptree (add this to score)
        dist_1 = species_tree.distance.get_node_distance(mrca_u, mrca_n, topology_only=topology_only)

        # 2: how much less far would it be if the orig gtree node was not here?
        # higher values suggest this node is not that far out of place (subtract from score)
        dist_2 = species_tree.distance.get_node_distance(mrca_u, mrca_o, topology_only=topology_only)
        
        # record the species tree nodes 
        node.mst = (mrca_n.name, mrca_u.name)

        # store index to node
        node.alien = max(0, dist_1 - dist_2)
    return gene_tree        



def alien_tree_metric2(species_tree, gene_tree, topology_only: bool = False) -> float:
    """...
    """
    for node in gene_tree[:-1]:

        # get the sptree node that is mrca to this assembly set
        mrca_st = species_tree.get_mrca_node(*node.get_leaf_names())

        # get the sptree node that is mrca to the assembly set one gtree node up
        mrca_up_st = species_tree.get_mrca_node(*node.up.get_leaf_names())
        node.mst = (mrca_st.name, mrca_up_st.name)

        # get the dist between the sptree mrca nodes
        dist_st = max([0.001, mrca_up_st.height - mrca_st.height])
        dist_st = species_tree.distance.get_node_distance(mrca_up_st, mrca_st, topology_only=topology_only)

        # get the dist between node and node.up in gene tree
        dist_gt = 1. if topology_only else node.dist

        # measure clade alien index
        node.alien = dist_st / dist_gt
    return gene_tree
        


def main():

    import toytree
    # create species tree
    stree = toytree.rtree.unittree(ntips=20, seed=1234).ladderize()

    # create gene tree with a duplication
    clade = stree.mod.extract_subtree("r0", "r8")
    gtree = stree.mod.add_internal_node_and_subtree("r0", "r8", subtree=clade)

    # insert a node as HGT into distant clade
    # hclade = gtree.mod.extract_subtree("r18", "r19")
    # gtree = gtree.mod.add_internal_node_and_subtree("r0", "r8", subtree=hclade)
    # stree.treenode.draw_ascii()
    # gtree.treenode.draw_ascii()



if __name__ == "__main__":

    main()
