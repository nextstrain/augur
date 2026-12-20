"""Building the subtree of each lineage and stitching them along the guide tree."""
import io
import tempfile
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path
from typing import Callable, Dict, List, Optional

from Bio import Phylo, SeqIO
from Bio.SeqRecord import SeqRecord

from ...errors import AugurError
from ...io.print import print_err
from .guide import LineageNode

# Builds a tree from an alignment file, writing it to the output file:
# builder(alignment_path, output_path) -> tree or None on failure
TreeBuilder = Callable[[str, str], Optional[Phylo.BaseTree.Tree]]

# Appended to the name of the founder when a lineage subtree is grafted onto its parent,
# marking the node as the root of that lineage.
LINEAGE_ROOT_SUFFIX = '_internal'


def p_distance(a: SeqRecord, b: SeqRecord) -> float:
    """Fraction of sites with an unambiguous nucleotide in both sequences at which they differ."""
    compared = differ = 0
    for x, y in zip(str(a.seq).upper(), str(b.seq).upper()):
        if x in 'ACGT' and y in 'ACGT':
            compared += 1
            differ += x != y
    return differ / compared if compared else 0.0


def run_builder(sequences: List[SeqRecord], builder: TreeBuilder,
                root: str) -> Optional[Phylo.BaseTree.Tree]:
    """Tree of the aligned sequences by the tree builder, rooted on the sequence named root."""
    with tempfile.TemporaryDirectory() as tmpdir:
        alignment = Path(tmpdir) / 'alignment.fasta'
        SeqIO.write(sequences, alignment, 'fasta')
        tree = builder(str(alignment), str(Path(tmpdir) / 'tree.nwk'))
    if tree is not None:
        tree.root_with_outgroup(root)
    return tree


def subtree_sequences(node: LineageNode, sequences: Dict[str, SeqRecord]) -> List[SeqRecord]:
    """The sequences of a lineage, its founder and the founders of its children."""
    seqs = [sequences[seq_id] for seq_id in node.sequences if seq_id in sequences]
    if node.founder_seq is not None:
        seqs.append(node.founder_seq)
    seqs.extend(child.founder_seq for child in node.children if child.founder_seq is not None)
    return seqs


def build_subtree(node: LineageNode, sequences: Dict[str, SeqRecord], builder: TreeBuilder,
                  explicit_root: Optional[str] = None) -> Optional[Phylo.BaseTree.Tree]:
    """
    Subtree of a lineage, rooted on its founder or on explicit_root.

    Tree builders need at least three sequences. A founder with a single other sequence gets
    the distance between the two as branch length; a missing one would count as zero
    and the branch be collapsed.
    """
    seqs = subtree_sequences(node, sequences)
    if not seqs:
        # a lineage can end up empty when its sequences were folded into a parent
        return None
    if len(seqs) >= 3:
        tree = run_builder(seqs, builder, explicit_root or node.name)
        if tree is None:
            raise AugurError(f"Building the subtree of lineage {node.name!r} failed.")
        return tree
    if len(seqs) == 1:
        newick = f"{seqs[0].id};"
    elif node.founder_seq is not None:
        other = next(seq for seq in seqs if seq.id != node.founder_seq.id)
        newick = (f"({node.founder_seq.id}:0,{other.id}:{p_distance(node.founder_seq, other)})"
                  f"{node.name};")
    else:
        # two sequences without the founder of the lineage, such as the founders of the
        # two children of a root lineage without sequences: rooted at the midpoint
        a, b = seqs
        half = p_distance(a, b) / 2
        label = '' if node.name.startswith('internal_') else node.name
        newick = f"({a.id}:{half},{b.id}:{half}){label};"
    return Phylo.read(io.StringIO(newick), 'newick')


def find_clade(tree, name: str):
    """The first clade of the tree with the given name, or None."""
    return next(tree.find_clades(name=name), None)


def graft_subtree(parent_tree, child_tree, founder: str, keep_founders: bool = False) -> bool:
    """
    Graft the subtree of a lineage onto the subtree of its parent at its founder.

    The founder is a tip of the parent subtree and the root of the child subtree, or a
    child of its root. The tip is replaced by the child subtree and renamed
    '<founder>' + LINEAGE_ROOT_SUFFIX, which marks it as the root of the lineage; the
    founder itself is kept as a tip only with keep_founders.
    Returns whether grafting took place.
    """
    parent_node = find_clade(parent_tree, founder)
    child_node = find_clade(child_tree, founder)
    if parent_node is None or child_node is None:
        print_err(f"WARNING: Could not find {founder} in the "
                  f"{'parent' if parent_node is None else 'child'} tree")
        return False
    assert parent_node.is_terminal(), "Connection point in parent tree must be a leaf"

    root = child_tree.root
    if child_node is root:
        if not root.clades:
            # the founder alone, which is the tip of the parent tree already
            return False
        clades = list(root.clades)
        if keep_founders:
            child_node.clades = []
            clades.append(child_node)
    else:
        clades = [c for c in root.clades if c.name != founder or keep_founders]
    parent_node.clades = clades
    if parent_node.name:
        parent_node.name += LINEAGE_ROOT_SUFFIX
    return True


def stitch_subtrees(root: LineageNode, sequences: Dict[str, SeqRecord], builder: TreeBuilder,
                    threads: int = 1, keep_founders: bool = False,
                    explicit_root: Optional[str] = None) -> Optional[Phylo.BaseTree.Tree]:
    """
    Build the subtree of every lineage and graft each onto its parent at its founder.

    The subtrees are independent, so up to `threads` tree builder runs take place at the
    same time; the grafting then proceeds from the leaves of the guide tree upwards.
    """
    lineages = root.postorder()
    with ThreadPoolExecutor(max_workers=max(threads, 1)) as pool:
        futures = {
            node: pool.submit(build_subtree, node, sequences, builder,
                              explicit_root if node is root else None)
            for node in lineages
        }
        for node in lineages:
            node.subtree = futures[node].result()
            n = len(subtree_sequences(node, sequences))
            print(f"Lineage {node.name}: subtree of {n} sequences")

    for node in lineages:
        if node.subtree is None:
            continue
        for child in node.children:
            if child.subtree is not None and child.founder_seq is not None:
                graft_subtree(node.subtree, child.subtree, child.founder_seq.id, keep_founders)
            else:
                print_err(f"WARNING: Skipping grafting for {child.name} onto {node.name} (missing subtree or founder)")
    return root.subtree


def set_minimum_stem_length(tree, minimum: float) -> int:
    """
    Give the stem of every grafted lineage at least the given length, and return how
    many stems were lengthened.

    A stem of zero length is what the alignment says when the founder of a lineage is
    identical to the ancestor it branches off, but `augur refine` prunes internal
    branches shorter than 0.1 substitutions, whatever the polytomy settings, which
    dissolves the lineage into its parent again. Both lengths are far below the
    resolution of the alignment.
    """
    lengthened = 0
    for node in tree.find_clades():
        if node.clades and (node.name or '').endswith(LINEAGE_ROOT_SUFFIX) \
                and (node.branch_length or 0) < minimum:
            node.branch_length = minimum
            lengthened += 1
    return lengthened


def collapse_short_branches(tree, threshold: float) -> int:
    """
    Collapse internal branches shorter than threshold into polytomies, in place, and
    merge nodes with a single child into it.

    The stem of a grafted lineage is never collapsed, however short it is, so that each
    lineage stays monophyletic: dissolving it would spill the lineage into the polytomy
    of its parent, next to the stems of its sister lineages. Collapsing is thereby
    confined to within the subtree of a lineage. Single child nodes are merged all the
    same, which leaves the lineage a clade; they arise where grafting removed the
    founder of a lineage. A branch without a length is kept, as its length is unknown.
    """
    n_collapsed = 0
    for node in tree.find_clades(order='postorder'):
        children = []
        for child in node.clades:
            short = (child.branch_length is not None and child.branch_length < threshold
                     and not (child.name or '').endswith(LINEAGE_ROOT_SUFFIX))
            if child.clades and (short or len(child.clades) == 1):
                for grandchild in child.clades:
                    grandchild.branch_length = (grandchild.branch_length or 0) + (child.branch_length or 0)
                children.extend(child.clades)
                n_collapsed += 1
            else:
                children.append(child)
        node.clades = children
    while len(tree.root.clades) == 1 and tree.root.clades[0].clades:
        tree.root = tree.root.clades[0]
        n_collapsed += 1
    return n_collapsed
