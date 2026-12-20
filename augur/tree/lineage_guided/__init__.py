"""
Lineage-guided tree building ("tidy tree"): a phylogeny built along the hierarchy of a
lineage nomenclature.

A subtree is built for each lineage of the guide tree, from the sequences called for it
and the founder sequences of the lineage and its child lineages, and rooted on its own
founder. The subtrees are then grafted onto each other at the founders. This gives more
stable trees than a single global tree, especially with little historical context.

- guide: the lineage guide tree and the resolution of lineage calls
- assign: assigning sequences and founders to lineages
- build: building, grafting and tidying the subtrees
"""
from Bio import Phylo

from ...argparse_ import ExtendOverwriteDefault
from ...errors import AugurError
from ...io.metadata import DEFAULT_DELIMITERS, DEFAULT_ID_COLUMNS, METADATA_DATE_COLUMN, read_metadata
from ...io.sequences import read_sequences
from .assign import (assign_founders, assign_sequences, load_assignments, oldest_sequence,
                     write_lineages)
from .build import (TreeBuilder, collapse_short_branches, set_minimum_stem_length,
                    stitch_subtrees)
from .guide import GuideTree


# Options of the lineage-guided mode and their defaults, to tell whether any was given
# without --lineage-guide-tree
OPTION_DEFAULTS = {
    'lineage_founders': None,
    'metadata': None,
    'lineage_column': None,
    'root_lineage': 'auto',
    'root_sequence': None,
    'default_lineage': 'unassigned',
    'unknown_lineage_policy': 'parent',
    'max_dropped_fraction': 0.05,
    'fold_lineages_without_founder': False,
    'keep_founders': False,
    'collapse_threshold': 0.1,
    'output_lineages': None,
}


def register_arguments(parser):
    group = parser.add_argument_group(
        "lineage-guided tree building",
        "Build the tree along the hierarchy of a lineage nomenclature: a subtree is built "
        "with the chosen --method for each lineage of the guide tree from its sequences and "
        "the founder sequences of the lineage and its child lineages, and the subtrees are "
        "grafted onto each other at the founders. The tree builder's substitution model and "
        "arguments apply to each subtree, and --nthreads sets how many subtrees are built at "
        "the same time.")
    group.add_argument('--lineage-guide-tree', metavar="NEWICK",
        help="lineage guide tree in Newick format, whose node names are the lineages of the "
             "nomenclature. Giving it turns on lineage-guided tree building.")
    group.add_argument('--lineage-founders', metavar="FASTA",
        help="aligned founder sequences of the lineages, named after their lineage. If not "
             "given, the founders are taken from the alignment by their lineage names.")
    group.add_argument('--metadata', metavar="FILE",
        help="sequence metadata with the lineage of each sequence in --lineage-column and, "
             f"optionally, sampling dates in the {METADATA_DATE_COLUMN!r} column")
    group.add_argument('--metadata-delimiters', default=DEFAULT_DELIMITERS, nargs="+", action=ExtendOverwriteDefault,
        help="delimiters to accept when reading a metadata file. Only one delimiter will be inferred.")
    group.add_argument('--metadata-id-columns', default=DEFAULT_ID_COLUMNS, nargs="+", action=ExtendOverwriteDefault,
        help="names of possible metadata columns containing identifier information, ordered by priority. Only one ID column will be inferred.")
    group.add_argument('--lineage-column', metavar="COLUMN",
        help="metadata column holding the lineage of each sequence")
    group.add_argument('--root-lineage', default=OPTION_DEFAULTS['root_lineage'],
        help="lineage at the root of the tree. ``'auto'`` uses the most specific lineage of "
             "the guide tree that contains the lineages of all sequences. With an explicit root "
             "lineage, sequences outside it are excluded from the tree and reported.")
    group.add_argument('--root-sequence', metavar="NAME",
        help="sequence on which to root the tree if the root lineage has no founder. If not "
             "given, the oldest sequence by the metadata dates is used.")
    group.add_argument('--default-lineage', default=OPTION_DEFAULTS['default_lineage'],
        help="lineage of sequences without a lineage call, and the name of an unnamed root of "
             "the guide tree")
    group.add_argument('--unknown-lineage-policy', choices=['parent', 'root', 'drop'],
        default=OPTION_DEFAULTS['unknown_lineage_policy'],
        help="what to do with sequences whose lineage is not a node of the guide tree: place "
             "them in the nearest enclosing lineage by name (e.g. K.1.2 in K.1), in the root "
             "lineage, or drop them")
    group.add_argument('--max-dropped-fraction', type=float, default=OPTION_DEFAULTS['max_dropped_fraction'],
        help="fail if a larger fraction of the sequences ends up without a place in the tree")
    group.add_argument('--fold-lineages-without-founder', action='store_true',
        help="build the sequences of lineages without a founder sequence as part of their "
             "parent lineage instead of failing")
    group.add_argument('--keep-founders', action='store_true',
        help="keep the founder sequences as tips of the tree")
    group.add_argument('--collapse-threshold', type=float, default=OPTION_DEFAULTS['collapse_threshold'],
        help="collapse internal branches shorter than this many substitutions into "
             "polytomies. The default is the length below which augur refine collapses branches.")
    group.add_argument('--output-lineages', metavar="TSV",
        help="write the lineage of each sequence as a node of the guide tree (columns seq_id "
             "and lineage)")


def check_arguments(args):
    """Errors for options of the lineage-guided mode that cannot be used as given."""
    if args.lineage_guide_tree is None:
        given = [name for name, default in OPTION_DEFAULTS.items() if getattr(args, name) != default]
        if given:
            options = ', '.join('--' + name.replace('_', '-') for name in given)
            raise AugurError(f"{options} can only be used with --lineage-guide-tree.")
        return
    if args.metadata is None or args.lineage_column is None:
        raise AugurError("--lineage-guide-tree requires --metadata and --lineage-column.")


def run(args, alignment: str, builder: TreeBuilder, builder_description: str,
        nthreads: int) -> Phylo.BaseTree.Tree:
    """
    Build the lineage-guided tree of the alignment, building subtrees with builder, which
    is reported by its description.
    """
    sequences = {record.id: record for record in read_sequences(alignment)}
    print(f"Loaded {len(sequences)} sequences")
    guide = GuideTree(args.lineage_guide_tree, args.default_lineage)

    if args.lineage_founders:
        founders = {record.id: record for record in read_sequences(args.lineage_founders)}
        print(f"Loaded {len(founders)} founder sequences")
    else:
        # founders are named after their lineage; recognise them against the full guide
        # tree, not only the part below the root lineage
        founders = {seq_id: seq for seq_id, seq in sequences.items() if seq_id in guide}
        print(f"Gathered {len(founders)} founder sequences from the alignment")

    metadata = read_metadata(args.metadata, delimiters=args.metadata_delimiters,
                             id_columns=args.metadata_id_columns, dtype="string")
    assignments = load_assignments(metadata, args.lineage_column, args.default_lineage)
    print(f"Loaded {len(assignments)} lineage assignments")

    root_lineage = args.root_lineage
    if root_lineage == 'auto':
        root_lineage = guide.automatic_root_lineage(
            guide.resolve(assignments[seq_id]) for seq_id in sequences
            if seq_id not in founders and seq_id in assignments)
        print(f"Root lineage chosen automatically as the lineage containing all sequences: "
              f"{root_lineage}")
    elif root_lineage not in guide:
        raise AugurError(f"Root lineage {root_lineage!r} is not a lineage of the guide tree.")
    lineage_root = guide.lineage_tree(root_lineage)

    # founders of lineages outside the root lineage are not used
    below_root = set(guide.lineages_below(root_lineage))
    unused = sorted(seq_id for seq_id in founders if seq_id not in below_root)
    if unused:
        print(f"  ignoring {len(unused)} founders of lineages outside the root lineage: "
              f"{', '.join(unused)}")
        founders = {seq_id: seq for seq_id, seq in founders.items() if seq_id not in unused}
        sequences = {seq_id: seq for seq_id, seq in sequences.items() if seq_id not in unused}

    report = assign_sequences(lineage_root, sequences, assignments, guide,
                              args.unknown_lineage_policy, set(founders))
    total = len(sequences) - len(set(founders) & set(sequences))
    report.print(total)
    if not report.check(total, args.max_dropped_fraction):
        raise AugurError(f"More than {args.max_dropped_fraction:.1%} of the sequences were "
                         f"dropped. Check that --lineage-column names the column holding the "
                         f"lineages of the guide tree.")

    folded = assign_founders(lineage_root, founders, args.fold_lineages_without_founder)
    if folded:
        print("\nLineages without a founder sequence, folded into their parent:")
        for name, parent, n_seqs in folded:
            print(f"  {name} -> {parent} ({n_seqs} sequences kept)")

    if args.output_lineages:
        n = write_lineages([seq_id for seq_id in sequences if seq_id not in founders],
                           assignments, guide, args.output_lineages)
        print(f"Wrote the lineages of {n} sequences to {args.output_lineages}")

    # the subtree of each lineage is rooted on its founder; a root lineage without one,
    # such as the context above the nomenclature, needs an outgroup instead
    root_sequence = args.root_sequence
    if lineage_root.founder_seq is None and root_sequence is None:
        # the oldest sequence of the tree: in the root lineage itself, it is context from
        # before the nomenclature and roots the tree. Otherwise the sequences of the root
        # lineage are younger than the nomenclature, typically sequences without a usable
        # lineage call, and the tree is rooted on the founder of the child lineage that
        # holds the oldest sequence
        if METADATA_DATE_COLUMN not in metadata.columns:
            raise AugurError(f"The root lineage {lineage_root.name!r} has no founder. Give an "
                             f"outgroup with --root-sequence or sampling dates in the "
                             f"{METADATA_DATE_COLUMN!r} column of the metadata to root on the "
                             f"oldest sequence of the root lineage.")
        dates = dict(zip(metadata.index.astype(str), metadata[METADATA_DATE_COLUMN]))
        child_of = {seq_id: child for child in lineage_root.children
                    for node in child.preorder() for seq_id in node.sequences}
        oldest = oldest_sequence([*lineage_root.sequences, *child_of], dates)
        oldest_child = child_of.get(oldest) if oldest is not None else None
        if oldest is None or (oldest_child is not None and oldest_child.founder_seq is None):
            raise AugurError(f"The root lineage {lineage_root.name!r} has no founder and no "
                             f"sequence of the tree has a complete sampling date to root on.")
        if oldest_child is not None and oldest_child.founder_seq is not None:
            root_sequence = oldest_child.founder_seq.id
            print(f"\nRoot lineage '{lineage_root.name}' has no founder and no sequences older "
                  f"than those of its sublineages, rooting on the founder of "
                  f"{oldest_child.name}, the lineage of the oldest sequence {oldest}")
        else:
            root_sequence = oldest
            print(f"\nRoot lineage '{lineage_root.name}' has no founder, rooting on its oldest "
                  f"sequence {root_sequence}")
    elif root_sequence is not None:
        print(f"\nRooting the root lineage '{lineage_root.name}' on {root_sequence}")

    print(f"\nBuilding subtrees, {nthreads} at a time, with {builder_description}")
    tree = stitch_subtrees(lineage_root, {**sequences, **founders}, builder, nthreads,
                           args.keep_founders, root_sequence)
    if tree is None:
        raise AugurError("Building the lineage-guided tree failed.")

    if not args.keep_founders:
        # grafting removes the founders of grafted lineages, but not that of the root
        # lineage or of lineages whose subtree is the founder alone
        for founder in [tip for tip in tree.get_terminals() if tip.name in founders]:
            tree.prune(founder)

    # every sequence placed in a lineage is a tip of the tree, and the founders only with
    # --keep-founders
    placed = {seq_id for node in lineage_root.preorder() for seq_id in node.sequences}
    tips = {tip.name for tip in tree.get_terminals()}
    missing = placed - tips
    unexpected = tips - placed - (set(founders) if args.keep_founders else set())
    if missing or unexpected:
        raise AugurError(f"The lineage-guided tree does not hold the expected sequences. "
                         f"Missing: {', '.join(sorted(missing)) or 'none'}. "
                         f"Unexpected: {', '.join(sorted(unexpected)) or 'none'}.")

    alignment_length = len(next(iter(sequences.values())).seq)
    threshold = args.collapse_threshold / alignment_length
    n_collapsed = collapse_short_branches(tree, threshold)
    print(f"\nCollapsed {n_collapsed} internal branches shorter than {args.collapse_threshold} "
          f"substitutions ({threshold:.2e} per site) or leading to a single child")
    # a hair above the threshold, which augur refine applies as a strict minimum
    n_lengthened = set_minimum_stem_length(tree, 1.01 * threshold)
    print(f"Lengthened the stem of {n_lengthened} lineages to {args.collapse_threshold} "
          f"substitutions, so that later steps keep them")
    tree.ladderize()
    return tree
