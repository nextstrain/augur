"""
Infer ancestral sequences based on a tree.

The ancestral sequences are inferred using `TreeTime <https://academic.oup.com/ve/article/4/1/vex042/4794731>`_.
Each internal node gets assigned a nucleotide sequence that maximizes a
likelihood on the tree given its descendants and its parent node.
Each node then gets assigned a list of nucleotide mutations for any position
that has a mismatch between its own sequence and its parent's sequence.
The node sequences and mutations are output to a node-data JSON file.

If amino acid options are provided, the ancestral amino acid sequences for each
requested gene are inferred with the same method as the nucleotide sequences described above.
The inferred amino acid mutations will be included in the output node-data JSON
file, with the format equivalent to the output of `augur translate`.

The nucleotide and amino acid sequences are inferred separately in this command,
which can potentially result in mismatches between the nucleotide and amino
acid mutations. If you want amino acid mutations based on the inferred
nucleotide sequences, please use `augur translate`.

.. note::

    The mutation positions in the node-data JSON are one-based.
"""
from augur.argparse_ import ExtendOverwriteDefault, InputFile
import argparse
import os
from augur.errors import AugurError
import sys
import numpy as np
from Bio import SeqIO
from Bio.Phylo.BaseTree import Tree  # type: ignore[import-untyped]
from Bio.Align import MultipleSeqAlignment
from Bio.Seq import Seq
from Bio.SeqRecord import SeqRecord
from .translate import safe_translate
from .utils import parse_genes_arguments, read_tree, InvalidTreeError, write_augur_json, get_json_name, \
    genome_features_to_auspice_annotation
from .io.file import open_file
from .io.print import print_err
from .io.sequences import read_single_sequence, is_vcf as is_filename_vcf
from .io.nextclade_dataset import add_nextclade_dataset_argument, apply_nextclade_dataset
from treetime.vcf_utils import read_vcf, write_vcf
from collections import defaultdict
from .argparse_ import add_validation_arguments
from .util_support.node_data_file import NodeDataObject
from typing import cast, Any, Callable, NotRequired, TypedDict
from math import floor
from dataclasses import dataclass

VCF_Alignment = dict[str, dict[int, str]]

VCF_Metadata = dict[str, Any]

class Mutations(TypedDict):
    nodes: Any
    mask: Any # numpy.ndarray(bool)
    
class Ancestral_Reconstruction(TypedDict):
    tt: Any
    root_seq: str
    mutations: Mutations

class Nuc_Annotation(TypedDict):
    start: int
    end: int
    strand: str
    type: str

class Annotations_JSON(TypedDict):
    nuc: NotRequired[Nuc_Annotation]

class Ancestral_JSON(TypedDict):
    reference: dict[str, str]
    mask: NotRequired[str]
    annotations: Annotations_JSON
    nodes: Any

GENE_PATTERN = "%GENE"
# Nextclade's placeholder for --output-translations, accepted as an alternative to GENE_PATTERN
CDS_PATTERN = "{cds}"


def _has_gene_pattern(fname: str) -> bool:
    return GENE_PATTERN in fname or CDS_PATTERN in fname


def _gene_fname(pattern: str, gene: str) -> str:
    return pattern.replace(GENE_PATTERN, gene).replace(CDS_PATTERN, gene)
"""String pattern used for gene replacement in filenames etc"""

def _make_seq_corrector(alphabet: str) -> Callable[[str], str]:
    """Build a function that replaces invalid or fully-ambiguous characters in a
    sequence with the standard ambiguous character for the given alphabet
    ('N' for nuc, 'X' for aa).

    A character is replaced if it is either:
    - not present in TreeTime's profile_map (i.e. completely unknown), or
    - fully ambiguous (its profile has equal weight across all states)

    The standard ambiguous character itself (N/X) is kept as-is since it is
    valid and expected by downstream code such as create_mask.
    
    The corrected sequence string will be all uppercase.
    """
    from treetime.seq_utils import alphabets, profile_maps
    profile_map = profile_maps[alphabet]
    n_states = len(alphabets[alphabet])

    if alphabet == 'nuc':
        ambiguous_char = 'N'
    elif alphabet == 'aa':
        ambiguous_char = 'X'
    else:
        raise ValueError(f"Unknown alphabet: {alphabet!r}")

    # Identify characters in the profile_map that are valid and not fully
    # ambiguous (partially ambiguous IUPAC chars like R, Y are kept)
    valid = set()
    for char, profile in profile_map.items():
        if char == ambiguous_char:
            valid.add(char)
        elif sum(profile) < n_states:
            valid.add(char)
        # else: fully ambiguous non-standard char → will be replaced

    def correct(seq: str) -> str:
        seq_upper = seq.upper()
        if all(c in valid for c in seq_upper):
            return seq_upper
        return ''.join(c if c in valid else ambiguous_char for c in seq_upper)

    return correct


def correct_alignment(aln_fname: str, correct_seq: Callable[[str], str]) -> MultipleSeqAlignment:
    """Read an alignment from a FASTA file and correct sequences using the
    provided correction function (from _make_seq_corrector).

    Returns a MultipleSeqAlignment suitable for passing directly to TreeAnc.
    """
    from Bio import AlignIO
    alignment = AlignIO.read(aln_fname, 'fasta')
    corrected_records = [
        SeqRecord(Seq(correct_seq(str(record.seq))), id=record.id, description=record.description)
        for record in alignment
    ]
    return MultipleSeqAlignment(corrected_records)


def create_mask(is_vcf, tt, reference_sequence, aln):
    """
    Identify sites for which every terminal sequence is ambiguous. These sites
    will be masked to prevent rounding errors in the maximum likelihood
    inference from assigning an arbitrary nucleotide to sites at internal nodes.

    Parameters
    ----------
    is_vcf : bool
    tt : treetime.TreeTime
        instance of treetime with valid ancestral reconstruction. Unused if is_vcf.
    reference_sequence : str
        only used if is_vcf
    aln : dict
        describes variation (relative to reference) per sample. Only used if is_vcf.

    Returns
    -------
    numpy.ndarray(bool)
    """
    num_tips = len(tt.tree.get_terminals())
    ambiguous_count = np.zeros(tt.sequence_length, dtype=int)
    if is_vcf:
        variable_sites = set()
        # VCF ambiguous positions come in two forms:
        # Firstly, if VCF defines a "N" ALT and assigns it to every sample:
        for sample_data in aln.values():
            ambig_positions = []
            for pos, alt in sample_data.items():
                variable_sites.add(pos)
                if alt=='N':
                    ambig_positions.append(pos)
            # ambig_positions = [pos for pos, alt in sample_data.items() if alt=='N']
            np.add.at(ambiguous_count, ambig_positions, 1)
        # Secondly, if the VCF defines no mutations but the ref is "N":
        no_info_sites = np.array(list(reference_sequence)) == 'N'
        no_info_sites[list(variable_sites)] = False
        # and the mask is the union of these two forms
        mask = ambiguous_count==num_tips
        mask[no_info_sites] = True
    else:
        for n in tt.tree.get_terminals():
            ambiguous_count += np.array(tt.sequence(n,reconstructed=False, as_string=False)==tt.gtr.ambiguous, dtype=int)
        mask = ambiguous_count==num_tips
    return mask

def collect_mutations(tt, mask, reference_sequence=None, infer_ambiguous=False):
    """iterates of the tree and produces dictionaries with
    mutations and sequences for each node.

    If a reference sequence is provided then mutations can be collected for the
    root node. Masked positions at the root-node will be treated specially: if
    we infer ambiguity, then we report no mutations (i.e. we assume the
    reference base holds), otherwise we'll report a mutation from the <ref> to
    "N".

    Parameters
    ----------
    tt : treetime.TreeTime
        instance of treetime with valid ancestral reconstruction
    mask : numpy.ndarray(bool)
    reference_sequence : str, optional

    Returns
    -------
    dict
        dict -> <node_name> -> [mut, mut, ...] where mut is a string in the form
        <from><1-based-pos><to>
    """

    data = {}
    inc = 1 # convert python numbering to start-at-1

    # Masked positions are fully ambiguous columns where the inferred base is
    # arbitrary; skip any mutations at those positions. This matters when
    # infer_ambiguous=False because tips retain their ambiguous character while
    # internal nodes carry an inferred base, producing spurious <inferred>→N
    # transitions in n.mutations.
    for n in tt.tree.find_clades():
        data[n.name] = [a+str(int(pos)+inc)+d
                        for a,pos,d in n.mutations if not mask[int(pos)]]

    if reference_sequence:
        data[tt.tree.root.name] = []
        for pos, (root_state, tree_state) in enumerate(zip(reference_sequence, tt.sequence(tt.tree.root, reconstructed=infer_ambiguous, as_string=True))):
            if mask[pos]:
                continue
            if root_state != tree_state:
                data[tt.tree.root.name].append(f"{root_state}{pos+1}{tree_state}")

    return data

def collect_sequences(tt, mask, reference_sequence=None, infer_ambiguous=False):
    """
    Create a full sequence for every node on the tree. Masked positions will
    have the reference base if we are inferring ambiguity, or the ambiguous
    character 'N'.

    Parameters
    ----------
    tt : treetime.TreeTime
        instance of treetime with valid ancestral reconstruction
    mask : numpy.ndarray(bool)
        Mask these positions by changing them to the ambiguous nucleotide
    reference_sequence : str or None
    infer_ambiguous : bool, optional
        if true, request the reconstructed sequences from treetime, otherwise retain input ambiguities

    Returns
    -------
    dict
        dict -> <node_name> -> sequence_string
    """
    sequences = {}

    ref_mask = None

    if reference_sequence and infer_ambiguous:
        ref_mask = np.array(list(reference_sequence))[mask]

    for n in tt.tree.find_clades():
        try:
            tmp = tt.sequence(n,reconstructed=infer_ambiguous, as_string=False)
            if ref_mask is not None:
                tmp[mask] = ref_mask
            else:
                tmp[mask] = tt.gtr.ambiguous
            sequences[n.name] = "".join(tmp)
        except:
            print("No sequence available for node ",n.name)
    return sequences


def run_ancestral(
        T:Tree,
        aln: str|VCF_Alignment|MultipleSeqAlignment,
        reference_sequence:str|None=None,
        is_vcf=False,
        full_sequences=False,
        fill_overhangs=False,
        infer_ambiguous=False,
        marginal=False,
        alphabet='nuc',
        rng_seed:int|None=None
        ) -> Ancestral_Reconstruction:
    """
    ancestral nucleotide reconstruction using TreeTime
    """
    from treetime import TreeAnc
    
    tt = TreeAnc(tree=T, aln=aln, ref=reference_sequence if is_vcf else None, gtr='JC69', alphabet=alphabet,
                 fill_overhangs=fill_overhangs, verbose=1, rng_seed=rng_seed)

    # only infer ancestral sequences, leave branch length untouched
    tt.infer_ancestral_sequences(infer_gtr=True, marginal=marginal,
                                 reconstruct_tip_states=infer_ambiguous, sample_from_profile='root')

    # add reference sequence to json structure. This is the sequence with
    # respect to which mutations on the tree are defined.
    if reference_sequence:
        root_seq = reference_sequence
    else:
        root_seq = str(tt.sequence(T.root, as_string=True))

    mask = create_mask(is_vcf, tt, reference_sequence, aln)
    mutations = collect_mutations(tt, mask, reference_sequence, infer_ambiguous)
    sequences = {}
    if full_sequences:
        sequences = collect_sequences(tt, mask, reference_sequence, infer_ambiguous)

    # Combine the mutations & sequences into a single dict which downstream code
    # expects
    nodes: defaultdict[str, dict[str, Any]] = defaultdict(dict)
    for n in tt.tree.find_clades():
        name = n.name
        if name in mutations:
            nodes[name]['muts'] = mutations[name]
        if name in sequences:
            nodes[name]['sequence'] = sequences[name]

    return {'tt': tt,
            'root_seq': root_seq,
            'mutations': {"nodes": nodes, "mask": mask}}


def register_parser(parent_subparsers):
    parser = parent_subparsers.add_parser("ancestral", help=__doc__)
    parser.add_argument('--config', is_config_file_arg=True, help="config file path")

    # ----------------------------- INPUTS ----------------------------- 
    input_group = parser.add_argument_group(
        "inputs",
        "Tree and sequences to use for ancestral reconstruction"
    )
    input_group.add_argument('--tree', '-t', type=InputFile, required=True, help="prebuilt Newick")
    
    # ------------------- NUCLEOTIDE (TRANSLATION) OPTIONS ONLY ------------------------ 
    nucleotide_options_group = parser.add_argument_group(
        "nucleotide options",
        "Options to configure reconstruction of nucleotide sequences."
    )
    nucleotide_options_group.add_argument('--alignment', '-a', type=InputFile, help="alignment in FASTA or VCF format")
    nucleotide_options_exclusive_group = nucleotide_options_group.add_mutually_exclusive_group()
    nucleotide_options_exclusive_group.add_argument('--vcf-reference', type=InputFile, metavar='FASTA',
                                 help='[VCF alignment only] file of the sequence the VCF was mapped to.'
                                      ' Differences between this sequence and the inferred root will be reported as mutations on the root branch.')
    nucleotide_options_exclusive_group.add_argument('--root-sequence', type=InputFile, metavar='FASTA/GenBank',
                                 help="[FASTA alignment only] file of the sequence that is used as root for mutation calling."
                                      " Differences between this sequence and the inferred root will be reported as mutations on the root branch."
                                      " If also reconstructing AA sequences, this (nuc) sequence will be translated to form the AA root sequences unless '--aa-root-sequence'/'aa_root_sequence' is provided.")

    # ----------------------------- GLOBAL OPTIONS -----------------------------
    global_options_group = parser.add_argument_group(
        "global options",
        "Options to configure reconstruction of both nucleotide and amino acid sequences"
    )
    global_options_group.add_argument('--inference', default='joint', choices=["joint", "marginal"],
                                    help="calculate joint or marginal maximum likelihood ancestral sequence states")
    global_options_group.add_argument('--seed', type=int, help="seed for random number generation")
    ambiguous = global_options_group.add_mutually_exclusive_group()
    ambiguous.add_argument('--keep-ambiguous', action="store_true",
                                help='do not infer ambiguous states on tip sequences')
    ambiguous.add_argument('--infer-ambiguous', action="store_true", default=True,
                                help='infer ambiguous states on tip sequences and replace with most likely state')
    global_options_group.add_argument('--keep-overhangs', action="store_true", default=False,
                                help='do not infer states for gaps (-) on either side of the alignment')

    # ------------------- AMINO-ACID (TRANSLATION) OPTIONS ONLY ------------------------ 
    amino_acid_options_group = parser.add_argument_group(
        "amino acid options",
        "Options to configure reconstruction of ancestral amino acid sequences."
    )
    genes_group = amino_acid_options_group.add_mutually_exclusive_group()
    genes_group.add_argument('--genes', nargs='+', action=ExtendOverwriteDefault,
        help="gene(s) to translate. If neither this nor --genes-file is provided, all CDSs in the --annotation are used, skipping"
             " those without a --translations file. Passing a file is deprecated; use --genes-file instead.")
    genes_group.add_argument('--genes-file', type=InputFile, metavar="FILE",
        help="file containing gene(s) to translate, one per line")
    amino_acid_options_group.add_argument('--annotation', type=InputFile,
                        help='GenBank or GFF file containing the annotation. Optional if reconstructing a single gene without nuc data.')
    add_nextclade_dataset_argument(amino_acid_options_group)
    amino_acid_options_group.add_argument('--use-nextclade-gff-style', action="store_true",
                        help="Read the GFF --annotation the way Nextclade does: use CDS features (joining multi-row CDSs), fall back to"
                             " genes without CDSs, and name features via Nextclade's attribute priority (e.g. 'Name' for CDSs).")
    amino_acid_options_group.add_argument('--translations', type=str, help="Translated alignments for each CDS/Gene."
                           " If you are translating multiple genes you must specify the file name via a template"
                           f" like 'aa_sequences_%{GENE_PATTERN}.fasta' where %{GENE_PATTERN} will be replaced"
                           f" (Nextclade's {CDS_PATTERN} placeholder may be used instead of %{GENE_PATTERN})."
                           " If you are translating a single gene using a pattern is optional."
                           " Tips without a sequence (common for Nextclade translations) are treated as fully ambiguous."
                           " Currently only supported for FASTA-input.")
    amino_acid_options_group.add_argument('--report-inconsistent-translation', action="store_true",
                                help="Report where amino acid reconstruction differed from a translation of the reconstructed nuc sequence."
                                " Requires nucleotide reconstruction.")
    amino_acid_options_group.add_argument('--aa-root-sequence', type=str, metavar='FASTA',
                                 help='File(s) of the AA root sequence(s). Differences between this sequence and the inferred root will be'
                                      ' reported as mutations on the root branch for each gene. For more than one gene this must include'
                                      f' %{GENE_PATTERN} like other arguments.')

    # ----------------------------- OUTPUTS ----------------------------- 
    output_group = parser.add_argument_group(
        "outputs",
        "Outputs supported for reconstructed ancestral sequences"
    )
    output_group.add_argument('--output-node-data', type=str, help='name of JSON file to save mutations and ancestral sequences to')
    output_group.add_argument('--output-sequences', type=str, help='name of FASTA file to save ancestral nucleotide sequences to (FASTA alignments only)')
    output_group.add_argument('--output-translations', type=str, help="name of the FASTA file(s) to save ancestral amino acid sequences to. "
                        f"Specify the file name via a template like 'ancestral_aa_sequences_%{GENE_PATTERN}.fasta' where %{GENE_PATTERN} will be replaced by"
                        "the gene name.")
    output_group.add_argument('--output-vcf', type=str, help='name of output VCF file which will include ancestral seqs')

    # ----------------------------- GENERAL / MISC ----------------------------- 
    general_group = parser.add_argument_group("general",)
    add_validation_arguments(general_group)

    return parser

@dataclass()
class Mode:
    is_vcf: bool
    nuc_reconstruction: bool
    aa_reconstruction: bool = False

def validate_arguments(args: argparse.Namespace, genes: None|list[str]) -> Mode:
    """
    Check that provided arguments are compatible.
    Where possible we use argparse built-ins, but they don't cover everything we want to check.
    This checking shouldn't be used by downstream code to assume arguments exist, however by checking for
    invalid combinations up-front we can exit quickly.
    """
    mode = Mode(
        nuc_reconstruction = bool(args.alignment),
        is_vcf = is_filename_vcf(args.alignment)
    )

    # translations are run in one of two modes: multiple genes or a single gene
    # For single-genes, the annotation is optional if you are only reconstructing a single AA alignment (no nuc reconstruction)
    if any((args.annotation, args.genes, args.genes_file, args.translations, args.aa_root_sequence)):
        # The presence of ANY of these arguments means we are translating AA sequences in some form.
        if genes is None:
            # All CDSs in the annotation will be reconstructed
            if not all((args.annotation, args.translations)):
                raise AugurError("For amino acid sequence reconstruction without a list of genes, you must provide an annotation file and a path to amino acid sequences.")
        elif not len(genes):
            raise AugurError("For amino acid sequence reconstruction, you must provide a list of genes, a path to amino acid sequences, and (if multiple genes) an annotations file.")
        elif len(genes)>1 or mode.nuc_reconstruction:
            if not all((args.annotation, args.translations)):
                raise AugurError("For amino acid sequence reconstruction with multiple genes (or a single gene with nuc reconstruction), you must provide an annotation file and a path to amino acid sequences (as well as the list of genes)")
        else: # single gene, aa-only
            if not args.translations:
                raise AugurError("For amino acid sequence reconstruction you must provide a path to amino acid sequences.")
        if genes and args.translations:
            # Check up-front so that we don't fail after nucleotide reconstruction
            for gene in genes:
                _translations_fname(args.translations, gene)
        if not mode.nuc_reconstruction and args.root_sequence and args.aa_root_sequence:
            raise AugurError("--root-sequence and --aa-root-sequence can not be used together for reconstruction of only AA sequences")
        mode.aa_reconstruction = True

    if args.use_nextclade_gff_style and not args.annotation:
        raise AugurError("--use-nextclade-gff-style requires an --annotation file.")

    if not mode.nuc_reconstruction and not mode.aa_reconstruction:
        raise AugurError("Neither nucleotide nor AA reconstruction requested")

    if args.report_inconsistent_translation and (not mode.aa_reconstruction or not mode.nuc_reconstruction):
        raise AugurError("Inconsistent translation reporting requires both nuc and AA reconstructions to be done")

    if not mode.nuc_reconstruction and args.output_sequences:
        raise AugurError("You cannot output (nuc) sequences if a (nuc) alignment is not provided")

    if args.output_sequences and args.output_vcf:
        raise AugurError("Both sequence (fasta) and VCF output have been requested, but these are incompatible.")

    if mode.is_vcf and args.output_sequences:
        raise AugurError("Sequence (fasta) output has been requested but the input alignment is VCF.")

    if not mode.is_vcf and args.output_vcf:
        raise AugurError("VCF output has been requested but the input alignment is not VCF.")

    return mode


def _read_tree(fname: str) -> Tree:
    try:
        T = read_tree(fname)
    except FileNotFoundError:
        raise AugurError(f"The provided tree file {fname!r} doesn't exist")
    except InvalidTreeError as error:
        raise AugurError(error)
    # Note that a number of other errors may be thrown by `read_tree` such as Bio.Phylo.NewickIO.NewickError

    missing_internal_node_names = [n.name is None for n in T.get_nonterminals()]
    if np.all(missing_internal_node_names):
        print("\n*** WARNING: Tree has no internal node names!", file=sys.stderr)
        print("*** Without internal node names, ancestral sequences can't be linked up to the correct node later.", file=sys.stderr)
        print("*** If you want to use 'augur export' or `augur translate` later, re-run this command with the output of 'augur refine'.", file=sys.stderr)
        print("*** If you haven't run 'augur refine', you can add node names to your tree by running:", file=sys.stderr)
        print("*** augur refine --tree %s --output-tree <filename>.nwk"%(fname) , file=sys.stderr)
        print("*** And use <filename>.nwk as the tree when running 'ancestral', 'translate', and 'traits'", file=sys.stderr)
    
    return T

def _read_sequence_data(args: argparse.Namespace, is_vcf: bool) \
        -> tuple[str|None, VCF_Alignment|MultipleSeqAlignment, VCF_Metadata|None]:
    correct_nuc = _make_seq_corrector('nuc')
    if is_vcf:
        if not args.vcf_reference:
            raise AugurError("a reference Fasta is required with VCF-format alignments")
        compress_seq = read_vcf(args.alignment, args.vcf_reference)
        aln: VCF_Alignment | MultipleSeqAlignment = cast(VCF_Alignment, compress_seq['sequences'])
        ref = cast(str, compress_seq['reference'])
        vcf_metadata = cast(VCF_Metadata, compress_seq['metadata'])
    else:
        aln = correct_alignment(args.alignment, correct_nuc)
        ref = None
        vcf_metadata = None
        if args.root_sequence:
            for fmt in ['fasta', 'genbank']:
                try:
                    ref = str(read_single_sequence(args.root_sequence, format=fmt).seq).upper()
                    break
                except:
                    pass
            if ref is None:
                raise AugurError(f"could not read root sequence from {args.root_sequence}")
    if ref:
        ref = correct_nuc(ref)

    return (ref, aln, vcf_metadata)

def _to_ancestral_json(anc: Ancestral_Reconstruction) -> Ancestral_JSON:
    """Convert the results of a nucleotide ancestral reconstruction into the JSON
    format used by other augur tools"""
    root_seq = anc['root_seq']
    j: Ancestral_JSON = {
        'annotations': {
            'nuc': {'start': 1, 'end': len(root_seq), 'strand': '+', 'type': 'source'},
        },
        'reference': {'nuc': root_seq,},
        'nodes': anc['mutations']['nodes'],
    }
    if anc['mutations']['mask'] is not None:
        j['mask'] = "".join(['1' if x else '0' for x in anc["mutations"]["mask"]])
    return j

def _validate_translated_consistency(anc_seqs, aa_result, feat, gene, T, infer_ambiguous) -> None:
    """Compare the independently reconstructed AA sequences with translations
    of the reconstructed nucleotide sequences for a given gene. Reports any
    inconsistencies as warnings.

    Parameters
    ----------
    anc_seqs : Ancestral_JSON
        Contains reconstructed nucleotide sequences for all nodes.
    aa_result : Ancestral_Reconstruction
        The independent AA reconstruction for this gene.
    feat : Bio.SeqFeature.SeqFeature
        The gene feature, used to extract the nucleotide region.
    gene : str
        Gene name, for reporting.
    T : Bio.Phylo.BaseTree.Tree
        The tree (used to iterate over all nodes).
    infer_ambiguous : bool
        Whether ambiguous tip states were inferred (reconstructed).
    """
    nodes_with_differences = {'tips': 0, 'internal': 0}
    difference_counts: list[int] = []

    for node in T.find_clades():
        nuc_seq = anc_seqs['nodes'].get(node.name, {}).get('sequence')
        assert nuc_seq is not None
        nuc_translated = safe_translate(str(feat.extract(Seq(nuc_seq))))
        # re-reconstruct the inferred protein sequence since we don't store them on anc_seqs
        aa_seq = aa_result['tt'].sequence(node, as_string=True, reconstructed=infer_ambiguous)
        assert len(aa_seq)==len(nuc_translated)
    
        if nuc_translated != aa_seq:
            nodes_with_differences["tips" if node.is_terminal() else "internal"] += 1
            difference_counts.append(sum(c1!=c2 for c1,c2 in zip(nuc_translated, aa_seq)))

    if len(difference_counts) > 0:
        difference_counts.sort()
        median = difference_counts[floor(len(difference_counts)/2)]
        print(
            f"WARNING: gene {gene!r} has differences between the independently reconstructed"
            f" amino acid sequence and a translation of the reconstructed nucleotide sequence."
            f" {nodes_with_differences['tips']} terminal nodes and"
            f" {nodes_with_differences['internal']} internal nodes were different."
            f" Median residue mismatch count: {median:,}"
            f" (range: {difference_counts[0]:,} - {difference_counts[-1]:,})",
            file=sys.stderr,
        )

def construct_cds_feature(name: str, aa_len: int):
    from Bio.SeqFeature import SeqFeature, SimpleLocation
    # Note that BioPython locations use "Pythonic" coordinates: [zero-origin, half-open)
    feat = SeqFeature(
        location=SimpleLocation(0, 3*aa_len, strand=1),
        type='CDS',
        qualifiers={'gene_name': [name], 'source': ['feature']}
    )
    return feat


def _check_gene_patterns(genes: list[str], translations_fname_pattern: str, output_fname_pattern: str|None, aa_ref_fname: str|None):
    if len(genes)>1:
        if not _has_gene_pattern(translations_fname_pattern):
            raise AugurError(f"--translations must contain {GENE_PATTERN} or {CDS_PATTERN} for multiple-gene amino acid reconstructions")
        if output_fname_pattern and not _has_gene_pattern(output_fname_pattern):
            raise AugurError(f"--output-translations must contain {GENE_PATTERN} or {CDS_PATTERN} for multiple-gene amino acid reconstructions")
        if aa_ref_fname and not _has_gene_pattern(aa_ref_fname):
            raise AugurError(f"--aa-root-sequence must contain {GENE_PATTERN} or {CDS_PATTERN} for multiple-gene amino acid reconstructions")


def _nonempty_file(fname: str) -> bool:
    return os.path.isfile(fname) and os.path.getsize(fname) > 0


def _translations_fname(translations_fname_pattern: str, gene: str) -> str:
    fname = _gene_fname(translations_fname_pattern, gene)
    if not os.path.isfile(fname):
        raise AugurError(f"The translations file {fname!r} for gene {gene!r} does not exist.")
    return fname


def _add_missing_tips(aln: MultipleSeqAlignment, T: Tree, gene: str, fname: str) -> MultipleSeqAlignment:
    """
    Add fully ambiguous sequences for tips of *T* missing from *aln*. Missing
    tips are common for Nextclade translations, e.g. for sequences with poor
    coverage of the CDS. TreeTime treats them the same way, but warns in a
    way that suggests an error.
    """
    present = {record.id for record in aln}
    missing = [tip.name for tip in T.get_terminals() if tip.name not in present]
    if missing:
        examples = ", ".join(missing[:5]) + (", ..." if len(missing) > 5 else "")
        print_err(f"WARNING: {len(missing)} of {T.count_terminals()} tips have no sequence in {fname!r} and are treated as fully ambiguous for {gene!r}: {examples}")
        length = aln.get_alignment_length()
        for name in missing:
            aln.append(SeqRecord(Seq("X" * length), id=name, description=""))
    return aln


def reconstruct_translations(
    anc_seqs: None|Ancestral_JSON,
    nuc_ref: str|None,
    aa_ref_fname: str|None,
    T: Tree,
    genes: None|list[str],
    annotation_fname: str|None,
    translations_fname_pattern: str,
    infer_ambiguous: bool,
    fill_overhangs: bool,
    marginal: bool,
    rng_seed: int,
    output_fname_pattern: str|None,
    report_inconsistent_translation: bool,
    nextclade_gff: bool = False,
) -> Ancestral_JSON:
    correct_aa = _make_seq_corrector('aa')

    if genes is not None and not len(genes):
        raise AugurError("Empty list of genes provided")

    if annotation_fname is None:
        assert genes is not None and len(genes)==1 and anc_seqs is None # already checked in validate_arguments
        # This adds a duplicate read of the gene alignment - computational cost for code clarity
        gene_aln = correct_alignment(_translations_fname(translations_fname_pattern, genes[0]), correct_aa)
        features = {genes[0]: construct_cds_feature(genes[0], gene_aln.get_alignment_length())}
    else:
        ## load features (only requested features, or all if no genes were requested)
        from .io.sequences import load_features
        features = load_features(annotation_fname, genes, nextclade_gff=nextclade_gff)
        if genes is None:
            genes = [name for name in features if name != 'nuc']
            _check_gene_patterns(genes, translations_fname_pattern, output_fname_pattern, aa_ref_fname)
            # Skip CDSs without translations, e.g. because Nextclade couldn't translate them in any sequence
            without_translations = [gene for gene in genes if not _nonempty_file(_gene_fname(translations_fname_pattern, gene))]
            if without_translations:
                print_err(f"WARNING: Skipping {len(without_translations)} of {len(genes)} CDSs in {annotation_fname!r} without a (non-empty) translations file: {', '.join(without_translations)}")
                genes = [gene for gene in genes if gene not in without_translations]
            if not genes:
                raise AugurError(f"None of the CDSs in {annotation_fname!r} have a translations file matching {translations_fname_pattern!r}.")
            print(f"Reconstructing all {len(genes)} CDSs with translations: {', '.join(genes)}")
        else:
            not_found = [gene for gene in genes if gene not in features]
            if not_found:
                msg = f"Gene(s) {', '.join(not_found)} not found in {annotation_fname!r}."
                try:
                    available = [name for name in load_features(annotation_fname, nextclade_gff=nextclade_gff) if name != 'nuc']
                    msg += f" Available genes/CDSs: {', '.join(available)}"
                except AugurError:
                    pass
                raise AugurError(msg)
    _check_gene_patterns(genes, translations_fname_pattern, output_fname_pattern, aa_ref_fname)

    # anc_seqs was populated by the nucleotide reconstruction, which is optional. Create an ~empty structure if we
    # didn't run nucleotide reconstruction.
    if anc_seqs is None:
        anc_seqs = {
            "annotations": {},
            "reference": {},
            "nodes": {n.name: {} for n in T.find_clades()}
        }
    else:
        # Ensure the already-created nuc annotation coordinates match those parsed from the reference file
        assert 'nuc' in anc_seqs['annotations']
        if (features['nuc'].location.start+1 != anc_seqs['annotations']['nuc']['start'] or
            features['nuc'].location.end != anc_seqs['annotations']['nuc']['end']):
            raise AugurError(f"The 'nuc' annotation coordinates parsed from {annotation_fname!r} ({features['nuc'].location.start+1}..{features['nuc'].location.end})"
                f" don't match the provided sequence data coordinates ({anc_seqs['annotations']['nuc']['start']}..{anc_seqs['annotations']['nuc']['end']}).")

    print("Read in {} features from reference sequence file".format(len(features)))
    for gene in genes:
        print(f"Processing gene: {gene}")
        feat = features[gene]
        
        # There are various ways to provide the (optional) root-sequence
        # Preferentially we use the explicitly provided sequence (--aa-root-sequence) if provided:
        if aa_ref_fname:
            root_fname = _gene_fname(aa_ref_fname, gene) # GENE_PATTERN may not be in the filename if len(genes)==1
            reference_sequence = correct_aa(str(read_single_sequence(root_fname, format='fasta').seq).upper())
            if len(reference_sequence)!=int(len(feat)/3):
                raise AugurError(f"The provided root-sequence AA fasta for {gene} has length {len(reference_sequence):,} which doesn't match the length of the CDS {int(len(feat)/3):,} (amino acids)")
        elif nuc_ref:
            reference_sequence = correct_aa(str(feat.extract(Seq(nuc_ref)).translate()))
        else:
            reference_sequence = None
            
        aln_fname = _translations_fname(translations_fname_pattern, gene) # GENE_PATTERN may not be in the filename if len(genes)==1
        aa_aln = _add_missing_tips(correct_alignment(aln_fname, correct_aa), T, gene, aln_fname)
        aa_result = run_ancestral(T, aa_aln, reference_sequence=reference_sequence, is_vcf=False, fill_overhangs=fill_overhangs,
                                    marginal=marginal, infer_ambiguous=infer_ambiguous, alphabet='aa', rng_seed=rng_seed)
        len_translated_alignment = aa_result['tt'].data.full_length*3
        if len_translated_alignment != len(feat):
            raise AugurError(f"length of translated alignment for {gene} ({len_translated_alignment})"
                    f" does not match length of reference feature ({len(feat)})."
                    " Please make sure that the annotation matches the translations.")

        for key, node in anc_seqs['nodes'].items():
            if 'aa_muts' not in node:
                node['aa_muts'] = {}
            node['aa_muts'][gene] = aa_result['mutations']['nodes'][key]['muts']

            # Add amino acid sequences to the root node of the tree.
            if key == T.root.name:
                if "aa_sequences" not in node:
                    node["aa_sequences"] = {}

                node["aa_sequences"][gene] = aa_result['tt'].sequence(T.root, as_string=True, reconstructed=infer_ambiguous)
        
        if report_inconsistent_translation:
            _validate_translated_consistency(anc_seqs, aa_result, feat, gene, T, infer_ambiguous)

        anc_seqs['reference'][gene] = aa_result['root_seq']
        anc_seqs['annotations'].update(genome_features_to_auspice_annotation({gene: feat}, annotation_fname))

        # For each translated gene, save ancestral amino acid sequences to FASTA
        if output_fname_pattern:
            with open_file(_gene_fname(output_fname_pattern, gene), "w") as oh:
                for node in aa_result["tt"].tree.find_clades():
                    oh.write(f">{node.name}\n{aa_result['tt'].sequence(node, as_string=True, reconstructed=infer_ambiguous)}\n")

    return anc_seqs


def run(args: argparse.Namespace):
    apply_nextclade_dataset(args,
        reference="vcf_reference" if is_filename_vcf(args.alignment) else None,
        annotation="annotation" if (args.genes or args.genes_file or args.translations) else None)

    genes = parse_genes_arguments(args.genes, args.genes_file)

    mode = validate_arguments(args, genes)

    T = _read_tree(args.tree)

    import treetime
    print("\nInferred ancestral sequence states using TreeTime:"
          "\n\tSagulenko et al. TreeTime: Maximum-likelihood phylodynamic analysis"
          "\n\tVirus Evolution, vol 4, https://academic.oup.com/ve/article/4/1/vex042/4794731\n")
    print(f"augur ancestral is using TreeTime version {treetime.version}")

    # Infer ambiguous bases if the user has requested that we infer them (either
    # explicitly or by default) and the user has not explicitly requested that
    # we keep them.
    infer_ambiguous = bool(args.infer_ambiguous and not args.keep_ambiguous)
    rng_seed: int = args.seed
    fill_overhangs = not args.keep_overhangs
    marginal_inference = bool(args.inference=='marginal')
    
    # Nucleotide reconstruction is optional (we can reconstruct protein-only datasets)
    anc_seqs: None|Ancestral_JSON = None
    ref: str|None = None
    if mode.nuc_reconstruction:
        # read sequence data, correcting any invalid nucleotide states
        ref, aln, vcf_metadata = _read_sequence_data(args, mode.is_vcf)
        anc = run_ancestral(T, aln, reference_sequence=ref if ref else None, is_vcf=mode.is_vcf, fill_overhangs=fill_overhangs,
                            full_sequences=not mode.is_vcf, marginal=marginal_inference, infer_ambiguous=infer_ambiguous, alphabet='nuc',
                            rng_seed=rng_seed)
        anc_seqs = _to_ancestral_json(anc)

    if mode.aa_reconstruction:
        # For protein reconstruction by gene, read the already-translated (AA) FASTAs and reconstruct across the tree
        # Results are stored in the provided `anc_seqs` object and written to FASTA if requested
        assert not mode.is_vcf # guaranteed by validate_arguments() but good to double check
        anc_seqs = reconstruct_translations(anc_seqs, ref, args.aa_root_sequence, T, genes, args.annotation, args.translations,
            infer_ambiguous, fill_overhangs, marginal_inference, rng_seed,
            args.output_translations, args.report_inconsistent_translation,
            nextclade_gff=args.use_nextclade_gff_style)
    
    default_json_fname = '.'.join(args.alignment.split('.')[:-1]) + '_mutations.json' if args.alignment else None
    out_name = get_json_name(args, default_json_fname)
    # use NodeDataObject to perform validation on the file before it's written
    NodeDataObject(anc_seqs, out_name, args.validation_mode)

    write_augur_json(anc_seqs, out_name)
    print("ancestral mutations written to", out_name, file=sys.stdout)

    if args.output_sequences:
        assert mode.nuc_reconstruction and not mode.is_vcf
        records = [
            SeqRecord(Seq(node_data["sequence"]), id=node_name, description="")
            for node_name, node_data in anc_seqs["nodes"].items()
        ]
        with open_file(args.output_sequences, "w") as f:
            SeqIO.write(records, f, "fasta")
        print("ancestral sequences FASTA written to", args.output_sequences, file=sys.stdout)

    # output VCF including new ancestral seqs
    if args.output_vcf:
        assert mode.nuc_reconstruction and mode.is_vcf
        tree_dict = anc['tt'].get_tree_dict(keep_var_ambigs=not infer_ambiguous)
        tree_dict['metadata'] = vcf_metadata
        write_vcf(tree_dict, args.output_vcf, anc_seqs.get('mask'))
        print("Mutations, including for ancestral nodes, exported as VCF to", args.output_vcf, file=sys.stdout)

    return 0
