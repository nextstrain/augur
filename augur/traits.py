"""
Infer ancestral traits based on a tree.
"""

import numpy as np
from collections import defaultdict, OrderedDict, Counter
import sys
from .argparse_ import ExtendOverwriteDefault
from .errors import AugurError
from .io.file import open_file
from .io.metadata import DEFAULT_DELIMITERS, DEFAULT_ID_COLUMNS, InvalidDelimiter, read_metadata
from .utils import write_augur_json, get_json_name
TINY = 1e-12

# Cross-validation settings. These are not exposed on the command line: the
# number of folds is the only knob we offer.
CROSS_VALIDATION_TOP_K = 3
CROSS_VALIDATION_SEED = 0
# Confidence distributions only record states with a probability over 0.001 (see
# `mugration_inference`), so a true state missing from the distribution was
# assigned *at most* that much. We floor it an order of magnitude lower rather
# than at zero, which would make the log-loss infinite.
LOG_LOSS_FLOOR = 1e-4

def mugration_inference(tree=None, seq_meta=None, field='country', confidence=True,
                        missing='?', sampling_bias_correction=None, weights=None):
    """
    Infer likely ancestral states of a discrete character assuming a time reversible model.

    Parameters
    ----------
    tree : str
        name of tree file
    seq_meta : pandas.DataFrame
        meta data associated with sequences
    field : str, optional
        meta data field to use
    confidence : bool, optional
        calculate confidence values for inferences
    missing : str, optional
        character that is to be interpreted as missing data, default='?'
    sampling_bias_correction : None, optional
        factor by which the transition rate is scaled up to counter sampling bias
    weights : None, optional
        vector of equilibrium frequencies that one expects the far ancestor to be sampled from

    Returns
    -------
    T : Bio.Phylo.BaseTree.Tree
        Biophyton tree
    gtr : treetime.GTR
        GTR model
    alphabet : dict
        mapping of character states to
    """
    from treetime.wrappers import reconstruct_discrete_traits
    from Bio import Phylo

    T = Phylo.read(tree, 'newick')
    traits = {}
    unreconstructed = set() # node names excluded from reconstruction
    nodes = {n.name:n for n in T.get_terminals()}
    for name, meta in seq_meta.iterrows():
        if field not in meta or name not in nodes:
            continue
        value = meta[field]
        if is_empty(value):
            # Empty values are excluded from the reconstruction entirely: they
            # contribute nothing to the likelihood and the tip keeps its empty
            # value rather than having one inferred. (See `_set_empty_states`.)
            unreconstructed.add(name)
        elif value != missing:
            traits[name] = value
    unique_states = list(set(traits.values()))

    if len(unique_states)==0:
        print("WARNING: no states found for discrete state reconstruction.", file=sys.stderr)
        for node in T.find_clades():
            node.__setattr__(field, None)
        _set_empty_states(T, field, unreconstructed, confidence)
        return T, None, {}
    elif len(unique_states)==1:
        print("WARNING: only one state found for discrete state reconstruction:", unique_states, file=sys.stderr)
        for node in T.find_clades():
            node.__setattr__(field, unique_states[0])
        _set_empty_states(T, field, unreconstructed, confidence)
        return T, None, {}
    elif len(unique_states)<300:
        tt, letter_to_state, reverse_alphabet = \
            reconstruct_discrete_traits(T, traits, missing_data=missing,
                 sampling_bias_correction=sampling_bias_correction, weights=weights)
    else:
        print("ERROR: 300 or more distinct discrete states found. TreeTime is currently not set up to handle that many states.", file=sys.stderr)
        sys.exit(1)

    if tt is None:
        print("ERROR in discrete state reconstruction in TreeTime. Please look for errors above.", file=sys.stderr)
        sys.exit(1)

    # attach inferred states as e.g. node.region = 'africa'
    for node in tt.tree.find_clades():
        node.__setattr__(field, letter_to_state[node.cseq[0]])

    # if desired, attach entropy and confidence as e.g. node.region_entropy = 0.03
    if confidence:
        for node in tt.tree.find_clades():
            pdis = node.marginal_profile[0]
            S = -np.sum(pdis*np.log(pdis+TINY))

            marginal = [(letter_to_state[tt.gtr.alphabet[i]], pdis[i]) for i in range(len(tt.gtr.alphabet))]
            marginal.sort(key=lambda x: x[1], reverse=True) # sort on likelihoods
            # Values are defined for all demes, although many/most will be 0, so only take those over 0.1%
            marginal = [(a, b) for a, b in marginal if b > 0.001]
            conf = {a:b for a,b in marginal}
            node.__setattr__(field + "_entropy", S)
            node.__setattr__(field + "_confidence", conf)

    _set_empty_states(tt.tree, field, unreconstructed, confidence)

    return tt.tree, tt.gtr, letter_to_state


def is_empty(value):
    """
    Is this metadata value considered empty, i.e. excluded from reconstruction?
    Values consisting entirely of whitespace are considered empty.
    """
    return str(value).strip() == ""


def _stratified_folds(states, folds, seed=CROSS_VALIDATION_SEED):
    """
    Partition tip names into *folds* disjoint folds, stratified by state so that each
    fold reflects the overall distribution of states as closely as the counts allow.

    Parameters
    ----------
    states : dict
        mapping of tip name to its known state
    folds : int
        number of folds to partition into
    seed : int, optional
        seed for the (otherwise deterministic) shuffling within each state

    Returns
    -------
    list of set
        the tip names in each fold. A state with fewer members than there are folds
        will not be represented in every fold.
    """
    by_state = defaultdict(list)
    for name in sorted(states): # sorted for reproducibility
        by_state[states[name]].append(name)

    rng = np.random.default_rng(seed)
    partition = [set() for _ in range(folds)]

    # Deal each state's tips round-robin across the folds, in a random order so that
    # folds aren't correlated with the order of the metadata file. The cursor runs
    # across states rather than restarting at fold 0 for each, so that states with
    # fewer members than there are folds (in the limit, a state with a single tip)
    # are spread between folds instead of piling up in the first one. Commoner states
    # are dealt first, so the folds they balance aren't skewed by the rarer ones.
    cursor = 0
    for state in sorted(by_state, key=lambda state: (-len(by_state[state]), state)):
        names = by_state[state]
        for index in rng.permutation(len(names)):
            partition[cursor % folds].add(names[index])
            cursor += 1

    return partition


def cross_validate(tree, seq_meta, field, folds, missing='?',
                   sampling_bias_correction=None, weights=None):
    """
    Assess how well the discrete trait reconstruction predicts states it has not seen.

    Tips with a known state (i.e. neither empty nor *missing*) are partitioned into
    *folds* stratified folds. Each fold in turn is masked -- its tips are given the
    *missing* character -- and the reconstruction is re-run over the whole tree with
    the same model settings, so that the model's prediction for each held-out tip can
    be compared against its known state. Every known tip is therefore held out, and
    scored, exactly once. Tips which are genuinely missing or empty in the input are
    never masked and never scored.

    Note that this runs the reconstruction *folds* additional times for this field.

    Masking a state's only known tip removes that state from the model's alphabet, so
    such a tip can never be predicted correctly however good the model is. These are
    counted in the summary ("tips_with_state_absent_from_model") and flagged per tip
    ("true_state_known_elsewhere"), as they place a hard ceiling on the accuracy and
    should generally be excluded before reading too much into it.

    Parameters
    ----------
    tree : str
        name of tree file
    seq_meta : pandas.DataFrame
        meta data associated with sequences
    field : str
        meta data field to cross-validate
    folds : int
        number of folds to partition the known tips into
    missing : str, optional
        character that is to be interpreted as missing data, default='?'
    sampling_bias_correction : float, optional
        passed through to the reconstruction, as for the unmasked inference
    weights : numpy.ndarray, optional
        passed through to the reconstruction, as for the unmasked inference

    Returns
    -------
    dict or None
        summary metrics and per-tip results, or None if there was not enough known
        data to cross-validate
    """
    import pandas as pd
    from Bio import Phylo

    tips = {n.name for n in Phylo.read(tree, 'newick').get_terminals()}
    known = {
        name: value
        for name, value in seq_meta[field].items()
        if name in tips and not is_empty(value) and value != missing
    }

    if len(set(known.values())) < 2:
        print(f"WARNING: skipping cross-validation of {field!r}: fewer than two distinct "
              "states are known, so there is nothing to predict.", file=sys.stderr)
        return None
    if len(known) < folds:
        print(f"WARNING: skipping cross-validation of {field!r}: only {len(known)} tips have "
              f"a known state, which is fewer than the {folds} requested folds.", file=sys.stderr)
        return None

    results = []
    for fold, held_out in enumerate(_stratified_folds(known, folds)):
        if not held_out: # possible if there are fewer known tips than folds*states
            continue
        print(f"Cross-validating {field!r}: fold {fold+1} of {folds}, "
              f"masking {len(held_out)} of {len(known)} known tips.", file=sys.stdout)

        # Mask this fold by replacing its states with the missing character. Only the
        # column under test is needed, and a single-column frame keeps the (row-wise)
        # iteration in `mugration_inference` cheap.
        masked = pd.DataFrame({field: seq_meta[field]})
        masked.loc[sorted(held_out), field] = missing

        # Confidence is always requested: the predicted distribution is what we score
        # against, irrespective of whether the user asked for it in the node data.
        T, _, _ = mugration_inference(tree=tree, seq_meta=masked, field=field, confidence=True,
                                      missing=missing, weights=weights,
                                      sampling_bias_correction=sampling_bias_correction)

        # States still known to the model once this fold is masked. A held-out tip
        # whose state isn't among them cannot possibly be predicted correctly, since
        # that state is absent from the model's alphabet entirely.
        observed = {known[name] for name in known if name not in held_out}

        predicted_nodes = {n.name: n for n in T.get_terminals() if n.name in held_out}
        for name in sorted(held_out):
            node = predicted_nodes[name]
            truth = known[name]

            predicted = getattr(node, field, None)
            if predicted is None or is_empty(predicted):
                # Nothing was reconstructed for this tip, e.g. because masking left
                # the entire tree without usable states.
                predicted = None

            distribution = getattr(node, f"{field}_confidence", None)
            if not distribution:
                # No distribution is recorded when the reconstruction short-circuits
                # (zero or one state); fall back to the point estimate.
                distribution = {} if predicted is None else {predicted: 1.0}
            ranked = sorted(distribution.items(), key=lambda state: state[1], reverse=True)

            results.append({
                "name": name,
                "fold": fold,
                "true_state": truth,
                "predicted_state": predicted,
                "top_1": predicted == truth,
                "in_top_k": truth in [state for state, _ in ranked[:CROSS_VALIDATION_TOP_K]],
                "probability_true_state": float(distribution.get(truth, 0.0)),
                "true_state_known_elsewhere": truth in observed,
            })

    scored = len(results)
    log_loss = [-np.log(max(tip["probability_true_state"], LOG_LOSS_FLOOR)) for tip in results]

    return {
        "folds": folds,
        "top_k": CROSS_VALIDATION_TOP_K,
        "log_loss_floor": LOG_LOSS_FLOOR,
        "tips_scored": scored,
        "top_1_accuracy": sum(tip["top_1"] for tip in results)/scored,
        "top_k_accuracy": sum(tip["in_top_k"] for tip in results)/scored,
        "mean_log_loss": float(np.mean(log_loss)),
        "predicted_missing": sum(tip["predicted_state"] is None for tip in results),
        "tips_with_state_absent_from_model":
            sum(not tip["true_state_known_elsewhere"] for tip in results),
        "tips": results,
    }


def _set_empty_states(tree, field, unreconstructed, confidence):
    """
    Set the empty value on every node whose state is unknown, overwriting any state
    TreeTime inferred for them, and remove the associated confidence/entropy values
    (which describe an inference we are discarding).

    A node's state is unknown if it is a tip which was excluded from the reconstruction
    (i.e. an empty value) or an internal node where _every_ descendant tip was excluded.
    The latter are inferred by TreeTime, but only because marginal reconstruction
    combines the (uninformative) likelihood from the clade below with that of the rest
    of the tree above; the resulting state is thus based on no data within the clade
    itself, which is the very thing an empty value is asking us not to do.
    """
    unknown = set() # of nodes, not names, as internal nodes may be unnamed
    for node in tree.find_clades(order='postorder'):
        if node.is_terminal():
            if node.name in unreconstructed:
                unknown.add(node)
        elif all(child in unknown for child in node.clades):
            unknown.add(node)

    for node in unknown:
        node.__setattr__(field, "")
        if confidence:
            for attr in (field + "_confidence", field + "_entropy"):
                if hasattr(node, attr):
                    delattr(node, attr)


class BranchLabeller():
    """
    A class to create branch labels based on changes in *column* state.
    If the *enabled* arg is false then the user-facing methods are no-ops.
    """
    def __init__(self, labels_arg, confidence_arg, column):
        self.labels = {}

        # parse the label argument
        self.column = None
        for word in labels_arg:
            parts = word.split("=")
            if len(parts)>2:
                raise AugurError("The --branch-labels argument {labels_arg:r} is not valid (multiple equals signs in a value)") 
            if parts[0]==column:
                self.column = column
                self.column_label = parts[1] if len(parts)==2 else column

        if self.column is None:
            return

        # parse the confidence argument
        self._confidence_threshold = None
        for word in confidence_arg:
            parts = word.split("=")
            if len(parts)!=2:
                raise AugurError("The --branch-confidence argument {confidence_arg:r} is not valid (each element must be COLUMN=CONFIDENCE)") 
            if parts[0]==column:
                self._parse_confidence(parts[1])

    def _parse_confidence(self, value): # simpler than using @property
        if len(value): # an empty value indicates no confidence threshold
            try:
                self._confidence_threshold = int(value)
                assert self._confidence_threshold >=0
                assert self._confidence_threshold <=100
            except:
                raise AugurError(f"--branch-labels' confidence threshold must be an integer between 0 and 100  (column {self.column})")

    def _state(self, node):
        attr = getattr(node, self.column)
        if attr is None or is_empty(attr):
            # Tips excluded from the reconstruction (empty values) and trees
            # where nothing could be reconstructed have no state to label.
            return None
        if self._confidence_threshold is None:
            return attr
        conf = getattr(node, f"{self.column}_confidence", None)[attr]*100
        if conf > self._confidence_threshold:
            return attr
        return "uncertain"

    def process(self, node):
        if self.column is None:
            return
        node_state = self._state(node)
        if node_state is None:
            return
        if not node.up:
            self.labels[node.name] = node_state
            return
        if (parent_state:=self._state(node.up)) is None:
            return
        if parent_state != node_state:
            self.labels[node.name] = f"{parent_state} → {node_state}"
        return

    def changes(self):
        if self.column is None:
            return
        counts = Counter(self.labels.values())
        observed = defaultdict(int)
        for node_name, base_label in self.labels.items():
            if counts[base_label]==1:
                label = base_label
            else:
                observed[base_label]+=1
                label = f"{base_label} {observed[base_label]}"
            yield (self.column_label, node_name, label)

def register_parser(parent_subparsers):
    parser = parent_subparsers.add_parser("traits", help=__doc__)
    parser.add_argument('--tree', '-t', required=True, help="tree to perform trait reconstruction on")
    parser.add_argument('--metadata', required=True, metavar="FILE", help="table with metadata")
    parser.add_argument('--metadata-delimiters', default=DEFAULT_DELIMITERS, nargs="+", action=ExtendOverwriteDefault,
                        help="delimiters to accept when reading a metadata file. Only one delimiter will be inferred.")
    parser.add_argument('--metadata-id-columns', default=DEFAULT_ID_COLUMNS, nargs="+", action=ExtendOverwriteDefault,
                        help="names of possible metadata columns containing identifier information, ordered by priority. Only one ID column will be inferred.")
    parser.add_argument('--weights', required=False, help="tsv/csv table with equilibrium probabilities of discrete states")
    parser.add_argument('--columns', required=True, nargs='+', action=ExtendOverwriteDefault,
                        help='metadata fields to perform discrete reconstruction on')
    parser.add_argument('--confidence',action="store_true",
                        help='record the distribution of subleading mugration states')
    parser.add_argument('--branch-labels', nargs='+', default=[], metavar="COLUMN[=NAME]", action=ExtendOverwriteDefault,
                        help='Add branch labels where there is a change in trait inferred for that column.' \
                        ' You must supply this for each column you would like to label.' \
                        ' By default the branch label key the same as the column name, but you may customise this' \
                        ' via the COLUMN=NAME syntax.')
    parser.add_argument('--branch-confidence', nargs='+', default=[], metavar="COLUMN=CONFIDENCE", action=ExtendOverwriteDefault,
                        help='Only label state changes where the confidence percentage is above the specified value.' \
                        'Transitions to lower confidence states will be represented by a "uncertain" label.')
    parser.add_argument('--sampling-bias-correction', type=float,
                        help='a rough estimate of how many more events would have been observed'
                             ' if sequences represented an even sample. This should be'
                             ' roughly the (1-sum_i p_i^2)/(1-sum_i t_i^2), where p_i'
                             ' are the equilibrium frequencies and t_i are apparent ones.'
                             '(or rather the time spent in a particular state on the tree)')
    parser.add_argument('--cross-validation', type=int, metavar="FOLDS",
                        help='Assess how well the reconstruction predicts states it has not seen.'
                             ' Tips with a known state are partitioned into FOLDS stratified folds;'
                             ' each fold in turn is masked as missing and the reconstruction re-run,'
                             ' so that every known tip is predicted, and scored, exactly once.'
                             ' Results are written alongside --output-node-data as a separate'
                             ' *_cross_validation.json and never affect the reconstruction itself.'
                             ' Note this runs the reconstruction FOLDS additional times per column.')
    parser.add_argument('--output-node-data', type=str, help='name of JSON file to save trait inferences to')
    parser.epilog = "Note that missing data must be represented by a '?' character which will be inferred. " \
                    "Empty values (including whitespace-only values) are excluded from the reconstruction entirely and are not inferred. " \
                    "All other values are treated as valid states and will be reconstructed."
    return parser


def run(args):
    """run mugration inference

    Parameters
    ----------
    args : argparse.Namespace
        command line arguments are parsed by argparse
    """
    tree_fname = args.tree
    try:
        traits = read_metadata(
            args.metadata,
            delimiters=args.metadata_delimiters,
            id_columns=args.metadata_id_columns,

            # Read all columns as string for discrete trait analysis
            dtype="string",
        )
    except InvalidDelimiter:
        raise AugurError(
                f"Could not determine the delimiter of {args.metadata!r}. "
                f"Valid delimiters are: {args.metadata_delimiters!r}. "
                "This can be changed with --metadata-delimiters."
            )

    if args.cross_validation is not None and args.cross_validation < 2:
        raise AugurError(
            f"--cross-validation must be 2 or more folds, but {args.cross_validation} was requested."
        )

    missing_columns = [column for column in args.columns if column not in traits.columns]
    if missing_columns:
        raise AugurError(
            f"The following columns were not found in the metadata file {args.metadata!r}: "
            + ", ".join(repr(column) for column in missing_columns)
        )

    from Bio import Phylo
    T = Phylo.read(tree_fname, 'newick')
    missing_internal_node_names = [n.name is None for n in T.get_nonterminals()]
    if np.all(missing_internal_node_names):
        print("\n*** WARNING: Tree has no internal node names!", file=sys.stderr)
        print("*** Without internal node names, ancestral traits can't be linked up to the correct node later.", file=sys.stderr)
        print("*** If you want to use 'augur export' later, re-run this command with the output of 'augur refine'.", file=sys.stderr)
        print("*** If you haven't run 'augur refine', you can add node names to your tree by running:", file=sys.stderr)
        print("*** augur refine --tree %s --output-tree <filename>.nwk" % (tree_fname), file=sys.stderr)
        print("*** And use <filename>.nwk as the tree when running 'ancestral', 'translate', and 'traits'", file=sys.stderr)

    if args.weights:
        weight_dict = {c:{} for c in args.columns}
        sep = ',' if args.weights.endswith('csv') else '\t'
        with open_file(args.weights, 'r') as fh:
            for line in fh:
                if line[0]=='#':
                    continue
                name, trait, value = line.strip().split(sep)
                if name in weight_dict:
                    weight_dict[name][trait] = float(value)
        for c in weight_dict:
            if len(weight_dict[c])==0:
                weight_dict[c]=None
    else:
        weight_dict = {c:None for c in args.columns}

    mugration_states = defaultdict(dict)
    branch_states = defaultdict(lambda: defaultdict(lambda: defaultdict(dict)))
    models = defaultdict(dict)
    cross_validation = {}
    out_prefix = '.'.join(args.output_node_data.split('.')[:-1])

    from treetime import version as treetime_version
    print(f"augur traits is using TreeTime version {treetime_version}")

    for column in args.columns:
        T, gtr, alphabet = mugration_inference(tree=tree_fname, seq_meta=traits,
                                               field=column, confidence=args.confidence,
                                               sampling_bias_correction=args.sampling_bias_correction,
                                               weights=weight_dict[column])
        if T is None: # something went wrong
            continue

        branch_labeller = BranchLabeller(args.branch_labels, args.branch_confidence, column)

        for node in T.find_clades():
            mugration_states[node.name][column] = getattr(node, column)

            if args.confidence:
                confidence = getattr(node, f"{column}_confidence", None)
                if confidence is not None:
                    mugration_states[node.name][f"{column}_confidence"] = confidence

                entropy = getattr(node, f"{column}_entropy", None)
                if entropy is not None:
                    mugration_states[node.name][f"{column}_entropy"] = entropy

            branch_labeller.process(node)

        for column_name, node_name, label in branch_labeller.changes():
            branch_states[node_name]['labels'][column_name] = label

        if gtr:
            # add gtr models to json structure for export
            models[column]['rate'] = gtr.mu
            models[column]['alphabet'] = [alphabet[k] for k in sorted(alphabet.keys())]
            models[column]['equilibrium_probabilities'] = list(gtr.Pi)
            models[column]['transition_matrix'] = [list(x) for x in gtr.W]

        if gtr:
            with open_file(out_prefix+'%s.mugration_model.txt'%column, 'w') as ofile:
                ofile.write('Map from character to field name\n')
                for k,v in alphabet.items():
                    ofile.write(k+':\t'+str(v)+'\n')
                ofile.write('\n\n')

                ofile.write(str(gtr))

        if args.cross_validation:
            # Run after the real inference above so that it can't perturb it.
            metrics = cross_validate(tree=tree_fname, seq_meta=traits, field=column,
                                     folds=args.cross_validation,
                                     sampling_bias_correction=args.sampling_bias_correction,
                                     weights=weight_dict[column])
            if metrics is not None:
                cross_validation[column] = metrics

    if args.cross_validation:
        cross_validation_name = out_prefix+'_cross_validation.json'
        write_augur_json(OrderedDict([["columns", cross_validation]]), cross_validation_name)
        print("cross-validation results written to", cross_validation_name, file=sys.stdout)

    out_name = get_json_name(args, out_prefix+'_traits.json')
    json_data = OrderedDict([["models", models], ["nodes", mugration_states]])
    if branch_states:
        json_data['branches'] = branch_states
    write_augur_json(json_data, out_name)

    print("\nInferred ancestral states of discrete character using TreeTime:"
          "\n\tSagulenko et al. TreeTime: Maximum-likelihood phylodynamic analysis"
          "\n\tVirus Evolution, vol 4, https://academic.oup.com/ve/article/4/1/vex042/4794731\n", file=sys.stdout)

    print("results written to", out_name, file=sys.stdout)
