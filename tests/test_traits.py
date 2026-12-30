from collections import Counter
import argparse
import pytest
from augur import traits
from augur.errors import AugurError

@pytest.fixture
def branch_labels_args():
    parser = argparse.ArgumentParser(prog="augur")
    traits.register_parser(parser.add_subparsers())
    def parse(branch_labels_args):
        arg_str = f"traits --tree X --metadata Y --columns A B C {branch_labels_args}"
        args = parser.parse_args(arg_str.split(" "))
        return [args.branch_labels, args.branch_confidence]
    return parse

class TestBranchLabellerArgParsing:
    def test_no_args(self, branch_labels_args):
        column = "A"
        bl = traits.BranchLabeller(*branch_labels_args(""), column)
        assert bl.column == None

    def test_flag_labels_arg_is_invalid(self, branch_labels_args):
        column = "A"
        with pytest.raises(BaseException):
            traits.BranchLabeller(*branch_labels_args("--branch-labels"), column)

    def test_arg_for_another_column(self, branch_labels_args):
        column = "A"
        bl = traits.BranchLabeller(*branch_labels_args("--branch-labels B"), column)
        assert bl.column == None

    def test_arg_column_name_only(self, branch_labels_args):
        column = "A"
        bl = traits.BranchLabeller(*branch_labels_args("--branch-labels A"), column)
        assert bl.column == column
        assert bl.column_label == column
        assert bl._confidence_threshold == None

    def test_custom_label_name(self, branch_labels_args):
        column = "A"
        bl = traits.BranchLabeller(*branch_labels_args("--branch-labels A=jumps"), column)
        assert bl.column == column
        assert bl.column_label == "jumps"
        assert bl._confidence_threshold == None

    def test_too_many_equals_labels(self, branch_labels_args):
        column = "A"
        with pytest.raises(AugurError):
            traits.BranchLabeller(*branch_labels_args("--branch-labels A=jumps=75"), column)

    def test_confidence_arg_is_invalid(self, branch_labels_args):
        column = "A"
        with pytest.raises(BaseException):
            traits.BranchLabeller(*branch_labels_args("--branch-confidence"), column)

    def test_confidence_arg(self, branch_labels_args):
        column = "A"
        bl = traits.BranchLabeller(*branch_labels_args("--branch-labels A --branch-confidence A=75"), column)
        assert bl.column == column
        assert bl.column_label == column
        assert bl._confidence_threshold == 75

    def test_confidence_arg_for_different_column(self, branch_labels_args):
        column = "A"
        bl = traits.BranchLabeller(*branch_labels_args("--branch-labels A --branch-confidence B=75"), column)
        assert bl.column == column
        assert bl.column_label == column
        assert bl._confidence_threshold == None

    def test_non_numeric_confidence(self, branch_labels_args):
        column = "A"
        with pytest.raises(AugurError):
            traits.BranchLabeller(*branch_labels_args("--branch-labels A --branch-confidence A=foo"), column)

    def test_too_many_equals_confidence(self, branch_labels_args):
        column = "A"
        with pytest.raises(AugurError):
            traits.BranchLabeller(*branch_labels_args("--branch-labels A --branch-confidence A=B=75"), column)


class TestIsEmpty:
    @pytest.mark.parametrize("value", ["", " ", "   ", "\t", " \t "])
    def test_empty_values(self, value):
        assert traits.is_empty(value)

    @pytest.mark.parametrize("value", ["?", "NA", "unknown", "-", "Colombia", " Colombia "])
    def test_non_empty_values(self, value):
        assert not traits.is_empty(value)


class TestStratifiedFolds:
    def states(self, counts):
        """Build {tip name: state} from a {state: number of tips} mapping."""
        return {f"{state}_{i}": state for state, n in counts.items() for i in range(n)}

    def test_every_tip_assigned_exactly_once(self):
        states = self.states({"A": 7, "B": 5, "C": 1})
        partition = traits._stratified_folds(states, 3)
        assert len(partition) == 3
        assert sorted(name for fold in partition for name in fold) == sorted(states)

    def test_folds_are_balanced(self):
        states = self.states({"A": 20, "B": 13, "C": 7})
        sizes = [len(fold) for fold in traits._stratified_folds(states, 5)]
        assert max(sizes) - min(sizes) <= 1

    def test_folds_are_stratified(self):
        # Each fold should see roughly the same state distribution as the whole.
        states = self.states({"A": 30, "B": 30, "C": 30})
        for fold in traits._stratified_folds(states, 3):
            counts = Counter(states[name] for name in fold)
            assert counts == {"A": 10, "B": 10, "C": 10}

    def test_singleton_states_are_spread_across_folds(self):
        # Each state has a single tip, so a naive per-state round robin would put
        # every one of them in the first fold.
        states = self.states({letter: 1 for letter in "ABCDEF"})
        sizes = [len(fold) for fold in traits._stratified_folds(states, 3)]
        assert sizes == [2, 2, 2]

    def test_fewer_tips_than_folds(self):
        partition = traits._stratified_folds(self.states({"A": 2}), 5)
        assert [len(fold) for fold in partition] == [1, 1, 0, 0, 0]

    def test_reproducible(self):
        states = self.states({"A": 11, "B": 6, "C": 3})
        assert traits._stratified_folds(states, 4) == traits._stratified_folds(states, 4)

    def test_seed_changes_partition(self):
        states = self.states({"A": 20, "B": 20})
        assert traits._stratified_folds(states, 4, seed=1) != traits._stratified_folds(states, 4, seed=2)

    def test_independent_of_metadata_order(self):
        states = self.states({"A": 9, "B": 6})
        reversed_states = dict(reversed(list(states.items())))
        assert traits._stratified_folds(states, 3) == traits._stratified_folds(reversed_states, 3)
