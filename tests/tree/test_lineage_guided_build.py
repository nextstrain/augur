import io

import pytest
from Bio import Phylo
from Bio.Seq import Seq
from Bio.SeqRecord import SeqRecord

from augur.errors import AugurError
from augur.tree.lineage_guided.build import (build_subtree, collapse_short_branches,
                                             graft_subtree, p_distance,
                                             set_minimum_stem_length)
from augur.tree.lineage_guided.guide import LineageNode


def tree(newick):
    return Phylo.read(io.StringIO(newick), 'newick')


def test_p_distance_ignores_ambiguous_sites():
    a, b = SeqRecord(Seq('ACGTN-AC')), SeqRecord(Seq('ACGAAAAT'))
    assert p_distance(a, b) == pytest.approx(2 / 6)


def test_collapse_short_branches():
    t = tree('(((a:0.01,b:0.02)u:0.003)G:0.002,(c:0.01,d:0.01)n,(e:0.1,f:0.2)z:0.000001)r;')
    assert collapse_short_branches(t, 1e-4) == 2
    # the single child node G merges into u, the short branch z is collapsed, the
    # branch n without a length is kept
    children = {c.name or c.get_terminals()[0].name: c for c in t.root.clades}
    assert set(children) == {'u', 'n', 'e', 'f'}
    assert children['u'].branch_length == pytest.approx(0.005)
    assert children['n'].branch_length is None
    assert children['e'].branch_length == pytest.approx(0.100001)


def test_collapse_moves_single_child_root_down():
    t = tree('((a:0.01,b:0.02)x:0.005)r;')
    collapse_short_branches(t, 1e-4)
    assert t.root.name == 'x' and len(t.root.clades) == 2


@pytest.mark.parametrize('keep_founders', [False, True])
def test_graft_at_founder(keep_founders):
    parent = tree('((p1:0.1,A.1:0.2):0.1,p2:0.3);')
    # a subtree as IQ-TREE gives it, rooted on the founder
    child = tree('(A.1:0.0,(c1:0.1,c2:0.1):0.05);')
    assert graft_subtree(parent, child, 'A.1', keep_founders)
    names = {tip.name for tip in parent.get_terminals()}
    assert {'c1', 'c2'} <= names
    assert ('A.1' in names) == keep_founders
    assert next(parent.find_clades(name='A.1_internal')) is not None


def test_graft_founder_alone_leaves_the_tip():
    parent = tree('(p1:0.1,A.1:0.2);')
    assert not graft_subtree(parent, tree('A.1;'), 'A.1')
    assert {tip.name for tip in parent.get_terminals()} == {'p1', 'A.1'}


def test_small_subtree_gets_branch_lengths():
    node = LineageNode('A')
    node.founder_seq = SeqRecord(Seq('AAAAAAAAAA'), id='A')
    node.sequences = ['s1']
    seqs = {'s1': SeqRecord(Seq('AAAAAAAAAT'), id='s1')}
    subtree = build_subtree(node, seqs, builder=None)
    assert subtree.root.name == 'A'
    lengths = {tip.name: tip.branch_length for tip in subtree.get_terminals()}
    assert lengths == {'A': 0.0, 's1': pytest.approx(0.1)}


def test_failed_subtree_is_an_error():
    node = LineageNode('A')
    node.founder_seq = SeqRecord(Seq('AAAAAAAAAA'), id='A')
    node.sequences = ['s1', 's2']
    seqs = {name: SeqRecord(Seq('AAAAAAAAAT'), id=name) for name in node.sequences}
    with pytest.raises(AugurError, match="lineage 'A' failed"):
        build_subtree(node, seqs, builder=lambda alignment, output: None)


def test_subtree_is_rooted_on_the_founder():
    node = LineageNode('A')
    node.founder_seq = SeqRecord(Seq('AAAAAAAAAA'), id='A')
    node.sequences = ['s1', 's2']
    seqs = {name: SeqRecord(Seq('AAAAAAAAAT'), id=name) for name in node.sequences}
    subtree = build_subtree(node, seqs, builder=lambda alignment, output: tree('((A:0.1,s1:0.1):0.1,s2:0.1);'))
    assert 'A' in [clade.name for clade in subtree.root.clades]


def test_collapse_keeps_the_stem_of_a_lineage():
    """
    A lineage whose founder sits at zero distance from its parent keeps its stem, so
    that it does not spill into the polytomy of the parent next to its sister lineages.
    """
    t = tree('((s1:0.01,((a1:0.01,a2:0.01)A.1_internal:0.000001,'
             '(b1:0.01,b2:0.01)A.2_internal:0.02)x:0.000001)B:0.1,s2:0.2);')
    assert collapse_short_branches(t, 1e-4) == 1  # only the unnamed node x
    children = {c.name or c.get_terminals()[0].name: c
                for c in next(t.find_clades(name='B')).clades}
    assert set(children) == {'s1', 'A.1_internal', 'A.2_internal'}
    # the stem is kept, with the length of the collapsed node added to it
    assert children['A.1_internal'].branch_length == pytest.approx(0.000002)
    assert {tip.name for tip in children['A.1_internal'].get_terminals()} == {'a1', 'a2'}


def test_minimum_stem_length_lengthens_only_short_lineage_stems():
    """
    augur refine prunes internal branches below a minimum, which would dissolve a
    lineage whose stem is shorter, so grafted stems are lifted to that minimum.
    """
    t = tree('((a1:0.01,a2:0.01)A.1_internal:0.0,'
             '(b1:0.01,b2:0.01)B.1_internal:0.02,(c1:0.01,c2:0.01)x:0.0)r;')
    assert set_minimum_stem_length(t, 1e-4) == 1
    lengths = {c.name: c.branch_length for c in t.root.clades}
    assert lengths['A.1_internal'] == pytest.approx(1e-4)  # lifted
    assert lengths['B.1_internal'] == pytest.approx(0.02)  # already long enough
    assert lengths['x'] == pytest.approx(0.0)              # not a lineage stem


def test_minimum_stem_length_ignores_tips():
    """A founder kept as a tip is not a grafted stem, so its branch is left alone."""
    t = tree('(A.1_internal:0.0,(b1:0.01,b2:0.01)B.1_internal:0.0)r;')
    assert set_minimum_stem_length(t, 1e-4) == 1
    assert next(t.find_clades(name='A.1_internal')).branch_length == pytest.approx(0.0)
