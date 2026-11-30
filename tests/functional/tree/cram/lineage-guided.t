Setup

  $ source "$TESTDIR"/_setup.sh
  $ DATA="$TESTDIR/../data/lineage-guided"

Build a lineage-guided tree with the founders in the alignment. The root lineage is
chosen automatically and, as it has no founder, the tree is rooted on its oldest
sequence.

  $ ${AUGUR} tree \
  >  --alignment "$DATA/aligned.fasta" \
  >  --lineage-guide-tree "$DATA/guide.nwk" \
  >  --metadata "$DATA/metadata.tsv" \
  >  --lineage-column clade \
  >  --output-lineages lineages.tsv \
  >  --tree-builder-args="-seed 1" \
  >  --output tree.nwk > log.txt

  $ grep -e "Root lineage" -e "sequences placed" -e "^Lineage" -e "^Building subtrees" log.txt
  Root lineage chosen automatically as the lineage containing all sequences: unassigned
    21 of 21 sequences placed, 0 dropped, 0 excluded as outside the root lineage
  Root lineage 'unassigned' has no founder, rooting on its oldest sequence old/1968
  Building subtrees, 1 at a time, with iqtree (GTR) and the arguments: --ninit 2 -n 2 --epsilon 0.05 -T AUTO --redo -seed 1
  Lineage B: subtree of 5 sequences
  Lineage A.2: subtree of 5 sequences
  Lineage A.1.1: subtree of 5 sequences
  Lineage A.1: subtree of 6 sequences
  Lineage A: subtree of 7 sequences
  Lineage unassigned: subtree of 3 sequences

The tree builder's own messages are not repeated for each subtree.

  $ grep -c "Building a tree via" log.txt
  0
  [1]

Every sequence is in the tree and the founders are not. Each lineage is a clade of the
tree, the oldest sequence is a child of the root, and there are no single child nodes.

  $ cat > check_tree.py <<'PY'
  > import sys
  > from Bio import Phylo
  > t = Phylo.read(sys.argv[1], 'newick')
  > tips = {tip.name for tip in t.get_terminals()}
  > print(len(tips), 'tips;', 'founders:', sorted(tips & {'A', 'B', 'A.1', 'A.2', 'A.1.1'}))
  > for lineage in ['A', 'A.1', 'A.1.1', 'A.2', 'B']:
  >     members = [x for x in tips if x.split('/')[0] == lineage or x.split('/')[0].startswith(lineage + '.')]
  >     assert t.common_ancestor(members).count_terminals() == len(members), lineage
  > assert all(len(node.clades) > 1 for node in t.get_nonterminals())
  > print('root children:', sorted(c.name or '-' for c in t.root.clades))
  > PY
  $ python3 check_tree.py tree.nwk
  21 tips; founders: []
  root children: ['-', 'old/1968']

The lineage of each sequence is written as a node of the guide tree.

  $ head -3 lineages.tsv
  seq_id\tlineage (esc)
  A/seq0\tA (esc)
  A/seq1\tA (esc)
  $ grep old lineages.tsv
  old/1968\tunassigned (esc)

The founders can be given separately and kept as tips. Several subtrees are built at the
same time with --nthreads.

  $ ${AUGUR} tree \
  >  --alignment "$DATA/sequences.fasta" \
  >  --lineage-founders "$DATA/founders.fasta" \
  >  --lineage-guide-tree "$DATA/guide.nwk" \
  >  --metadata "$DATA/metadata.tsv" \
  >  --lineage-column clade \
  >  --keep-founders \
  >  --nthreads 3 \
  >  --tree-builder-args="-seed 1" \
  >  --output tree_founders.nwk > log.txt

  $ grep -e "founder sequences" -e "at a time" log.txt
  Loaded 5 founder sequences
  Building subtrees, 3 at a time, with iqtree (GTR) and the arguments: --ninit 2 -n 2 --epsilon 0.05 -T AUTO --redo -seed 1
  $ python3 check_tree.py tree_founders.nwk
  26 tips; founders: ['A', 'A.1', 'A.1.1', 'A.2', 'B']
  root children: ['-', 'old/1968']
