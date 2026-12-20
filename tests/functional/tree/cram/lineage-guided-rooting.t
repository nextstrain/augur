Setup

  $ source "$TESTDIR"/_setup.sh
  $ DATA="$TESTDIR/../data/lineage-guided"

With an explicit root lineage, the sequences outside it are excluded from the tree and
the tree is rooted on the founder of the root lineage.

  $ ${AUGUR} tree \
  >  --alignment "$DATA/aligned.fasta" \
  >  --lineage-guide-tree "$DATA/guide.nwk" \
  >  --metadata "$DATA/metadata.tsv" \
  >  --lineage-column clade \
  >  --root-lineage A \
  >  --tree-builder-args="-seed 1" \
  >  --output tree.nwk > log.txt
  $ grep -e "ignoring" -e "excluded" -e "placed" log.txt
    ignoring 1 founders of lineages outside the root lineage: B
    4 excluded, outside the root lineage: B
    1 excluded, outside the root lineage: unassigned
    (4 founder sequences in the alignment, placed as founders)
    16 of 21 sequences placed, 0 dropped, 5 excluded as outside the root lineage
  $ python3 -c "from Bio import Phylo; print(sorted({t.name.split('/')[0] for t in Phylo.read('tree.nwk', 'newick').get_terminals()}))"
  ['A', 'A.1', 'A.1.1', 'A.2']

An unknown root lineage is an error.

  $ ${AUGUR} tree \
  >  --alignment "$DATA/aligned.fasta" \
  >  --lineage-guide-tree "$DATA/guide.nwk" \
  >  --metadata "$DATA/metadata.tsv" \
  >  --lineage-column clade \
  >  --root-lineage Z \
  >  --output tree.nwk > /dev/null
  ERROR: Root lineage 'Z' is not a lineage of the guide tree.
  [2]

The root lineage can be rooted on a given sequence instead of the oldest one.

  $ ${AUGUR} tree \
  >  --alignment "$DATA/aligned.fasta" \
  >  --lineage-guide-tree "$DATA/guide.nwk" \
  >  --metadata "$DATA/metadata.tsv" \
  >  --lineage-column clade \
  >  --root-sequence B \
  >  --tree-builder-args="-seed 1" \
  >  --output tree.nwk > log.txt
  $ grep "Rooting" log.txt
  Rooting the root lineage 'unassigned' on B

A sequence without metadata is dropped. Without the old sequence, the root lineage
holds only the founders of A and B. The tree is rooted on the founder of A, the lineage
of the oldest sequence, and its two halves are A and B.

  $ grep -v "^old" "$DATA/metadata.tsv" > metadata.tsv
  $ ${AUGUR} tree \
  >  --alignment "$DATA/aligned.fasta" \
  >  --lineage-guide-tree "$DATA/guide.nwk" \
  >  --metadata metadata.tsv \
  >  --lineage-column clade \
  >  --tree-builder-args="-seed 1" \
  >  --output tree.nwk > log.txt
  $ grep -e "DROPPED" -e "rooting" log.txt
    1 DROPPED, no lineage assignment (e.g. old/1968)
  Root lineage 'unassigned' has no founder and no sequences older than those of its sublineages, rooting on the founder of A, the lineage of the oldest sequence A/seq0
  $ python3 -c "from Bio import Phylo; t = Phylo.read('tree.nwk', 'newick'); print(sorted(sorted({x.name[0] for x in c.get_terminals()}) for c in t.root.clades))"
  [['A'], ['B']]

A sequence of the root lineage that is younger than those of the lineages, as an
anomalous sequence would be, does not root the tree.

  $ sed 's/1968-06-01/2030-06-01/' "$DATA/metadata.tsv" > metadata.tsv
  $ ${AUGUR} tree \
  >  --alignment "$DATA/aligned.fasta" \
  >  --lineage-guide-tree "$DATA/guide.nwk" \
  >  --metadata metadata.tsv \
  >  --lineage-column clade \
  >  --tree-builder-args="-seed 1" \
  >  --output tree.nwk > log.txt
  $ grep "rooting" log.txt
  Root lineage 'unassigned' has no founder and no sequences older than those of its sublineages, rooting on the founder of A, the lineage of the oldest sequence A/seq0

Without dates, a root lineage without founder needs a root sequence.

  $ cut -f 1,3 "$DATA/metadata.tsv" > metadata.tsv
  $ ${AUGUR} tree \
  >  --alignment "$DATA/aligned.fasta" \
  >  --lineage-guide-tree "$DATA/guide.nwk" \
  >  --metadata metadata.tsv \
  >  --lineage-column clade \
  >  --output tree.nwk > /dev/null
  ERROR: The root lineage 'unassigned' has no founder. Give an outgroup with --root-sequence or sampling dates in the 'date' column of the metadata to root on the oldest sequence of the root lineage.
  [2]
