Setup

  $ source "$TESTDIR"/_setup.sh
  $ DATA="$TESTDIR/../data/lineage-guided"

Lineage calls that are not in the guide tree, such as those finer than the guide tree
or designated since it was made, are placed in their nearest enclosing lineage by
default.

  $ sed -e 's/A.1.1$/A.1.1.7/' -e 's/A.2$/A.9/' "$DATA/metadata.tsv" > metadata.tsv
  $ ${AUGUR} tree \
  >  --alignment "$DATA/aligned.fasta" \
  >  --lineage-guide-tree "$DATA/guide.nwk" \
  >  --metadata metadata.tsv \
  >  --lineage-column clade \
  >  --tree-builder-args="-seed 1" \
  >  --output tree.nwk > log.txt
  $ grep -e "enclosing" -e "placed" log.txt
    4 placed in enclosing lineage: A.9 -> A
    4 placed in enclosing lineage: A.1.1.7 -> A.1.1
    (5 founder sequences in the alignment, placed as founders)
    21 of 21 sequences placed, 0 dropped, 0 excluded as outside the root lineage

Or in the root lineage.

  $ ${AUGUR} tree \
  >  --alignment "$DATA/aligned.fasta" \
  >  --lineage-guide-tree "$DATA/guide.nwk" \
  >  --metadata metadata.tsv \
  >  --lineage-column clade \
  >  --unknown-lineage-policy root \
  >  --tree-builder-args="-seed 1" \
  >  --output tree.nwk > log.txt
  $ grep -e "root lineage:" -e "placed" log.txt
    4 placed in the root lineage: A.9 -> unassigned
    4 placed in the root lineage: A.1.1.7 -> unassigned
    (5 founder sequences in the alignment, placed as founders)
    21 of 21 sequences placed, 0 dropped, 0 excluded as outside the root lineage

Or they are dropped, which fails if more than --max-dropped-fraction of the sequences
are dropped.

  $ ${AUGUR} tree \
  >  --alignment "$DATA/aligned.fasta" \
  >  --lineage-guide-tree "$DATA/guide.nwk" \
  >  --metadata metadata.tsv \
  >  --lineage-column clade \
  >  --unknown-lineage-policy drop \
  >  --output tree.nwk > log.txt
  ERROR: More than 5.0% of the sequences were dropped. Check that --lineage-column names the column holding the lineages of the guide tree.
  [2]
  $ grep -e "DROPPED" -e "placed" log.txt
    4 DROPPED, lineage not in guide tree: A.9
    4 DROPPED, lineage not in guide tree: A.1.1.7
    (5 founder sequences in the alignment, placed as founders)
    13 of 21 sequences placed, 8 dropped, 0 excluded as outside the root lineage

A lineage without a founder sequence is an error, unless it is folded into its parent
lineage.

  $ awk '/^>/ { skip = ($0 == ">A.1") } !skip' "$DATA/aligned.fasta" > aligned.fasta
  $ ${AUGUR} tree \
  >  --alignment aligned.fasta \
  >  --lineage-guide-tree "$DATA/guide.nwk" \
  >  --metadata "$DATA/metadata.tsv" \
  >  --lineage-column clade \
  >  --output tree.nwk > /dev/null
  ERROR: Founder sequence for lineage 'A.1' not found. Use --fold-lineages-without-founder to build its sequences as part of its parent lineage.
  [2]
  $ ${AUGUR} tree \
  >  --alignment aligned.fasta \
  >  --lineage-guide-tree "$DATA/guide.nwk" \
  >  --metadata "$DATA/metadata.tsv" \
  >  --lineage-column clade \
  >  --fold-lineages-without-founder \
  >  --tree-builder-args="-seed 1" \
  >  --output tree.nwk > log.txt
  $ grep -A1 "folded" log.txt
  Lineages without a founder sequence, folded into their parent:
    A.1 -> A (4 sequences kept)
  $ python3 -c "from Bio import Phylo; print(len(Phylo.read('tree.nwk', 'newick').get_terminals()))"
  21

The lineage column has to exist in the metadata.

  $ ${AUGUR} tree \
  >  --alignment "$DATA/aligned.fasta" \
  >  --lineage-guide-tree "$DATA/guide.nwk" \
  >  --metadata "$DATA/metadata.tsv" \
  >  --lineage-column lineage \
  >  --output tree.nwk > /dev/null
  ERROR: Lineage column 'lineage' not found in the metadata. Available columns: 'date', 'clade'
  [2]
