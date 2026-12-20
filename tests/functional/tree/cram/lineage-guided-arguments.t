Setup

  $ source "$TESTDIR"/_setup.sh
  $ DATA="$TESTDIR/../data/lineage-guided"

The options of lineage-guided tree building require --lineage-guide-tree.

  $ ${AUGUR} tree \
  >  --alignment "$DATA/aligned.fasta" \
  >  --metadata "$DATA/metadata.tsv" \
  >  --lineage-column clade \
  >  --keep-founders \
  >  --output tree.nwk
  ERROR: --metadata, --lineage-column, --keep-founders can only be used with --lineage-guide-tree.
  [2]

--lineage-guide-tree requires metadata with a lineage column.

  $ ${AUGUR} tree \
  >  --alignment "$DATA/aligned.fasta" \
  >  --lineage-guide-tree "$DATA/guide.nwk" \
  >  --metadata "$DATA/metadata.tsv" \
  >  --output tree.nwk
  ERROR: --lineage-guide-tree requires --metadata and --lineage-column.
  [2]

VCF alignments are not supported.

  $ ${AUGUR} tree \
  >  --alignment variants.vcf \
  >  --vcf-reference reference.fasta \
  >  --lineage-guide-tree "$DATA/guide.nwk" \
  >  --metadata "$DATA/metadata.tsv" \
  >  --lineage-column clade \
  >  --output tree.nwk
  ERROR: --lineage-guide-tree does not support VCF-format alignments.
  [2]
