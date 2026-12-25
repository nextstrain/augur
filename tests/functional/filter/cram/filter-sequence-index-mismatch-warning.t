Setup

  $ source "$TESTDIR"/_setup.sh

Create metadata covering strains A, B, and C.

  $ cat >metadata.tsv <<~~
  > strain	date
  > A	2024-01-01
  > B	2024-01-01
  > C	2024-01-01
  > ~~

Create sequence files for {A, B} and {A}.

  $ cat >sequences_ab.fasta <<~~
  > >A
  > ATCG
  > >B
  > TCGA
  > ~~

  $ cat >sequences_a.fasta <<~~
  > >A
  > ATCG
  > ~~

Create sequence index files for {A, C}, {A}, {C}, and {A, B}.

  $ cat >index_ac.tsv <<~~
  > strain	length	A	C	G	T	N	other_IUPAC	?	-	invalid_nucleotides
  > A	4	1	1	1	1	0	0	0	0	0
  > C	4	1	1	1	1	0	0	0	0	0
  > ~~

  $ cat >index_a.tsv <<~~
  > strain	length	A	C	G	T	N	other_IUPAC	?	-	invalid_nucleotides
  > A	4	1	1	1	1	0	0	0	0	0
  > ~~

  $ cat >index_c.tsv <<~~
  > strain	length	A	C	G	T	N	other_IUPAC	?	-	invalid_nucleotides
  > C	4	1	1	1	1	0	0	0	0	0
  > ~~

  $ cat >index_ab.tsv <<~~
  > strain	length	A	C	G	T	N	other_IUPAC	?	-	invalid_nucleotides
  > A	4	1	1	1	1	0	0	0	0	0
  > B	4	1	1	1	1	0	0	0	0	0
  > ~~

Partial overlap ({A, B} vs {A, C}) must emit the sequence-index mismatch warning (#1825).

  $ ${AUGUR} filter \
  >   --metadata metadata.tsv \
  >   --sequences sequences_ab.fasta \
  >   --sequence-index index_ac.tsv \
  >   --output-strains filtered_strains.txt
  WARNING: The sequence index is out of sync with the provided sequences.  Sequence-based filters may drop sequences that are present in --sequences that would have otherwise passed the filters.
  1 strain was dropped during filtering
  	1 had no sequence data
  2 strains passed all filters

Strict superset ({A, B} vs {A}) must emit the warning.

  $ ${AUGUR} filter \
  >   --metadata metadata.tsv \
  >   --sequences sequences_ab.fasta \
  >   --sequence-index index_a.tsv \
  >   --output-strains filtered_strains.txt
  WARNING: The sequence index is out of sync with the provided sequences.  Sequence-based filters may drop sequences that are present in --sequences that would have otherwise passed the filters.
  1 strain was dropped during filtering
  	1 had no sequence data
  2 strains passed all filters

Disjoint sets ({A, B} vs {C}) must emit the warning.

  $ ${AUGUR} filter \
  >   --metadata metadata.tsv \
  >   --sequences sequences_ab.fasta \
  >   --sequence-index index_c.tsv \
  >   --output-strains filtered_strains.txt
  WARNING: The sequence index is out of sync with the provided sequences.  Sequence-based filters may drop sequences that are present in --sequences that would have otherwise passed the filters.
  1 strain was dropped during filtering
  	1 had no sequence data
  2 strains passed all filters

Equal sets ({A, B} vs {A, B}) must not emit the warning.

  $ ${AUGUR} filter \
  >   --metadata metadata.tsv \
  >   --sequences sequences_ab.fasta \
  >   --sequence-index index_ab.tsv \
  >   --output-strains filtered_strains.txt
  1 strain was dropped during filtering
  	1 had no sequence data
  2 strains passed all filters

Proper subset ({A} vs {A, B}) must not emit the warning because the sequence index is a superset.

  $ ${AUGUR} filter \
  >   --metadata metadata.tsv \
  >   --sequences sequences_a.fasta \
  >   --sequence-index index_ab.tsv \
  >   --output-strains filtered_strains.txt
  2 strains were dropped during filtering
  	2 had no sequence data
  1 strain passed all filters
