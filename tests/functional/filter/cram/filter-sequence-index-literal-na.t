Setup

  $ source "$TESTDIR"/_setup.sh

A strain that is literally named "NA" is kept as a string when reading the sequence index, so it matches the metadata instead of being treated as missing.

  $ cat >metadata.tsv <<~~
  > strain	date
  > NA	2020-01-01
  > strain_2	2020-01-02
  > ~~

  $ cat >sequence_index.tsv <<~~
  > strain	length	A	C	G	T	N	other_IUPAC	ambiguous	invalid_nucleotides
  > NA	8	2	2	2	2	0	0	0	0
  > strain_2	4	1	1	1	1	0	0	0	0
  > ~~

  $ ${AUGUR} filter \
  >  --sequence-index sequence_index.tsv \
  >  --metadata metadata.tsv \
  >  --min-length 6 \
  >  --output-strains filtered_strains.txt
  1 strain was dropped during filtering
  \t1 was dropped because it was shorter than the minimum length of 6 when only counting valid characters (esc)
  1 strain passed all filters

  $ cat filtered_strains.txt
  NA
