Integration tests for augur parse.

  $ source "$TESTDIR"/_setup.sh

Try to parse Zika sequences without specifying fields.
This should fail.

  $ ${AUGUR} parse \
  >   --sequences "$TESTDIR/parse/zika.fasta" \
  >   --output-sequences "sequences.fasta" \
  >   --output-metadata "metadata.tsv" 2>&1 | tail -1
  augur parse: error: the following arguments are required: --fields
  [2]

Parse Zika sequences into sequences and metadata.

  $ ${AUGUR} parse \
  >   --sequences "$TESTDIR/parse/zika.fasta" \
  >   --output-sequences "sequences.fasta" \
  >   --output-metadata "metadata.tsv" \
  >   --fields strain virus accession date region country division city db segment authors url title journal paper_url \
  >   --prettify-fields region country division city \
  >   --fix-dates monthfirst

  $ diff -u "$TESTDIR/parse/sequences.fasta" "sequences.fasta"
  $ diff -u "$TESTDIR/parse/metadata.tsv" "metadata.tsv"

Parse Zika sequences into sequences and metadata using a different metadata field as record id (e.g. accession)

  $ ${AUGUR} parse \
  >   --sequences "$TESTDIR/parse/zika.fasta" \
  >   --output-sequences "sequences.fasta" \
  >   --output-metadata "metadata.tsv" \
  >   --output-id-field accession \
  >   --fields strain virus accession date region country division city db segment authors url title journal paper_url \
  >   --prettify-fields region country division city \
  >   --fix-dates monthfirst

  $ diff -u "$TESTDIR/parse/sequences_other.fasta" "sequences.fasta"
  $ diff -u "$TESTDIR/parse/metadata_other.tsv" "metadata.tsv"

Try to parse Zika sequences with a misspelled field.
This should fail.

  $ ${AUGUR} parse \
  >   --sequences "$TESTDIR/parse/zika.fasta" \
  >   --output-sequences "sequences.fasta" \
  >   --output-metadata "metadata.tsv" \
  >   --output-id-field notexist \
  >   --fields strain virus accession date region country division city db segment authors url title journal paper_url \
  >   --prettify-fields region country division city \
  >   --fix-dates monthfirst
  ERROR: Output id field 'notexist' not found in fields ['strain', 'virus', 'accession', 'date', 'region', 'country', 'division', 'city', 'db', 'segment', 'authors', 'url', 'title', 'journal', 'paper_url'].
  [2]

Parse Zika sequences into sequences and metadata, preferred default ids is 'id', then 'strain', then 'name', then first field.

  $ ${AUGUR} parse \
  >   --sequences "$TESTDIR/parse/zika.fasta" \
  >   --output-sequences "sequences.fasta" \
  >   --output-metadata "metadata.tsv" \
  >   --fields id virus name date region country division city db segment authors url title journal paper_url \
  >   --prettify-fields region country division city \
  >   --fix-dates monthfirst

  $ diff -u "$TESTDIR/parse/sequences.fasta" "sequences.fasta"

Parse Zika sequences into sequences and metadata when there is no 'id' or 'strain' field.
This should use the 3rd entry in DEFAULT_ID_COLUMNS ('id', 'strain', 'name') instead.

  $ ${AUGUR} parse \
  >   --sequences "$TESTDIR/parse/zika.fasta" \
  >   --output-sequences "sequences.fasta" \
  >   --output-metadata "metadata.tsv" \
  >   --fields col1 virus name date region country division city db segment authors url title journal paper_url \
  >   --prettify-fields region country division city \
  >   --fix-dates monthfirst

  $ diff -u "$TESTDIR/parse/sequences_other.fasta" "sequences.fasta"

Parse Zika sequences into sequences and metadata when no output-id-field is provided and none of the fields match DEFAULT_ID_COLUMNS (e.g. ('id', 'strain', 'name')).
This should use the first field as the id field and the metadata should not have an extra strain or name column.

  $ ${AUGUR} parse \
  >   --sequences "$TESTDIR/parse/zika.fasta" \
  >   --output-sequences "sequences.fasta" \
  >   --output-metadata "metadata.tsv" \
  >   --fields col1 virus col3 date region country division city db segment authors url title journal paper_url \
  >   --prettify-fields region country division city \
  >   --fix-dates monthfirst

  $ diff -u "$TESTDIR/parse/sequences.fasta" "sequences.fasta"
  $ diff "$TESTDIR/parse/metadata.tsv" "metadata.tsv" | tr '>' '+' | tr '<' '-'
  1c1
  - strain\tvirus\taccession\tdate\tregion\tcountry\tdivision\tcity\tdb\tsegment\tauthors\turl\ttitle\tjournal\tpaper_url (esc)
  ---
  + col1\tvirus\tcol3\tdate\tregion\tcountry\tdivision\tcity\tdb\tsegment\tauthors\turl\ttitle\tjournal\tpaper_url (esc)
  [1]

Parse compressed Zika sequences into sequences and metadata.

  $ ${AUGUR} parse \
  >   --sequences "$TESTDIR/parse/zika.fasta.gz" \
  >   --output-sequences "sequences.fasta" \
  >   --output-metadata "metadata.tsv" \
  >   --fields strain virus accession date region country division city db segment authors url title journal paper_url \
  >   --prettify-fields region country division city \
  >   --fix-dates monthfirst

  $ diff -u "$TESTDIR/parse/sequences.fasta" "sequences.fasta"
  $ diff -u "$TESTDIR/parse/metadata.tsv" "metadata.tsv"

Error on the first duplicate.

  $ cat >data.fasta <<~~
  > >SEQ1
  > AAA
  > >SEQ1
  > AAA
  > >SEQ2
  > AAA
  > >SEQ2
  > AAA
  > ~~
  $ ${AUGUR} parse \
  >   --sequences data.fasta \
  >   --output-sequences "sequences.fasta" \
  >   --output-metadata "metadata.tsv" \
  >   --fields strain
  ERROR: Duplicate found for 'SEQ1'.
  [2]

Run without --fix-dates. The date is left unchanged.

  $ cat >data.fasta <<~~
  > >SEQ1|05/01/2020
  > AAA
  > ~~
  $ ${AUGUR} parse \
  >   --sequences data.fasta \
  >   --output-sequences "sequences.fasta" \
  >   --output-metadata "metadata.tsv" \
  >   --fields strain date

  $ cat "metadata.tsv"
  strain	date
  SEQ1	05/01/2020

Run with --fix-dates on invalid dates like "0" and "99999".
Warnings should be emitted and the original values preserved without crashing.

  $ cat >invalid_dates.fasta <<~~
  > >SEQ1|0
  > ACTG
  > >SEQ2|99999
  > ACTG
  > ~~
  $ ${AUGUR} parse \
  >   --sequences invalid_dates.fasta \
  >   --output-sequences "sequences.fasta" \
  >   --output-metadata "metadata.tsv" \
  >   --fields id date \
  >   --fix-dates dayfirst
  WARNING: unable to parse 0 as date .* (re)
  WARNING: unable to parse 99999 as date .* (re)

  $ cat "metadata.tsv"
  id	date
  SEQ1	0
  SEQ2	99999
