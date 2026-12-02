Date cells in an Excel workbook can be formatted directly.

  $ export AUGUR="${AUGUR:-$TESTDIR/../../../../../bin/augur}"
  $ ${AUGUR} curate format-dates --metadata "$TESTDIR/../../data/metadata.xlsx" \
  >   --date-fields date --output-metadata formatted.tsv &&
  > cut -f1,3 formatted.tsv
  strain\tdate (esc)
  sequence_A\t2020-10-01 (esc)
  sequence_B\t2020-10-02 (esc)
  sequence_C\t2020-10-03 (esc)
