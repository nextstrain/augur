Integration tests for augur traits using a toy zika tree with modified metadata.
To better interpret the tests, drag the files in traits/ (either tree + metadata,
or tree + traits JSON) onto https://auspice.us

  $ source "$TESTDIR"/_setup.sh

Run augur traits, with confidence, for a number of columns.
(There is a warning since we only find a single state (value) for db=genbank)

  $ ${AUGUR} traits \
  >  --metadata "$TESTDIR/traits/metadata.tsv" \
  >  --tree "$TESTDIR/traits/tree.nwk" \
  >  --columns country1 country2 country3 db \
  >  --confidence \
  >  --output-node-data "traits.json" > /dev/null
  WARNING: only one state found for discrete state reconstruction: ['genbank']

------------------------ CHECK INDIVIDUAL NODE STATES --------------------

Spot-check individual reconstructed states for country1 (all tips have values)

  $ jq -r '.nodes | to_entries[] | select(.key == "VEN/UF_1/2016" or .key == "COL/FLR_00008/2015" or .key == "INTERNAL_E" or .key == "PAN/CDC_259359_V1_V3/2015" or .key == "INTERNAL_F" or .key == "Colombia/2016/ZC204Se" or .key == "INTERNAL_G") | "\(.key) \(.value.country1)"' traits.json | sort
  COL/FLR_00008/2015 Colombia
  Colombia/2016/ZC204Se Colombia
  INTERNAL_E Colombia
  INTERNAL_F Colombia
  INTERNAL_G Colombia
  PAN/CDC_259359_V1_V3/2015 Panama
  VEN/UF_1/2016 Venezuela


Now for country2 where VEN and PAN have empty strings which are interpreted by augur traits
as an actual state to reconstruct, so we get internal nodes with an empty string reconstruction

  $ jq -r '.nodes | to_entries[] | select(.key == "VEN/UF_1/2016" or .key == "COL/FLR_00008/2015" or .key == "INTERNAL_E" or .key == "PAN/CDC_259359_V1_V3/2015" or .key == "INTERNAL_F" or .key == "Colombia/2016/ZC204Se" or .key == "INTERNAL_G") | "\(.key) \(.value.country2)"' traits.json | sort
  COL/FLR_00008/2015 Colombia
  Colombia/2016/ZC204Se Colombia
  INTERNAL_E 
  INTERNAL_F 
  INTERNAL_G Colombia
  PAN/CDC_259359_V1_V3/2015 
  VEN/UF_1/2016 

country3 where VEN and PAN have '?' characters and are thus inferred. Since the neighbouring
tips are colombia everything gets colombia

  $ jq -r '.nodes | to_entries[] | select(.key == "VEN/UF_1/2016" or .key == "COL/FLR_00008/2015" or .key == "INTERNAL_E" or .key == "PAN/CDC_259359_V1_V3/2015" or .key == "INTERNAL_F" or .key == "Colombia/2016/ZC204Se" or .key == "INTERNAL_G") | "\(.key) \(.value.country3)"' traits.json | sort
  COL/FLR_00008/2015 Colombia
  Colombia/2016/ZC204Se Colombia
  INTERNAL_E Colombia
  INTERNAL_F Colombia
  INTERNAL_G Colombia
  PAN/CDC_259359_V1_V3/2015 Colombia
  VEN/UF_1/2016 Colombia

the 'db' for all nodes is 'genbank' (and reconstructed for internal nodes)

  $ jq -r '[.nodes[].db] | unique[]' traits.json
  genbank

------------------- CONFIDENCE DOESN'T CHANGE ACTUAL VALUES ------------

Now run the same command but _without_ confidence and assert that the values are the same
(the only difference for node attrs being the absense of `*_confidence` and `*_entropy` keys)


  $ ${AUGUR} traits \
  >  --metadata "$TESTDIR/traits/metadata.tsv" \
  >  --tree "$TESTDIR/traits/tree.nwk" \
  >  --columns country1 country2 country3 db \
  >  --output-node-data "traits-no-confidence.json" > /dev/null
  WARNING: only one state found for discrete state reconstruction: ['genbank']

  $ python3 "$TESTDIR/../../scripts/diff_jsons.py" "$TESTDIR/traits/traits.json" "traits-no-confidence.json" \
  >  --exclude-regex-paths "root\['models'\]" "_confidence'\]$" "_entropy'\]$"
  {}

------------------------ REGRESSION TEST ----------------------------


Diff the output against a previous output to test if changes have caused the output to changes

  $ python3 "$TESTDIR/../../scripts/diff_jsons.py" "$TESTDIR/traits/traits.json" "traits.json" --significant-digits 2
  {}

----------------------- VARIOUS FORMS OF ENTIRELY MISSING DATA ----------------------

empty is a column where all values have empty strings. These are inferred across the tree
since "" is a valid state.

  $ ${AUGUR} traits --metadata "$TESTDIR/traits/metadata.tsv" --tree "$TESTDIR/traits/tree.nwk" \
  >  --columns empty \
  >  --output-node-data "traits-empty.json" > /dev/null
  WARNING: only one state found for discrete state reconstruction: ['']

  $ jq -r '[.nodes[].empty] | unique[]' traits-empty.json
  
The metadata has no 'missing' column, so augur traits errors (even if other requested columns exist) and no output is written.

  $ ${AUGUR} traits --metadata "$TESTDIR/traits/metadata.tsv" --tree "$TESTDIR/traits/tree.nwk" \
  >  --columns country1 missing \
  >  --output-node-data "traits-missing.json" > /dev/null
  ERROR: The following columns were not found in the metadata file '*/traits/metadata.tsv': 'missing' (glob)
  [2]

  $ test -f traits-missing.json
  [1]

All values of '?' is no information, so 'null' is exported

  $ ${AUGUR} traits --metadata "$TESTDIR/traits/metadata.tsv" --tree "$TESTDIR/traits/tree.nwk" \
  >  --columns questions \
  >  --output-node-data "traits-questions.json" > /dev/null
  WARNING: no states found for discrete state reconstruction.

  $ jq -r '[.nodes[].questions] | unique[]' traits-questions.json
  null
