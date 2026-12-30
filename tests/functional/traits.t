Integration tests for augur traits using a toy zika tree with modified metadata.
To better interpret the tests, drag the files in traits/ (either tree + metadata,
or tree + traits JSON) onto https://auspice.us

Metadata fields:
country1 - all tips with values
country2 - 2 tips have empty strings (VEN/UF_1/2016, PAN/CDC_259359_V1_V3/2015)
country3 - the 2 tips have '?' characters
country4 - the same as country 2, but with multiple spaces instead of empty strings
country5 - the same as country 2, but with a third tip (COL/FLR_00008/2015) empty so that we have an empty clade including an internal node

  $ source "$TESTDIR"/_setup.sh

Run augur traits, with confidence, for a number of columns.
(There is a warning since we only find a single state (value) for db=genbank)

  $ ${AUGUR} traits \
  >  --metadata "$TESTDIR/traits/metadata.tsv" \
  >  --tree "$TESTDIR/traits/tree.nwk" \
  >  --columns country1 country2 country3 country4 country5 db \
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


Now for country2 where VEN and PAN have empty strings. These tips are excluded from the
reconstruction entirely -- they contribute nothing to the likelihood and keep their empty
value -- so the internal nodes are reconstructed as if those tips weren't in the tree.

  $ jq -r '.nodes | to_entries[] | select(.key == "VEN/UF_1/2016" or .key == "COL/FLR_00008/2015" or .key == "INTERNAL_E" or .key == "PAN/CDC_259359_V1_V3/2015" or .key == "INTERNAL_F" or .key == "Colombia/2016/ZC204Se" or .key == "INTERNAL_G") | "\(.key) \(.value.country2)"' traits.json | sort
  COL/FLR_00008/2015 Colombia
  Colombia/2016/ZC204Se Colombia
  INTERNAL_E Colombia
  INTERNAL_F Colombia
  INTERNAL_G Colombia
  PAN/CDC_259359_V1_V3/2015 
  VEN/UF_1/2016 

Empty tips get no confidence or entropy values, as there is no inference to describe

  $ jq -r '.nodes | to_entries[] | select(.key == "VEN/UF_1/2016" or .key == "COL/FLR_00008/2015") | "\(.key) \(.value.country2_confidence) \(.value.country2_entropy)"' traits.json | sort
  COL/FLR_00008/2015 {"Colombia":1.0} -1.0000889005818* (glob)
  VEN/UF_1/2016 null null

The empty state is not part of the model's alphabet

  $ jq -c '.models.country2.alphabet | index("")' traits.json
  null

country4 is the same as country2 but the empty values are whitespace (one or more spaces)
instead of empty strings. Whitespace-only values are also considered empty, so the results
are identical.

  $ jq -S '.nodes | with_entries(.value |= {state: .country2, conf: .country2_confidence})' traits.json > country2-states.json
  $ jq -S '.nodes | with_entries(.value |= {state: .country4, conf: .country4_confidence})' traits.json > country4-states.json
  $ diff country2-states.json country4-states.json

country5 is as country2, but COL/FLR_00008/2015 is empty as well, so every tip descending
from INTERNAL_F is empty. Neither INTERNAL_E nor INTERNAL_F is reconstructed: there is no
data anywhere within that clade, and inferring a state for them would mean taking it entirely
from the rest of the tree. INTERNAL_G is still reconstructed as it subtends a tip with a value.

  $ jq -r '.nodes | to_entries[] | select(.key == "VEN/UF_1/2016" or .key == "COL/FLR_00008/2015" or .key == "INTERNAL_E" or .key == "PAN/CDC_259359_V1_V3/2015" or .key == "INTERNAL_F" or .key == "Colombia/2016/ZC204Se" or .key == "INTERNAL_G") | "\(.key) \(.value.country5)"' traits.json | sort
  COL/FLR_00008/2015 
  Colombia/2016/ZC204Se Colombia
  INTERNAL_E 
  INTERNAL_F 
  INTERNAL_G Colombia
  PAN/CDC_259359_V1_V3/2015 
  VEN/UF_1/2016 

  $ jq -r '.nodes | to_entries[] | select(.key == "INTERNAL_E" or .key == "INTERNAL_G") | "\(.key) \(.value.country5_confidence.Colombia)"' traits.json | sort
  INTERNAL_E null
  INTERNAL_G 0.73* (glob)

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
  >  --columns country1 country2 country3 country4 country5 db \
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

empty is a column where all values have empty strings. Every tip is thus excluded from the
reconstruction and there is nothing to infer, so every node (tips and internal nodes alike)
is exported with an empty value.

  $ ${AUGUR} traits --metadata "$TESTDIR/traits/metadata.tsv" --tree "$TESTDIR/traits/tree.nwk" \
  >  --columns empty \
  >  --output-node-data "traits-empty.json" > /dev/null
  WARNING: no states found for discrete state reconstruction.

  $ jq -c '[.nodes[].empty] | unique' traits-empty.json
  [""]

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

------------------------------ CROSS VALIDATION ------------------------------

Cross-validation partitions the tips with a known state into k stratified folds,
masks each fold in turn as missing data, and scores the resulting predictions
against the states we actually know. The 'region' column is used here as the
'country*' columns mostly have a single tip per country, which makes for a
degenerate test (see 'tips_with_state_absent_from_model' below).

  $ ${AUGUR} traits \
  >  --metadata "$TESTDIR/traits/metadata.tsv" \
  >  --tree "$TESTDIR/traits/tree.nwk" \
  >  --columns region \
  >  --confidence \
  >  --cross-validation 3 \
  >  --output-node-data "traits-cv.json" > /dev/null

Results are written to a separate file, not to the node data.

  $ test -f traits-cv_cross_validation.json

Every tip with a known state is held out, and therefore scored, exactly once.
The folds are stratified, so they are as near equal in size as the counts allow.

  $ jq -c '.columns.region | {folds, top_k, tips_scored, predicted_missing, tips_with_state_absent_from_model}' traits-cv_cross_validation.json
  {"folds":3,"top_k":3,"tips_scored":10,"predicted_missing":0,"tips_with_state_absent_from_model":1}

  $ jq -c '[.columns.region.tips[].fold] | group_by(.) | map(length)' traits-cv_cross_validation.json
  [4,3,3]

  $ jq -r '.columns.region.tips[].name' traits-cv_cross_validation.json | sort | uniq -d

'ZKC2/2016' is the only tip from Oceania, so masking it removes that state from
the model entirely and it cannot possibly be predicted.

  $ jq -c '.columns.region.tips[] | select(.true_state_known_elsewhere | not) | {name, true_state, probability_true_state}' traits-cv_cross_validation.json
  {"name":"ZKC2/2016","true_state":"Oceania","probability_true_state":0.0}

Tips within the well-sampled South American clade are recovered confidently.

  $ jq -c '.columns.region.tips[] | select(.name == "VEN/UF_1/2016")' traits-cv_cross_validation.json
  {"name":"VEN/UF_1/2016","fold":1,"true_state":"South America","predicted_state":"South America","top_1":true,"in_top_k":true,"probability_true_state":0.98*,"true_state_known_elsewhere":true} (glob)

Aggregate metrics summarise the above.

  $ jq -c '.columns.region | {top_1_accuracy, top_k_accuracy}' traits-cv_cross_validation.json
  {"top_1_accuracy":0.3,"top_k_accuracy":0.7}

  $ jq -c '.columns.region.mean_log_loss > 0' traits-cv_cross_validation.json
  true

Cross-validation does not change the reconstruction itself: the node data is
identical with and without it.

  $ ${AUGUR} traits \
  >  --metadata "$TESTDIR/traits/metadata.tsv" \
  >  --tree "$TESTDIR/traits/tree.nwk" \
  >  --columns region \
  >  --confidence \
  >  --output-node-data "traits-no-cv.json" > /dev/null

  $ python3 "$TESTDIR/../../scripts/diff_jsons.py" "traits-no-cv.json" "traits-cv.json"
  {}

Columns where fewer than two states are known cannot be cross-validated, and are
skipped with a warning rather than being an error.

  $ ${AUGUR} traits \
  >  --metadata "$TESTDIR/traits/metadata.tsv" \
  >  --tree "$TESTDIR/traits/tree.nwk" \
  >  --columns db questions \
  >  --cross-validation 2 \
  >  --output-node-data "traits-cv-skipped.json" > /dev/null
  WARNING: only one state found for discrete state reconstruction: ['genbank']
  WARNING: skipping cross-validation of 'db': fewer than two distinct states are known, so there is nothing to predict.
  WARNING: no states found for discrete state reconstruction.
  WARNING: skipping cross-validation of 'questions': fewer than two distinct states are known, so there is nothing to predict.

  $ jq -c '.columns' traits-cv-skipped_cross_validation.json
  {}

Fewer than two folds is an error.

  $ ${AUGUR} traits \
  >  --metadata "$TESTDIR/traits/metadata.tsv" \
  >  --tree "$TESTDIR/traits/tree.nwk" \
  >  --columns region \
  >  --cross-validation 1 \
  >  --output-node-data "traits-cv-bad.json" > /dev/null
  ERROR: --cross-validation must be 2 or more folds, but 1 was requested.
  [2]
