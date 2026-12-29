Setup

  $ source "$TESTDIR"/_setup.sh

Test titer landscape fit with titers and alignment.

  $ ${AUGUR} titers landscape fit \
  >   --model-config $TESTDIR/../data/titer_landscape_config.yaml \
  >   --titers $TESTDIR/../data/titers.tsv \
  >   --group-effects-by serum_strain \
  >   --alignments $TESTDIR/../data/aa_seq_HA1.fasta \
  >   --gene-names HA1 \
  >   --seed 123 \
  >   --reference-alignments $TESTDIR/../data/titer_landscape_reference.fasta \
  >   --min-substitution-count 1 \
  >   --colinearity-threshold 0.9 \
  >   --allowed-substitution-sites $TESTDIR/../data/distance_map_ha1_head.json \
  >   --output-model full_model.json \
  >   --output-serum-potencies serum_potencies.parquet \
  >   --output-substitutions substitutions.parquet \
  >   --output-serum-substitutions serum_substitutions.parquet &> /dev/null
  $ jq 'keys' full_model.json
  [
    "bP_base",
    "bP_sigma",
    "bS_sigma",
    "potency",
    "references",
    "serum_group",
    "serum_substitution",
    "sigma",
    "substitution"
  ]

Predict titers from training data and full model JSON.

  $ ${AUGUR} titers landscape predict \
  >   --titers $TESTDIR/../data/titers.tsv \
  >   --alignments $TESTDIR/../data/aa_seq_HA1.fasta \
  >   --gene-names HA1 \
  >   --seed 123 \
  >   --max-posterior-samples 10 \
  >   --model full_model.json \
  >   --output predicted_titers.tsv
  Validating schema of 'full_model.json'...
  Predicted 272 measurements for 66 sera and 62 viruses.

Annotate antigenic advance from a tree and substitution effects.

  $ ${AUGUR} titers landscape advance \
  >   --substitution-weights substitutions.parquet \
  >   --tree $TESTDIR/../data/tree.nwk \
  >   --alignments $TESTDIR/../data/aa_seq_HA1.fasta \
  >   --gene-names HA1 \
  >   --output-node-data advance.json &> /dev/null

  $ jq -r '.substitution["HA1:189R"]' advance.json | wc -l
  \s*1 (re)
