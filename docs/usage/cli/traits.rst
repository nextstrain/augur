============
augur traits
============

.. contents:: Table of Contents
   :local:

----

.. argparse::
    :module: augur
    :func: make_parser
    :prog: augur
    :path: traits
        


What about missing or unknown data?
===================================


**Missing data (to be inferred)**

The ``?`` value is treated as missing and reconstructed.
For example, if you wish to infer the geographic location for a strain without metadata set ``location = ?`` and you don't know the country for a particular strain, you should set country to ``?`` in the metadata file for that strain.
This will ask ``traits`` to estimate the most likely ``location`` value for any strains where you have provided ``?``.
Strains which are in the tree but absent from the metadata file are treated the same way.

**Unknown data (to stay unknown)**

If you do not want these traits to be reconstructed (you would like it to remain clear that the ``location`` is unknown for this sample), then simply leave this field blank (empty string) in the metadata file.
Such strains are excluded from the reconstruction entirely: they contribute nothing to the inference, and they keep their empty value rather than having one inferred.
A value consisting only of whitespace is treated the same way as an empty string.
This extends to internal nodes: where every strain descending from an internal node is unknown, that node is left unknown as well, since any state inferred for it would be based on data from outside the clade entirely.

**Other values**
Note that other values commonly used to indicate missing data -- ``NA``, ``unknown``, ``-`` -- will be interpreted as valid values, and thus contribute to the reconstruction.
This may result in internal nodes (or tips with ``?``) inferred to have these values.

How good is the reconstruction?
===============================

``--cross-validation FOLDS`` asks ``traits`` to assess how well it predicts states it hasn't seen, for each of the requested ``--columns``.
The strains with a known state (i.e. neither empty nor ``?``) are partitioned into ``FOLDS`` folds, stratified by state so that each fold reflects the overall distribution of values.
Each fold in turn is then masked -- its strains are treated as if they were ``?`` -- and the reconstruction is re-run over the whole tree with the same model settings.
The model's prediction for each masked strain can then be compared against the state we actually know for it.
Every known strain is therefore held out, and scored, exactly once.
Strains which are genuinely missing or unknown in the metadata are never masked and never scored.

Results are written to a separate ``*_cross_validation.json`` alongside ``--output-node-data`` and never affect the reconstruction written there, which is always made from the real, unmasked metadata.
For each column the file records summary metrics:

* ``top_1_accuracy`` -- the fraction of held-out strains whose most probable predicted state was the true one.
* ``top_k_accuracy`` -- the fraction whose true state was among the ``top_k`` (3) most probable states.
* ``mean_log_loss`` -- the mean negative log of the probability assigned to the true state, a measure of how well calibrated the predictions are as well as how accurate. Lower is better. Probabilities below ``log_loss_floor`` (including states absent from the predicted distribution) are floored, so this is finite but bounded.
* ``predicted_missing`` -- how many strains with a known state were predicted to have no state at all.
* ``tips_with_state_absent_from_model`` -- see the caveat below.

It also records the same information per strain under ``tips``, so that accuracy can be broken down by clade or region downstream and individual examples inspected.

.. note::

    Masking a state's only known strain removes that state from the model's alphabet, so such a strain can never be predicted correctly however good the model is.
    If many of your states are represented by a single strain -- a fine-grained ``country`` column on a small build, say -- then the accuracy is capped well below 1 for reasons that say nothing about the model.
    Check ``tips_with_state_absent_from_model`` before reading much into a low accuracy, and consider cross-validating a coarser column (e.g. ``region`` rather than ``country``) as well.

Note that cross-validation runs the reconstruction ``FOLDS`` additional times per column, so a large build with many folds will take appreciably longer.
