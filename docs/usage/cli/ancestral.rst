===============
augur ancestral
===============

.. contents::
    :local:
    :depth: 1

Command-line arguments
======================

.. argparse::
    :module: augur
    :func: make_parser
    :prog: augur
    :path: ancestral

Configuration file
==================

Options can also be set using a YAML configuration file via ``--config``.
The options below are supported as top-level keys in the configuration
file. These options can be set in either the command line arguments or the
configuration file. Options marked as required in the command line
arguments must be set using one of the two approaches.

.. schema-options-table:: augur/data/schema-ancestral-config.json

Example Node Data JSON
======================

Here's an example of the output node-data JSON where ``NODE_1`` has no
mutations compared to it's parent and ``NODE_2`` has multiple mutations.

.. code-block:: json

    {
        "nodes": {
            "NODE_1": {
                "muts": [],
                "sequence": "TCCAAACAAAGT..."
            },
            "NODE_2": {
                "muts": [
                  "A4461G",
                  "A6591G",
                  "A9184C",
                  "A10385T",
                  "T15098C"
                ],
                "sequence": "TCCAAACAAAGT..."
            }
        }
    }
