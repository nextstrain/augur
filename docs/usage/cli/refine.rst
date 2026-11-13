===========================
augur refine
===========================


.. contents:: Table of Contents
   :local:
   :depth: 1

Command-line arguments
======================

.. argparse::
    :module: augur
    :func: make_parser
    :prog: augur
    :path: refine

Configuration file
==================

Options can also be set using a YAML configuration file via ``--config``.
The options below are supported as top-level keys in the configuration
file. These options can be set in either the command line arguments or the
configuration file. Options marked as required in the command line
arguments must be set using one of the two approaches.

.. schema-options-table:: augur/data/schema-refine-config.json

Guides
======

See :doc:`../../faq/refine`.
