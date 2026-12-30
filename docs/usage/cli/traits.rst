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
