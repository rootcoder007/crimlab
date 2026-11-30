crimlab for Python
==================

Statistical toolkit for criminology and sociolegal research: the Python
package binds the compiled kernels of the R package crimlab, with the
same function names, argument names and results. Each function's page
here is its R help page: what it computes, its notation, estimator,
variance, algorithm, assumptions and references, the formulas set by
MathJax. The package imports nothing outside the standard library.

Install from PyPI, or from a clone of the repository (a C++17 compiler is
needed)::

    pip install crimlab
    pip install ./py

A first call, the relative risk of an exposure from its odds ratio:

.. doctest::

   >>> from crimlab import orrisk
   >>> r = orrisk(2, 0.1, 0.3)
   >>> round(r["rr"], 6)
   1.85248

.. toctree::
   :maxdepth: 2

   _gen/families
   _gen/notation
   _gen/proofs
   _gen/calls
   references
   _gen/changelog
   licence
