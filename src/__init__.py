"""DeepCatch source package.

The package directory is ``src`` and the importable subpackages live
under it (``src.fragmentomics`` and so on). This file makes ``src``
itself a regular package, which it was not: the distribution listed
``"src"`` in ``[tool.setuptools] packages`` while the directory had no
``__init__.py``, so an installed wheel shipped it as a namespace
directory and ``import src.fragmentomics`` behaved differently from a
checkout.
"""
