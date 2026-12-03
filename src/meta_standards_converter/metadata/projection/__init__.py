# =============================================================================
# Authors
#
# Created by jaychowcl @ Saez-Rodriguez Group & EMBL-EBI Functional Genomics Team on May 2026
# https://github.com/jaychowcl
# https://saezlab.org
# https://www.ebi.ac.uk/about/teams/functional-genomics/
# =============================================================================
from importlib import import_module
from ...distribution import metadata_distribution

_EXPORTS = {'MSCMetadataProjector': 'tabular', 'TabularMetadataProjector': 'tabular', 'TabularMetadataContext': 'tabular', 'TabularMetadataProjection': 'tabular', 'TabularProjectionError': 'tabular', 'AnnDataMetadataProjector': 'anndata', 'AnnDataMetadataProjection': 'anndata', 'MetadataProjectionContext': 'anndata', 'AnnDataProjectionError': 'anndata'}
if metadata_distribution():
    _EXPORTS = {name: module for name, module in _EXPORTS.items() if module != "anndata"}
__all__ = list(_EXPORTS)

def __getattr__(name):
    """Load an owning-package export only when requested."""
    if name not in _EXPORTS:
        raise AttributeError(name)
    value = getattr(import_module("." + _EXPORTS[name], __name__), name)
    globals()[name] = value
    return value
