# =============================================================================
# Authors
#
# Created by jaychowcl @ Saez-Rodriguez Group & EMBL-EBI Functional Genomics Team on May 2026
# https://github.com/jaychowcl
# https://saezlab.org
# https://www.ebi.ac.uk/about/teams/functional-genomics/
# =============================================================================

from importlib import import_module
from ..distribution import metadata_distribution

_EXPORTS = {
    "Converter": "unified",
    "PreparationPolicy": "unified",
    "RuntimeOptions": "unified",
    "InputSpec": "unified",
    "ConversionBatchResult": "unified",
    "ArchiveImportResult": "archive_results",
    "StudyImportOutcome": "archive_results",
    "ENA2JSONConverter": "ena2json",
    "SRA2JSONConverter": "sra2json",
    "JSON2TSVConverter": "json2tsv",
    "JSON2H5ADConverter": "json2h5ad",
    "JSON2OBSConverter": "json2obs",
}
if metadata_distribution():
    _EXPORTS.pop("JSON2H5ADConverter")
    _EXPORTS.pop("JSON2OBSConverter")
__all__ = list(_EXPORTS)


def __getattr__(name):
    """Load an owning-package export only when requested."""
    if name not in _EXPORTS:
        raise AttributeError(name)
    value = getattr(import_module("." + _EXPORTS[name], __name__), name)
    globals()[name] = value
    return value
