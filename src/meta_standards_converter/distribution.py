# =============================================================================
# Authors
#
# Created by jaychowcl @ Saez-Rodriguez Group & EMBL-EBI Functional Genomics Team on May 2026
# https://github.com/jaychowcl
# https://saezlab.org
# https://www.ebi.ac.uk/about/teams/functional-genomics/
# =============================================================================
"""Installed converter capabilities used by the library and its entry points."""
from importlib.util import find_spec


def metadata_distribution():
    """The production installation physically omits the optional expression package."""
    return find_spec("meta_standards_converter.expression") is None
