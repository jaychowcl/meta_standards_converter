# =============================================================================
# Authors
#
# Created by jaychowcl @ Saez-Rodriguez Group & EMBL-EBI Functional Genomics Team on May 2026
# https://github.com/jaychowcl
# https://saezlab.org
# https://www.ebi.ac.uk/about/teams/functional-genomics/
# =============================================================================
"""Explicit route settings; unknown options are never forwarded silently."""

from collections.abc import Mapping

METADATA_TARGETS = frozenset({"json", "magetab", "tsv", "csv"})
METADATA_INPUTS = frozenset({
    "geo_accession", "ae_accession", "sra_accession", "ena_accession",
    "geo_xml", "geo_archive", "sra_xml", "ena_xml", "magetab",
    "json", "miniml", "atlas", "curator",
})
TARGETS = METADATA_TARGETS | {"h5ad", "obs"}


EXPRESSION = frozenset(
    {
        "explicit_assets",
        "asset_manifest",
        "asset_specs",
        "force_reprocess",
        "matrix_orientation",
        "pipeline",
        "genome",
        "fasta",
        "gtf",
        "gff",
        "accept_inferred_reference",
        "profile",
        "revision",
        "params_file",
        "nextflow_config",
        "work_dir",
        "resume",
        "force_memory",
        "processed_checkpoint_dir",
        "allow_invalid",
        "allow_unverified_combination",
        "replacement_profile",
    }
)
OUTPUT = {
    "json": {"aggregate"},
    "magetab": {"platform_handler", "replacement_profile", "magetab_view"},
    "tsv": {"aggregate", "allow_invalid", "replacement_profile"},
    "csv": {"aggregate", "allow_invalid", "replacement_profile"},
    "h5ad": set(EXPRESSION),
    "obs": set(EXPRESSION) | {"include_var", "include_uns"},
}
INPUT = {
    "sra_records": set(),
    "ena_records": set(),
    "geo_accession": {"remove_empty"},
    "sra_accession": {"evidence_dir"},
    "ena_accession": {"evidence_dir"},
    "ae_accession": {"sdrf_sources", "recover_trailing_blanks"},
    "magetab": {"sdrf_sources", "recover_trailing_blanks"},
    "geo_xml": {"remove_empty"},
    "geo_archive": {"remove_empty"},
    "sra_xml": set(),
    "ena_xml": set(),
    "json": set(),
    "miniml": set(),
    "atlas": set(),
    "curator": set(),
    "h5ad": set(),
    "anndata": set(),
    "matrix": {"orientation"},
    "fastq": set(),
}
for _kind in ('ena_accession', 'sra_accession', 'geo_accession', 'sra_records', 'ena_records',
              'geo_xml', 'geo_archive', 'ena_xml', 'sra_xml', 'json', 'miniml'):
    INPUT[_kind].add('selected_ids')

RUNTIME_DEFAULTS = {
    "overwrite": False,
    "fail_fast": False,
    "recursive": False,
    "allow_processing": False,
    "resource_profile": "standard",
    "resource_overrides": None,
    "insdc_default": "ena",
    "allowed_hosts": (),
    "reserved_paths": (),
    "metadata_timeout_seconds": None,
    "metadata_max_requests": None,
}
BOOLS = {
    "recover_trailing_blanks",
    "overwrite",
    "fail_fast",
    "recursive",
    "allow_processing",
    "remove_empty",
    "aggregate",
    "allow_invalid",
    "force_reprocess",
    "accept_inferred_reference",
    "resume",
    "force_memory",
    "allow_unverified_combination",
    "include_var",
    "include_uns",
}


def settings(value, allowed, label, *, partial=False):
    if value is None:
        return {}
    if not isinstance(value, Mapping):
        raise TypeError(f"{label} must be a mapping")
    unknown = set(value) - set(allowed)
    if unknown:
        raise ValueError(f'Unsupported {label}: {", ".join(sorted(map(str, unknown)))}')
    result = dict(value)
    if 'magetab_view' in result and result['magetab_view'] not in ('detailed', 'curator'):
        raise ValueError('magetab_view must be detailed or curator')
    import math
    for key in ('metadata_timeout_seconds', 'metadata_max_requests'):
        item = result.get(key)
        if item is not None and (isinstance(item, bool) or not isinstance(item, (int, float)) or not math.isfinite(item) or item <= 0 or (key == 'metadata_max_requests' and not isinstance(item, int))):
            raise ValueError(f'{key} must be positive' + (' integer' if key == 'metadata_max_requests' else ' finite seconds'))
    if "selected_ids" in result:
        ids = result["selected_ids"]
        if not isinstance(ids, (list, tuple)) or not ids or not all(isinstance(i, str) and i.strip() for i in ids):
            raise ValueError("selected_ids requires a nonempty list of sample or run identifiers")
        result["selected_ids"] = tuple(dict.fromkeys(i.strip() for i in ids))
    if "reserved_paths" in result:
        from os import PathLike
        paths = result["reserved_paths"]
        if not isinstance(paths, (list, tuple)) or not all(isinstance(p, (str, PathLike)) and str(p) for p in paths):
            raise TypeError("reserved_paths must be a list of nonempty local paths")
    for key, item in result.items():
        if key in BOOLS and not isinstance(item, bool):
            raise TypeError(f"{key} must be a boolean")
    for key in ("orientation", "matrix_orientation"):
        if key in result and result[key] not in {
            "auto",
            "genes-by-observations",
            "observations-by-genes",
        }:
            raise ValueError(f"Unsupported {key}")
    if "pipeline" in result and result["pipeline"] not in {
        "auto",
        "rnaseq",
        "scrnaseq",
    }:
        raise ValueError("Unsupported pipeline")
    if result.get("gtf") and result.get("gff"):
        raise ValueError("gtf and gff are mutually exclusive")
    if not partial and result.get("force_memory") and not result.get("resume"):
        raise ValueError("force_memory requires resume=True")
    if "insdc_default" in result and result["insdc_default"] not in {"ena", "sra"}:
        raise ValueError("insdc_default must be ena or sra")
    return result
