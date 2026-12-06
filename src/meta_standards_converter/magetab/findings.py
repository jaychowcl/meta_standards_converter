# =============================================================================
# Authors
#
# Created by jaychowcl @ Saez-Rodriguez Group & EMBL-EBI Functional Genomics Team on May 2026
# https://github.com/jaychowcl
# https://saezlab.org
# https://www.ebi.ac.uk/about/teams/functional-genomics/
# =============================================================================
"""Deliver findings from a single import or export without changing scientific tables."""

from contextlib import contextmanager
from contextvars import ContextVar

from meta_standards_converter.converters.unified.contracts import Diagnostic
from meta_standards_converter.operational_events import redact

_sink = ContextVar('magetab_finding_sink', default=None)
_study = ContextVar('magetab_finding_study', default=(None, None))


@contextmanager
def collect_findings(destination):
    token = _sink.set((destination, set()))
    try:
        yield
    finally:
        _sink.reset(token)


@contextmanager
def study_scope(study, package_index):
    token = _study.set((study, package_index))
    try:
        yield
    finally:
        _study.reset(token)


def report(code, message, *, field, location, action, study=None, stage='projection', severity='warning'):
    """Return whether a converter collected this event, including repeated occurrences."""
    sink = _sink.get()
    if sink is None:
        return False
    destination, seen = sink
    current_study, package_index = _study.get()
    dataset = redact(study or current_study)
    field = redact(str(field))
    location = redact(str(location)) if location is not None else None
    finding = Diagnostic(
        code,
        redact(message),
        stage,
        severity,
        field=field,
        action=action,
        location=location,
        dataset_id=dataset,
        package_index=package_index,
    )
    key = (dataset, package_index, code, field, location, finding.message)
    if key not in seen:
        destination.append(finding)
        seen.add(key)
    return True


def curator_provenance(data, rows):
    """Describe converter decisions outside the scientific table."""
    extensions = data.get('extensions', {})
    def info(code, message, field, location):
        report(code, message, field=field, location=location, action='review', severity='info')

    for index, occurrence in enumerate(extensions.get('magetab', {}).get('unbound_annotations', [])):
        row, column = occurrence.get('row'), occurrence.get('column')
        if row is None and isinstance(occurrence.get('row_index'), int):
            row = occurrence['row_index'] + 1
        if column is None and isinstance(occurrence.get('column_index'), int):
            column = occurrence['column_index'] + 1
        location = f'extensions.magetab.unbound_annotations[{index}]'
        if occurrence.get('sdrf') and row and column:
            location = f"{occurrence['sdrf']} row {row}, column {column}"
        report('curator_unresolved_annotation', 'Source annotation retained with unresolved ownership.',
               field=occurrence.get('header') or 'SDRF annotation', location=location,
               action='Inspect the original cell and its recorded neighbours.')
    for record in extensions.get('insdc', {}).get('records', []):
        kind = record.get('kind')
        details = record.get('metadata', {})
        if kind == 'source_selection':
            for target, source in details.get('selections', {}).items():
                if source.get('provider') == 'ArrayExpress' and record.get('provider') != 'ArrayExpress':
                    info('curator_ae_recovery', f"ArrayExpress {source['accession']} supplied {source.get('source_field', target)}.",
                         target.rsplit('/', 1)[-1], target)
        elif kind in ('source_conflict', 'text_normalization', 'text_normalization_suggestion'):
            path = details.get('path', 'extensions.insdc.records')
            info('curator_' + kind, f"See the recorded source statements and decision at {path}.",
                 details.get('field', path.rsplit('/', 1)[-1]), path)
    for name, origin in extensions.get('msc_protocol_origins', {}).items():
        if origin in ('structural_placeholder', 'technology_inferred'):
            info('curator_inferred_protocol', f"MSC supplied {name} ({origin}).", 'Protocol REF', name)
    for row in rows:
        labels = row[1][0] if row[0] == 'SDRF File' else [row[0]]
        for label in set(labels) & {'Comment[msc_channel]', 'Comment[msc_sample]', 'Comment[MSCSourceFallback]'}:
            info('curator_msc_annotation', f"{label} carries MSC channel, sample or retrieval provenance.",
                 label, row[0])
