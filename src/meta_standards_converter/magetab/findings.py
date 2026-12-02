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


def report(code, message, *, field, location, action, study=None, stage='projection'):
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
        'warning',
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
