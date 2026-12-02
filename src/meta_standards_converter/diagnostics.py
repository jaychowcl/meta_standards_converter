# =============================================================================
# Authors
#
# Created by jaychowcl @ Saez-Rodriguez Group & EMBL-EBI Functional Genomics Team on May 2026
# https://github.com/jaychowcl
# https://saezlab.org
# https://www.ebi.ac.uk/about/teams/functional-genomics/
# =============================================================================
"""Controlled operational diagnostics, independent of console presentation.

Domain validators retain their own scientific codes. This catalogue describes
operational consequences and recovery; it never decides retry or completeness.
Optional scientific dependencies are not imported to classify their failures.
"""
import errno
import json
import re
import xml.etree.ElementTree as ET
from dataclasses import replace


CATALOGUE = {
    'missing_idf': ('The study has no available IDF.', 'Supply the original IDF as the input and its SDRF with --sdrf-source.'),
    'missing_sdrf': ('The sample table is unavailable.', 'Supply the original IDF and its matching SDRF with --sdrf-source.'),
    'ambiguous_idf': ('Several IDF files match the study.', 'Select its original IDF and the corresponding SDRF with --sdrf-source.'),
    'ambiguous_sdrf': ('Several SDRF files match the study.', 'Select the matching SDRF with --sdrf-source.'),
    'source_no_public_records': ('The archive returned no public read records.', 'Check the accession and its public release status in the archive.'),
    'invalid_accession': ('MSC did not recognise the accession.', 'Check the accession, for example SRP224376, and try again.'),
    'ambiguous_directory': ('This folder contains several possible inputs.', 'Choose the study file or specify the study and its companions with --input-manifest.'),
    'ambiguous_companion': ('Several companion files match.', 'Select the matching files explicitly. For MAGE-TAB supply the IDF and --sdrf-source.'),
    'ambiguous_bundle': ('MSC could not identify the files in this group.', 'Supply the study and its matching files using --input-manifest.'),
    'ambiguous_input': ('Several readers recognise this input.', 'Choose its format with --in-type.'),
    'explicit_type_required': ('The input format must be specified.', 'Choose the input format with --in-type.'),
    'type_mismatch': ('The selected format differs from the supplied file.', 'Check the file and use --in-type with its actual format.'),
    'unsupported_route': ('This input cannot produce the selected output.', 'Select a supported combination of --in-type and --out-type.'),
    'unsupported_input': ('MSC could not recognise the input.', 'Check the accession or supply a supported file and its --in-type.'),
    'output_cardinality': ('The output requires multiple files.', 'Choose a folder with --out for all the study files.'),
    'destination_required': ('This conversion needs an output folder.', 'Choose the folder for the study files with --out.'),
    'output_collision': ('Multiple outputs target the same path.', 'Choose a fresh output folder or distinct study filenames.'),
    'missing_companion': ('A required companion file is missing.', 'Supply the matching companion file. For MAGE-TAB use the original IDF with --sdrf-source.'),
    'invalid_receipt': ('The saved review record does not match the study.', 'Restore the matching JSON and .msc-receipt files or convert the original study again.'),
    'orientation_required': ('MSC needs the expression matrix orientation.', 'Specify which matrix axis contains the samples with --orientation.'),
    'metadata_required': ('Study metadata is required.', 'Supply the matching study metadata for this expression file.'),
    'sample_binding_required': ('The expression file is missing its sample assignment.', 'Supply the matching expression file and its sample accession with --asset or --asset-manifest.'),
    'reference_required': ('A reference is required for processing.', 'Supply the matching genome and annotation for the affected dataset.'),
    'processing_required': ('This input needs expression processing.', 'Supply a processed expression matrix or enable the required processing.'),
    'expression_no_output': ('No expression data files were written.', 'Review the affected dataset or sample below and retry that input.'),
    'missing_file': ('An input or required companion file was not found.', 'Check the input path and supply the required files.'),
    'permission_denied': ('A required file or directory is not accessible.', 'Check permissions or choose an accessible destination.'),
    'disk_full': ('Storage is full; the requested write could not finish.', 'Free disk space or choose another destination, then retry.'),
    'disk_budget_exceeded': ('The destination has insufficient disk headroom.', 'Free disk space or choose a destination with sufficient capacity.'),
    'output_exists': ('The output already exists.', 'Choose a fresh folder with --out or use --overwrite to replace the file.'),
    'invalid_json': ('The input is not valid JSON.', 'Correct the JSON syntax at the reported position and retry.'),
    'invalid_xml': ('The input is not valid XML.', 'Correct the XML syntax or obtain a fresh source file.'),
    'invalid_encoding': ('The input cannot be decoded using its required encoding.', 'Supply a correctly encoded source file.'),
    'invalid_metadata': ('Metadata failed validation.', 'Correct the reported metadata fields or regenerate from the original source.'),
    'projection_invalid': ('The requested output failed validation.', 'Correct the source annotations or projector diagnostics before exporting.'),
    'missing_optional_dependency': ('Expression conversion requires optional dependencies; install meta-standards-converter[h5ad] or use the full Docker image.', 'Install meta-standards-converter[h5ad] or use the full Docker image.'),
    'missing_runtime': ('A required processing tool or container runtime is unavailable.', 'Install and configure the required processing runtime, then retry.'),
    'processing_failed': ('Nextflow expression processing failed; see nextflow.log.', 'Inspect the processing log and correct the pipeline inputs or runtime before retrying.'),
    'processing_output_missing': ('Processing did not produce the required expression output.', 'Inspect the processing log and check the selected pipeline and inputs.'),
    'memory_limit': ('The operation exceeds the available memory budget.', 'Use a smaller input or a host with more memory; review the resource profile.'),
    'retrieval_budget_exhausted': ('Metadata retrieval exhausted the configured budget.', 'Increase the retrieval budget or supply local metadata files.'),
    'retrieval_size_limit': ('A download, archive or cache exceeds its resource limit.', 'Review the resource profile or supply a smaller local input.'),
    'unsafe_input': ('The input violates the retrieval or XML safety policy.', 'Use a trusted input satisfying the documented retrieval and XML restrictions.'),
    'cache_integrity': ('Cached data failed its integrity check.', 'Replace the affected cache entry from its original source and retry.'),
    'provider_transport_failure': ('The provider request could not complete.', 'Retry after the reported cooldown; usable partial output can be retained.'),
    'provider_http_failure': ('The provider returned an unsuccessful HTTP response.', 'Check provider availability and the reported status and retry eligibility.'),
    'provider_response_invalid': ('The provider returned malformed or incomplete metadata.', 'Retry later or supply verified local metadata.'),
    'publication_failed': ('MSC could not save the file.', 'Choose a writable output folder and use the paths listed for files already saved.'),
    'reporting_failed': ('A requested log or report could not be written.', 'Check the reporting destination; conversion artifacts already written remain available.'),
    'conversion_failed': ('An unexpected internal error stopped this operation.', 'Share the study accession and the technical details for support at the end of this run.'),
    'source_partial': ('Optional source metadata is incomplete.', 'Retain usable output; inspect the source diagnostic before retrying.'),
    'source_fallback': ('An alternative verified source supplied partial metadata.', 'Supply the original source files to restore missing source-specific metadata.'),
    'source_failed': ('Required source metadata is unavailable.', 'Check the source diagnostics or supply verified local metadata.'),
    'fallback_failed': ('The alternative source could not supply valid metadata.', 'Check both source diagnostics or supply the original IDF and SDRF files.'),
    'source_warning': ('Source metadata needs review.', 'Review the reported source condition before using the affected annotations.'),
    'metadata_warning': ('Metadata validation found a condition requiring review.', 'Review the reported field; retain explicitly sourced annotations.'),
    'projection_warning': ('Output construction found a condition requiring review.', 'Review the affected output fields and source annotations.'),
    'conversion_partial': ('Some requested conversions did not complete.', 'Retain usable artifacts and inspect the affected input diagnostics before retrying.'),
    'sample_skipped': ('A sample could not be processed.', 'Review the sample assets and resource limits, then retry that input.'),
}


class GEOArchiveFormatError(ValueError):
    """A controlled description of a rejected GEO archive structure."""


class RequestError(ValueError):
    """Explicit request validation, distinguishable from an internal ValueError."""


class ReportDestinationError(RequestError):
    """A preflight failure that names the requested log or report."""
    code = 'reporting_failed'

    def __init__(self, message, location):
        super().__init__(message)
        self.location = str(location)


class OperationalError(RuntimeError):
    """Controlled operational failure retaining a catalogue code and safe location."""
    def __init__(self, code, *, location=None):
        self.code = code
        self.location = location
        super().__init__(CATALOGUE[code][0])


def _causes(error):
    seen = set()
    while error is not None and id(error) not in seen:
        seen.add(id(error))
        yield error
        error = error.__cause__ or (None if error.__suppress_context__ else error.__context__)


def _safe_label(value):
    return re.sub(r'[^A-Za-z0-9_./:< >-]', '_', str(value))[:160]


def _frames(error):
    """Bounded locations only: never read locals, source lines or exception text."""
    causes = []
    for cause in _causes(error):
        frames = []
        tb = cause.__traceback__
        while tb is not None:
            frames.append({'module': _safe_label(tb.tb_frame.f_globals.get('__name__', 'unknown')),
                           'function': _safe_label(tb.tb_frame.f_code.co_name), 'line': tb.tb_lineno})
            frames = frames[-20:]
            tb = tb.tb_next
        causes.append({'error_type': _safe_label(type(cause).__name__), 'frames': frames})
        if len(causes) == 5:
            break
    return causes


def _classify(error, stage):
    from .converters.unified.contracts import InputError
    from .sources.errors import MetadataSourceError
    from .runtime_contracts import DiskBudgetError
    from .metadata.retrieval_budget import _BudgetExhausted
    from .miniml import MINiMLModelError
    from .miniml.codec import MINiMLCompatibilityError
    from .atlas_v1.reader import AtlasV1Error
    from .magetab.validation import MAGETabValidationError
    from .magetab.semantics import MAGETabModelError
    from .metadata.projection.tabular import TabularProjectionError
    from .metadata.projection.anndata import AnnDataProjectionError
    from .retrieval import RetrievalSecurityError, RetrievalSizeError, CacheIntegrityError
    from .xml_safety import UnsafeXMLDocumentError, XMLSizeLimitError
    import requests
    if isinstance(error, (InputError, MetadataSourceError, OperationalError, ReportDestinationError)):
        return error.code, str(error)
    if isinstance(error, GEOArchiveFormatError):
        return 'invalid_metadata', str(error)
    if isinstance(error, _BudgetExhausted): return 'retrieval_budget_exhausted', None
    if isinstance(error, (MemoryError,)): return 'memory_limit', None
    if isinstance(error, DiskBudgetError): return 'disk_budget_exceeded', None
    if isinstance(error, (RetrievalSecurityError, UnsafeXMLDocumentError)): return 'unsafe_input', None
    if isinstance(error, (RetrievalSizeError, XMLSizeLimitError)): return 'retrieval_size_limit', None
    if isinstance(error, CacheIntegrityError): return 'cache_integrity', None
    scientific = {'anndata', 'numpy', 'pandas', 'scipy', 'h5py', 'scanpy'}
    if any(isinstance(c, ImportError) and (c.name or '').split('.')[0] in scientific for c in _causes(error)):
        return 'missing_optional_dependency', None
    if isinstance(error, (MINiMLModelError, MINiMLCompatibilityError, AtlasV1Error)):
        return 'invalid_metadata', None
    if isinstance(error, MAGETabValidationError) and error.detail.get("origin") == "input":
        return "invalid_metadata", None
    if isinstance(error, (TabularProjectionError, AnnDataProjectionError, MAGETabValidationError, MAGETabModelError)):
        return 'projection_invalid', None
    if isinstance(error, json.JSONDecodeError): return 'invalid_json', None
    if isinstance(error, ET.ParseError): return 'invalid_xml', None
    if isinstance(error, UnicodeError): return 'invalid_encoding', None
    if isinstance(error, FileNotFoundError): return 'missing_file', None
    if isinstance(error, PermissionError): return 'permission_denied', None
    if isinstance(error, FileExistsError): return 'output_exists', None
    if isinstance(error, OSError) and error.errno == errno.ENOSPC: return 'disk_full', None
    if isinstance(error, requests.HTTPError): return 'provider_http_failure', None
    if isinstance(error, (requests.RequestException, TimeoutError, ConnectionError)): return 'provider_transport_failure', None
    if isinstance(error, OSError):
        return ('reporting_failed' if stage in {'report', 'logging'} else 'publication_failed'), None
    return 'conversion_failed', None


def retry_advice(envelope, retry_at):
    """Explain the next eligible attempt after a provider operation has ended."""
    from datetime import datetime, timezone
    from .runtime_contracts import RetryCategory
    if envelope.retry_category is not RetryCategory.RETRYABLE:
        return None
    if retry_at is not None:
        try:
            time = datetime.fromtimestamp(retry_at, timezone.utc).strftime("%Y-%m-%d %H:%M UTC")
        except (ValueError, OverflowError, OSError):
            pass
        else:
            return f"MSC has finished trying this archive. Retry this study on or after {time}."
    return "MSC has finished trying this archive. Retry this study later or supply the missing files."


def diagnose(error, *, stage, provider=None, item_id=None, location=None, severity='error'):
    """Describe an exception safely, sharing its existing recovery envelope."""
    from .converters.unified.contracts import Diagnostic
    from .converters.unified.outcomes import failure
    from .runtime_contracts import SafeErrorEnvelope
    from .conversion_logging import emit
    envelope, retry_at = failure(error, stage=stage, provider=provider, item_id=item_id)
    preserved = getattr(error, '_msc_preserved_diagnostic', None)
    if isinstance(preserved, Diagnostic):
        target = preserved.location
        if target in (None, 'study') and location:
            target = SafeErrorEnvelope.from_exception(error, location=location).location
        return replace(preserved, stage=stage, severity=severity, correlation_id=envelope.correlation_id,
                       provider=preserved.provider or envelope.provider or provider, location=target)
    code, message = _classify(error, stage)
    issue = next((getattr(c, '_msc_provider_issue', None) for c in _causes(error)
                  if getattr(c, '_msc_provider_issue', None) is not None), None)
    if issue is not None and code in {'invalid_json', 'invalid_xml', 'invalid_encoding', 'conversion_failed'}:
        code, message = issue.reason, None
    default, action = CATALOGUE.get(code, ('The requested operation could not complete.',
                                         'Review the reported input condition and correct it before retrying.'))
    if code.startswith('provider_'):
        action = retry_advice(envelope, retry_at) or action
    message = message or default
    from .magetab.validation import MAGETabValidationError
    detail = error.detail if isinstance(error, MAGETabValidationError) else None
    if detail:
        from .operational_events import redact
        detail = {k: redact(v) if isinstance(v, str) else v for k, v in detail.items()}
        where = [detail.get('filename') or detail['document']]
        where.extend(f'{key} {detail[key]}' for key in ('row', 'column') if key in detail)
        if detail.get('field'):
            where.append(detail['field'])
        message = ', '.join(where) + '. ' + detail['reason']
        action = ('Correct the indicated field in the supplied file and retry.' if detail['origin'] == 'input'
                  else 'MSC generated this table. Share the technical details with support.')
    if isinstance(error, json.JSONDecodeError):
        message += f' Line {error.lineno}, column {error.colno}.'
    elif isinstance(error, ET.ParseError) and getattr(error, 'position', None):
        message += f' Line {error.position[0]}, column {error.position[1]}.'
    from .xml_safety import MeasuredSizeLimit
    resource_guard = None
    if isinstance(error, MeasuredSizeLimit):
        resource_guard = dict(guard=error.guard, observed=error.observed, limit=error.limit,
                              unit="members" if error.guard == "archive_member_count" else "bytes")
        message += f" Guard {error.guard}, observed {error.observed}, limit {error.limit}."
    if isinstance(error, ET.ParseError) and getattr(error, "source_sha256", None):
        message += f" Source SHA-256 {error.source_sha256}."
    if code == 'invalid_metadata':
        from .miniml.codec import MINiMLCompatibilityError
        if isinstance(error, MINiMLCompatibilityError):
            details = [f'{_safe_label(d.code)} at {_safe_label(d.path)}' for d in error.diagnostics[:5]]
            message += ' ' + '; '.join(details)
    if stage in {'report', 'logging'}:
        message = 'MSC could not save the requested report or log. ' + message
        action = 'Check the named destination. Study files already listed are available.'
    if envelope.http_status is not None and f'HTTP {envelope.http_status}' not in message:
        message += f' HTTP {envelope.http_status}.'
    if code == 'conversion_failed' and getattr(error, '_msc_debug_recorded', None) != envelope.correlation_id:
        emit('internal_failure', level='DEBUG', correlation_id=envelope.correlation_id, causes=_frames(error))
        error._msc_debug_recorded = envelope.correlation_id
    safe_location = SafeErrorEnvelope.from_exception(error, location=getattr(error, 'location', None) or getattr(error, 'filename', None) or getattr(error, 'accession', None) or location).location
    return Diagnostic(code, message, stage, severity, action=action,
                      provider=envelope.provider, operation=issue.operation if issue else ("study_lookup" if code == "source_no_public_records" else None),
                      location=safe_location, correlation_id=envelope.correlation_id, http_status=envelope.http_status, validation_detail=detail or None,
                      resource_guard=resource_guard, source_identity=getattr(error, 'geo_source_identity', None))


def enrich(diagnostic):
    """Supply catalogue guidance/context without changing domain severity or codes."""
    issue = diagnostic.provider_issue
    return replace(diagnostic,
        action=diagnostic.action or CATALOGUE.get(diagnostic.code, (None, None))[1],
        provider=diagnostic.provider or (issue.error.provider if issue else None),
        operation=diagnostic.operation or (issue.operation if issue else None),
        correlation_id=diagnostic.correlation_id or (issue.error.correlation_id if issue else None))


def legacy_diagnostics(result):
    """Adapt legacy result lists while retaining their original public fields."""
    from .converters.unified.contracts import Diagnostic
    from .operational_events import redact
    values = list(getattr(result, 'diagnostics', ()) or ())
    error = getattr(result, 'error', None)
    if isinstance(error, Exception) and not values:
        values.append(diagnose(error, stage='load', location=getattr(result, 'study', None),
                               severity='error' if getattr(result, 'status', None) == 'failed' else 'warning'))
    for attr, code, severity in (('warnings', 'projection_warning', 'warning'),
                                  ('errors', 'projection_invalid', 'error'),
                                  ('failures', 'conversion_partial', 'error'),
                                  ('issues', 'source_partial', 'warning')):
        if attr in {'failures', 'issues'} and values:
            # Explicit captured failures carry the precise cause. Their legacy
            # strings remain in the original field, not a second diagnostic.
            if getattr(result, 'diagnostics', None) or isinstance(error, Exception):
                continue
        messages = getattr(result, attr, ())
        if not isinstance(messages, (tuple, list)):
            continue
        if attr == 'issues' and getattr(result, 'status', None) == 'failed':
            code, severity = 'source_failed', 'error'
        values.extend(Diagnostic(code, redact(message), 'load' if attr == 'issues' else 'projection', severity)
                      for message in messages if isinstance(message, str))
    return tuple(enrich(d) for d in values)


def diagnostic_mapping(result):
    """Add structured diagnostics to legacy reports, omitting an empty addition."""
    values = legacy_diagnostics(result)
    return {'diagnostics': [d.to_dict() for d in values]} if values else {}
