# =============================================================================
# Authors
#
# Created by jaychowcl @ Saez-Rodriguez Group & EMBL-EBI Functional Genomics Team on May 2026
# https://github.com/jaychowcl
# https://saezlab.org
# https://www.ebi.ac.uk/about/teams/functional-genomics/
# =============================================================================
"""Command-local, redacted evidence for the final support section."""

from collections import OrderedDict
from datetime import datetime, timezone


class SupportDetails:
    def __init__(self):
        self.causes = OrderedDict()

    def add(self, diagnostic, *, source=None, envelope=None, frames=None, retry_at=None):
        issue = diagnostic.get('provider_issue') or {}
        envelope = issue.get('error') or envelope or {}
        correlation = diagnostic.get('correlation_id') or envelope.get('correlation_id')
        if not correlation:
            return
        cause = self.causes.setdefault(correlation, {})
        fields = {
            'source': source,
            'stage': diagnostic.get('stage') or envelope.get('stage'),
            'provider': diagnostic.get('provider') or envelope.get('provider'),
            'operation': diagnostic.get('operation') or issue.get('operation'),
            'location': diagnostic.get('location') or envelope.get('location'),
            'http': diagnostic.get('http_status') or envelope.get('http_status'),
            'retry': envelope.get('retry_category'),
            'retry_at': issue.get('retry_at') or retry_at,
            'frames': frames,
        }
        for key, value in fields.items():
            if value is not None:
                cause.setdefault(key, value)
        # A linked provider failure can also explain a partial study or a fallback.
        code = diagnostic.get('code')
        if code and ('code' not in cause or cause['code'] in {'source_partial', 'source_fallback'}):
            cause['code'] = code

    def lines(self):
        if self.causes:
            yield 'Technical details for support'
        for correlation, cause in self.causes.items():
            facts = [
                f'{key}={cause[key]}'
                for key in ('code', 'source', 'stage', 'provider', 'operation', 'location', 'http', 'retry')
                if key in cause
            ]
            if cause.get('retry_at') is not None:
                try:
                    retry = datetime.fromtimestamp(cause['retry_at'], timezone.utc).isoformat()
                except (ValueError, OverflowError, OSError):
                    retry = str(cause['retry_at'])
                facts.append(f'retry_at={retry}')
            yield f"  {correlation}  " + '  '.join(facts)
            for entry in cause.get('frames', ()):
                yield '    ' + entry['error_type']
                for frame in entry['frames']:
                    yield f"      {frame['module']}.{frame['function']} (line {frame['line']})"
