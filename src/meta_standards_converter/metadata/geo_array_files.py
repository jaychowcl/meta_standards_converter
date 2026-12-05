# =============================================================================
# Authors
#
# Created by jaychowcl @ Saez-Rodriguez Group & EMBL-EBI Functional Genomics Team on May 2026
# https://github.com/jaychowcl
# https://saezlab.org
# https://www.ebi.ac.uk/about/teams/functional-genomics/
# =============================================================================
"""Identify sample-owned Agilent measurement files from bounded GEO headers."""
import re
from urllib.parse import unquote, urlsplit
import zlib

from requests import RequestException
from urllib3.exceptions import HTTPError

from ..helpers.metadata_stream import response_deadline
from .file_resolution import AGILENT_FOREGROUND_FIELDS, classify, structural_uri
from .retrieval_budget import _BudgetExhausted
from .session import retrieve_once


PREFIX_BYTES = 32 * 1024
EXPANDED_BYTES = 256 * 1024


def _sample_url(uri, accession):
    try:
        url = urlsplit(uri)
    except ValueError:
        return None
    if url.scheme not in {'ftp', 'https', 'http'} or url.netloc.lower() != 'ftp.ncbi.nlm.nih.gov':
        return None
    bucket = accession[:-3] + 'nnn' if len(accession) > 6 else 'GSMnnn'
    base = f'/geo/samples/{bucket}/{accession}/suppl/'
    directory, _, name = unquote(url.path).rpartition('/')
    if directory + '/' != base or name in {'', '.', '..'} or url.query or url.fragment:
        return None
    return url._replace(scheme='https', netloc='ftp.ncbi.nlm.nih.gov').geturl()


def candidates(package):
    """Yield each unresolved TXT occurrence beneath its own GEO sample directory."""
    from ..magetab.technology import _detect_base_technology
    platforms = {p.iid: p for p in package.platforms}
    for index, sample in enumerate(package.samples):
        if not (sample.supplementary_data or sample.raw_data):
            continue
        platform = platforms.get(sample.platform_ref.ref) if sample.platform_ref else None
        descriptions = (sample.scan_protocol, sample.data_processing,
                        platform.manufacturer if platform else None, platform.title if platform else None)
        if not any('agilent' in str(value).casefold() for value in descriptions if value):
            continue
        scoped_platforms = [{'technology': platform.technology}] if platform else []
        if _detect_base_technology({'sample': [sample.to_mapping()], 'platform': scoped_platforms}) != 'array':
            continue
        accessions = {acc.value for acc in sample.accessions if str(acc.database).upper() == 'GEO'}
        accessions.add(sample.iid)
        accessions = [acc for acc in accessions if isinstance(acc, str) and re.fullmatch(r'GSM\d+', acc)]
        for field in ('supplementary_data', 'raw_data'):
            for pos, link in enumerate(getattr(sample, field)):
                uri = structural_uri(link.value)
                kind = str(link.type or '').strip().casefold()
                if kind not in {'', 'txt'} or (not kind and not uri.lower().endswith(('.txt', '.txt.gz'))):
                    continue
                if classify(link.to_mapping()) != 'supplementary':
                    continue
                for accession in accessions:
                    url = _sample_url(uri, accession)
                    if url:
                        yield index, field, pos, url
                        break


def _foreground_fields(requester, url, timeout):
    headers = {'Range': f'bytes=0-{PREFIX_BYTES - 1}', 'Accept-Encoding': 'identity'}
    with requester.get(url, headers=headers, stream=True, allow_redirects=False) as response:
        response.raise_for_status()
        expected = None
        if response.status_code == 206:
            match = re.fullmatch(r'bytes 0-(\d+)/(\d+|\*)', response.headers.get('Content-Range', ''))
            if not match or int(match[1]) >= PREFIX_BYTES:
                raise ValueError('GEO returned an unexpected byte range')
            expected = int(match[1]) + 1
            if match[2] != '*' and int(match[2]) < expected:
                raise ValueError('GEO returned an inconsistent file size')
        elif response.status_code != 200:
            raise ValueError(f'GEO returned HTTP {response.status_code}')
        with response_deadline(response, timeout):
            data = response.raw.read(PREFIX_BYTES, decode_content=False)
        if expected is not None and len(data) != expected:
            raise ValueError('GEO returned an incomplete byte range')
    if data.startswith(b'\x1f\x8b') or url.lower().endswith('.gz'):
        try:
            data = zlib.decompressobj(16 + zlib.MAX_WBITS).decompress(data, EXPANDED_BYTES)
        except zlib.error:
            return []
    parameters = False
    for line in data.split(b'\n')[:-1]:  # A partial last line cannot verify a header.
        columns = line.rstrip(b'\r').split(b'\t')
        if columns[0] == b'FEPARAMS' and b'Protocol_Name' in columns:
            parameters = True
        if parameters and columns[0] == b'FEATURES' and b'FeatureNum' in columns:
            return sorted(field for field in AGILENT_FOREGROUND_FIELDS if field.encode('ascii') in columns)
    return []


def verify_files(package, files, requester, session, timeout):
    data = package.to_mapping()
    issues = []
    for index, field, pos, url in files:
        link = data['sample'][index][field][pos]
        uri = structural_uri(link['value'])
        evidence = {'uri': uri}
        try:
            fields = retrieve_once(('geo_array_file_header', url),
                                   lambda: _foreground_fields(requester, url, timeout), session=session)
        except _BudgetExhausted as error:
            issues.append(f'{uri}: header checks unfinished ({error})')
            break
        except (RequestException, HTTPError, OSError, ValueError) as error:
            status = getattr(getattr(error, 'response', None), 'status_code', None)
            reason = f'GEO returned HTTP {status} for the file header.' if status else 'Could not read the GEO file header.'
            evidence.update(status='unavailable', reason=reason)
        else:
            if fields:
                evidence.update(status='verified', format='Agilent Feature Extraction', foreground_fields=fields)
            else:
                evidence.update(status='inconclusive', reason='The header does not establish an Agilent measurement file.')
        if 'reason' in evidence:
            issues.append(f"{uri}: {evidence['reason']}")
        if link.get('checksum'):
            evidence['checksum'] = link['checksum']
        link.setdefault('extensions', {})['msc_file_verification'] = evidence
    return data, list(dict.fromkeys(issues))
