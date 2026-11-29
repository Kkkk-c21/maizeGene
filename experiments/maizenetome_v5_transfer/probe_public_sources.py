"""Fetch bounded public metadata and small source files for the MaizeNetome audit."""

from concurrent.futures import ThreadPoolExecutor
from hashlib import sha256
import json
from pathlib import Path
from urllib.request import Request, urlopen
from urllib.parse import quote


HERE = Path(__file__).resolve().parent
SOURCES = {
    'portal_http': 'http://minteractome.ncpgr.cn/qtgfinder.php',
    'portal_https': 'https://minteractome.ncpgr.cn/qtgfinder.php',
    'publisher': 'https://www.sciencedirect.com/science/article/pii/S1674205223002186',
    'publisher_cell': 'https://www.cell.com/molecular-plant/fulltext/S1674-2052%2823%2900218-6',
    'publisher_cdn_probe': 'https://ars.els-cdn.com/content/image/1-s2.0-S1674205223002186-mmc1.pdf',
    'crossref': 'https://api.crossref.org/works/10.1016/j.molp.2023.08.002',
    'archive_availability': 'https://archive.org/wayback/available?url=http%3A%2F%2Fminteractome.ncpgr.cn%2Fqtgfinder.php',
    'github_inm': 'https://api.github.com/repos/hanlinqian/IntegrativeNetworkMap',
    'github_tbn': 'https://api.github.com/repos/hanlinqian/TBNnetwork',
    'zenodo_inm': 'https://zenodo.org/api/records/7263543',
    'zenodo_tbn': 'https://zenodo.org/api/records/8246635',
    'geo_files': 'https://ftp.ncbi.nlm.nih.gov/geo/series/GSE199nnn/GSE199932/suppl/',
    'official_reverse': 'https://download.maizegdb.org/Pan-genes/B73_gene_xref/B73v5_to_B73v4.tsv',
    'official_forward': 'https://download.maizegdb.org/Pan-genes/B73_gene_xref/B73v4_to_B73v5.tsv',
}
PORTAL = 'http://minteractome.ncpgr.cn/'
WAYBACK = 'https://web.archive.org/web/20240917230600id_/' + PORTAL
GEO = SOURCES['geo_files']
DETAILS = {
    'wayback_qtg_form': WAYBACK + 'qtgfinder.php',
    'wayback_help': WAYBACK + 'help.php',
    'wayback_qtg_output': WAYBACK + 'img/pic2/qtg_2.png',
    'cgi_capture_metadata': 'https://archive.org/wayback/available?url=' + quote(PORTAL + 'cgi-bin/qtgfinder.py', safe=''),
    'elsevier_xml': 'https://api.elsevier.com/content/article/PII:S1674205223002186?httpAccept=text/xml',
    'geo_cotranslation': GEO + 'GSE199932_edge-cotranslation.txt.gz',
    'geo_slim_coexpression': GEO + 'GSE199932_edge-slimcoexpression.txt.gz',
}


def fetch(item):
    name, url = item
    record = dict(name=name, url=url)
    try:
        request = Request(url, headers={'User-Agent': 'MaizeGene research provenance audit/1.0'})
        with urlopen(request, timeout=12) as response:
            record.update(status=response.status, final_url=response.url,
                          content_type=response.headers.get('Content-Type', ''))
            limit = 32_000_000 if name in {'geo_cotranslation', 'geo_slim_coexpression'} else 8_000_000
            payload = response.read(limit + 1)
        if len(payload) > limit:
            raise ValueError('Response exceeds audit download limit')
        record.update(bytes=len(payload), sha256=sha256(payload).hexdigest())
        if name.startswith('official_'):
            if b'\t' not in payload.splitlines()[0] or not payload.startswith(b'Zm00001'):
                raise ValueError('Expected official cross-reference TSV')
            ext = 'tsv'
        elif name == 'publisher_cdn_probe':
            if not payload.startswith(b'%PDF-'):
                raise ValueError('Response is not the supplemental PDF')
            ext = 'pdf'
        elif name == 'wayback_qtg_output':
            if not payload.startswith(b'\x89PNG\r\n\x1a\n'):
                raise ValueError('Response is not a PNG')
            ext = 'png'
        elif name in {'geo_cotranslation', 'geo_slim_coexpression'}:
            if not payload.startswith(b'\x1f\x8b'):
                raise ValueError('Response is not a gzip file')
            ext = 'txt.gz'
        elif name in {'crossref', 'archive_availability', 'cgi_capture_metadata'} or name.startswith(('github_', 'zenodo_')):
            doc = json.loads(payload)
            if name == 'crossref':
                metadata = doc['message']
                record['metadata'] = {key: metadata.get(key) for key in ('title', 'license', 'link', 'relation')}
            elif name.startswith(('github_', 'zenodo_')):
                metadata = doc.get('metadata', doc)
                record['metadata'] = {key: metadata.get(key) for key in ('title', 'license', 'default_branch')}
                record['file_names'] = [entry['key'] for entry in doc.get('files', [])]
            else:
                record['metadata'] = doc
            ext = 'json'
        else:
            ext = 'html'
        path = HERE / 'source_snapshots' / f'{name}.{ext}'
        path.write_bytes(payload)
        record['local_path'] = str(path)
    except (OSError, ValueError, KeyError) as exc:
        record['error'] = f'{type(exc).__name__}: {exc}'
    return record


if __name__ == '__main__':
    (HERE / 'source_snapshots').mkdir(exist_ok=True)
    with ThreadPoolExecutor(max_workers=10) as pool:
        results = list(pool.map(fetch, SOURCES.items()))
    (HERE / 'public_probe_log.json').write_text(json.dumps(results, ensure_ascii=False, indent=2), encoding='utf-8')
    for result in results:
        print(json.dumps(result, ensure_ascii=False))
