"""Transcribe structured records from the author's supplemental PDF and archived form."""

import json
import logging
from pathlib import Path
import re

from pypdf import PdfReader


ROOT = Path(__file__).resolve().parent
SOURCES = ROOT / 'source_snapshots'
V4 = r'Zm00001d\d{6}'
NOW = '20240917230600'


def extract():
    logging.getLogger('pypdf').setLevel(logging.ERROR)
    reader = PdfReader(SOURCES / 'publisher_cdn_probe.pdf')
    assert len(reader.pages) == 32
    pages = {i: page.extract_text() for i, page in enumerate(reader.pages, 1)}
    method = re.search(r'QTG Interaction Score\s+(.*?)\s+Pathway Mapping', pages[3], re.S)
    assert method and 'normalize' in method[1]
    seeds = []
    for page in range(9, 14):
        for trait, gene, symbol in re.findall(rf'(?m)^\s*(Plant Height|Flowering Time)\s+({V4})\s+(\S+)', pages[page]):
            seeds.append(dict(author_trait=trait, gene_id_v4=gene, author_symbol=symbol.rstrip(','), pdf_page=page))
    assert len(seeds) == len({s['gene_id_v4'] for s in seeds}) == 55
    assert sum(s['author_trait'] == 'Plant Height' for s in seeds) == 19
    ranks = []
    for page in range(14, 32):
        for gene, layer, pct in re.findall(rf'({V4})\s+([\w-]+)\s+(\d+\.\d+)%', pages[page]):
            ranks.append(dict(gene_id_v4=gene, network_layer=layer, published_rank_pct=pct, pdf_page=page))
    assert len(ranks) == 495 and len({(r['gene_id_v4'], r['network_layer']) for r in ranks}) == len(ranks)
    assert {r['gene_id_v4'] for r in ranks} == {s['gene_id_v4'] for s in seeds}
    qph7 = [dict(gene_id_v4='Zm00001d020874', network_layer=layer, interval_agpv4=interval,
                 published_rank=int(rank), published_candidate_count=int(count), pdf_page=32)
            for layer, interval, rank, count in re.findall(r'([\w-]+)\s+(7:\d+-\d+)\s+(\d+)\s+(\d+)', pages[32])]
    assert len(qph7) == len({(x['network_layer'], x['interval_agpv4']) for x in qph7}) == 18
    assert {(q['interval_agpv4'], q['published_rank'], q['published_candidate_count']) for q in qph7
            if q['network_layer'] == 'Co-expression_Network' and q['published_rank'] == 1} == {('7:134000000-136000000', 1, 52)}
    form = (SOURCES / 'wayback_qtg_form.html').read_text(encoding='utf-8')
    help_html = (SOURCES / 'wayback_help.html').read_text(encoding='utf-8')
    form_example = dict(snapshot_timestamp=NOW)
    for field in ('qtl', 'deg'):
        value = re.search(rf'\$\("#{field}"\)\.val\("([^"\r\n]+)"\);', form)
        assert value, field
        form_example[field] = value[1].split(r'\n')[:-1]
    assert form_example['qtl'] == ['7:128190000-138120000']
    related = form_example['deg']
    assert len(related) == len(set(related)) and all(re.fullmatch(V4, gene) for gene in related)
    form_example['network_choices'] = re.findall(r'<option value="([^"]+)"', form)
    form_example['default_network'] = re.search(r'<option value="([^"]+)"\s+selected', form)[1]
    form_example['optional_fields'] = ['dme', 'dee']
    form_example['cgi'] = re.search(r"'action', '(http[^']+qtgfinder\.py)'", form)[1]
    form_example['help_score_direction'] = 'smaller_value_means_more_interactions' if 'smaller value means more interactions' in help_html else 'unknown'
    result = {'table_s2': seeds, 'table_s3': ranks, 'table_s4': qph7, 'form_example': form_example}
    (ROOT / 'author_public_records.json').write_text(json.dumps(result, indent=2, ensure_ascii=False), encoding='utf-8')
    print(f"S2={len(seeds)} S3={len(ranks)} S4={len(qph7)} example_related_genes={len(related)} choices={len(form_example['network_choices'])}")


if __name__ == '__main__':
    extract()
