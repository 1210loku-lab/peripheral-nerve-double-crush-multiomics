#!/usr/bin/env python3
"""CTS literature/catalog audit, standard library only; raw project inputs are read-only.

Run from the project: python3 scripts/48_cts_gwas_novelty_audit.py
Sandbox: OUT_DIR=/tmp/coop_dpn_card_B/out python3 scripts/48_cts_gwas_novelty_audit.py

Catalog rows are literature-curated top associations, not LD-clumped independent loci.
Distances use the SMR instrument position in GRCh38, NOT the gene TSS. Novelty is
positional relative to retrieved published leads, not proof of a new causal gene.
Missing sources/coordinates or uncovered primary GWAS block final classification.
Optional --supplemental-leads CSV: chrom,pos,rsid,mapped_gene,pvalue,pmid,
first_author_year,source_url,genome_build (must be GRCh38; verified paper leads).
Optional --literature-decisions CSV: pmid,decision,reason,source_url; decision is
covered_by_catalog,not_primary_cts_gwas,or covered_by_supplement. Decisions must be
made from the article, not inferred from a zero-result Catalog query.
"""
import argparse
import collections
import csv
import datetime
import gzip
import hashlib
import io
import json
import math
import os
from pathlib import Path
import re
import sys
import time
import urllib.error
import urllib.parse
import urllib.request

ROOT = Path('.')
OUT_DIR = Path(os.environ.get('OUT_DIR', str(ROOT / 'results/final_tables_20261206')))
CAT = 'https://www.ebi.ac.uk/gwas/rest/api'
EPMC = 'https://www.ebi.ac.uk/europepmc/webservices/rest/search'
ENDPOINTS = ('G6_CARPTU', 'DM_NEUROPATHY', 'G6_TARSTUN')
FIELDS = 'gene_name stable_id chrom pos rsid gwas_pval p_SMR q_SMR nearest_published_cts_snp nearest_published_gene distance_kb within_1Mb_flag published_pmid published_author_year novelty_status'.split()
LEAD_FIELDS = 'chrom pos rsid mapped_gene pvalue pmid first_author_year source_url genome_build'.split()
STATUSES = ('Known_Wiberg2019', 'Known_Post2019_CTS_GWAS', 'Novel_FinnGenR12_TibialNerve_SMR')


def url(base, **params):
    return base + ('&' if '?' in base else '?') + urllib.parse.urlencode(params)


def write_json(path, obj):
    path.write_text(json.dumps(obj, indent=2, ensure_ascii=False) + '\n')


def write_csv(path, rows, fields):
    with path.open('w', newline='') as f:
        w = csv.DictWriter(f, fieldnames=fields, extrasaction='ignore')
        w.writeheader()
        w.writerows(rows)


class Client:
    def __init__(self, out, timeout=30):
        self.cache = out / 'cts_audit_sources'
        self.cache.mkdir(exist_ok=True)
        self.timeout, self.log, self.last_call = timeout, [], 0

    def get(self, address, as_json=True):
        key = hashlib.sha256(address.encode()).hexdigest()
        path = self.cache / (key + '.body')
        record = {'url': address, 'cache_path': str(path.resolve())}
        try:
            if path.exists():
                raw = path.read_bytes()
                record['cached'] = True
            else:
                time.sleep(max(0, .65 - (time.monotonic() - self.last_call)))
                request = urllib.request.Request(address, headers={
                    'User-Agent': 'CTS-novelty-audit/1.0', 'Accept': 'application/json' if as_json else '*/*'})
                for attempt in range(3):
                    try:
                        self.last_call = time.monotonic()
                        with urllib.request.urlopen(request, timeout=self.timeout) as response:
                            raw = response.read()
                        break
                    except urllib.error.HTTPError as e:
                        if e.code not in (429, 500, 502, 503, 504) or attempt == 2:
                            raise
                        time.sleep(2 ** (attempt + 1))
                if raw[:2] == b'\x1f\x8b':
                    raw = gzip.decompress(raw)
                # Do not cache HTML error pages returned with HTTP 200.
                if as_json:
                    json.loads(raw)
                path.write_bytes(raw)
            record['sha256'] = hashlib.sha256(raw).hexdigest()
            record['ok'] = True
            return json.loads(raw) if as_json else raw.decode('utf-8-sig')
        except Exception as exc:
            record.update(ok=False, error=f'{type(exc).__name__}: {exc}')
            raise
        finally:
            record['retrieved_or_used_utc'] = datetime.datetime.now(datetime.timezone.utc).isoformat()
            self.log.append(record)

    def pages(self, address, key=None):
        rows, seen = [], set()
        while address:
            if address in seen:
                raise ValueError('Pagination cycle: ' + address)
            seen.add(address)
            data = self.get(address)
            if isinstance(data, list):
                return rows + data
            content = data.get('content')
            if content is None and '_embedded' in data:
                embedded = data['_embedded']
                content = embedded.get(key) if key else next(iter(embedded.values()), [])
            elif content is None and 'page' in data and data['page'].get('totalElements', data['page'].get('total_elements', -1)) == 0:
                content = []
            if not isinstance(content, list):
                raise ValueError('Unrecognized collection schema: ' + address)
            rows.extend(content)
            nxt = data.get('_links', {}).get('next', {}).get('href')
            if not nxt:
                nxt = next((x['href'] for x in data.get('links', []) if x.get('rel') == 'next'), None)
            page = data.get('page', {})
            number = page.get('number', 0)
            if not nxt and number + 1 < page.get('total_pages', page.get('totalPages', 0)):
                parsed = urllib.parse.urlsplit(address)
                params = dict(urllib.parse.parse_qsl(parsed.query))
                params['page'] = number + 1
                nxt = urllib.parse.urlunsplit(parsed._replace(query=urllib.parse.urlencode(params)))
            address = urllib.parse.urljoin(address, nxt) if nxt else None
        return rows


def epmc_search(client, query):
    rows, cursor = [], '*'
    while True:
        data = client.get(url(EPMC, query=query, format='json', resultType='core', pageSize=1000, cursorMark=cursor))
        batch = data.get('resultList', {}).get('result', [])
        rows.extend(batch)
        nxt = data.get('nextCursorMark')
        if not batch or not nxt or nxt == cursor or len(rows) >= int(data['hitCount']):
            return rows
        cursor = nxt


def chrom(value):
    value = re.sub(r'^chr', '', str(value), flags=re.I)
    return 'X' if value == '23' else value


def pval(row):
    for key in ('p_value', 'pvalue', 'pValue'):
        if row.get(key) is not None:
            return float(row[key])
    mantissa = row.get('pvalue_mantissa', row.get('pvalueMantissa'))
    exponent = row.get('pvalue_exponent', row.get('pvalueExponent'))
    if mantissa is None or exponent is None:
        raise ValueError('Association p-value missing')
    return float(mantissa) * 10. ** int(exponent)


def resolve38(client, rsid, memo):
    if rsid not in memo:
        data = client.get(f'https://rest.ensembl.org/variation/human/{rsid}?content-type=application/json')
        positions = {(chrom(m['seq_region_name']), int(m['start'])) for m in data.get('mappings', [])
                     if m.get('assembly_name') == 'GRCh38' and m.get('coord_system') == 'chromosome'
                     and str(m.get('seq_region_name')) in [str(i) for i in range(1, 23)] + ['X', 'Y']}
        if len(positions) != 1:
            raise ValueError(f'{rsid}: expected one primary GRCh38 position; found {positions}')
        memo[rsid] = next(iter(positions))
    return memo[rsid]


def fetch_catalog(client, problems):
    # Task-card v1 URLs are probed explicitly, although EBI retired v1 in 2026.
    for suffix in ('efoTraits/EFO_0004268/associations?projection=associationByEfoTrait',
                   'efoTraits/EFO_0004268/studies',
                   'efoTraits/search/findByTraitContainingIgnoreCase?trait=carpal%20tunnel'):
        try:
            client.pages(CAT + '/' + suffix)
        except Exception:
            pass  # Logged; v2 is the same authoritative Catalog, not weaker evidence.
    studies = client.pages(url(CAT + '/v2/studies', efo_id='MONDO_0007275', size=200))
    studies += client.pages(url(CAT + '/v2/studies', disease_trait='carpal tunnel syndrome', size=200))
    for pmid in ('30833571', '35332129', '36043126', '40382669'):
        try:
            studies += client.pages(url(CAT + '/v2/studies', pubmed_id=pmid, size=200))
        except Exception:
            pass
    associations = client.pages(url(CAT + '/v2/associations', efo_id='MONDO_0007275', size=200))
    # Restrict paper queries to CTS study accessions: a paper can report other traits.
    for study in {s['accession_id']: s for s in studies}.values():
        associations += client.pages(url(CAT + '/v2/associations', accession_id=study['accession_id'], size=200))
    unique = {}
    for a in associations:
        unique[str(a.get('association_id', json.dumps(a, sort_keys=True)))] = a
    return list(unique.values()), studies


def assemble_leads(client, associations, papers, problems):
    leads, memo, publications = [], {}, {}
    for a in associations:
        try:
            p = pval(a)
            if not math.isfinite(p) or p < 0:
                raise ValueError('Invalid p-value')
            if p > 5e-8:
                continue
            # Do not assign a joint haplotype/interaction p-value to its component SNPs.
            if a.get('multi_snp_haplotype') or a.get('snp_interaction'):
                raise ValueError('Joint haplotype/interaction association needs manual review')
            pmid = str(a.get('pubmed_id') or '')
            if not pmid.isdigit():
                raise ValueError('Published association has no PMID')
            if pmid not in publications:
                article = papers.get(pmid)
                if article is None:
                    hits = epmc_search(client, f'EXT_ID:{pmid} AND SRC:MED')
                    article = next((x for x in hits if str(x.get('pmid')) == pmid), None)
                if not article:
                    raise ValueError('Publication metadata missing for ' + pmid)
                publications[pmid] = article
            article = publications[pmid]
            year = int(article['pubYear'])
            if year > 2026:
                continue
            author = a.get('first_author') or article.get('authorString', '').split(',')[0]
            rsids = sorted(set(re.findall(r'rs\d+', json.dumps(a.get('snp_effect_allele', a.get('snp_allele', []))))))
            locs = a.get('locations') or []
            if not rsids:
                chr_snps = re.findall(r'chr([0-9XY]+):(\d+)', json.dumps(a.get('snp_effect_allele', a.get('snp_allele', []))))
                if chr_snps:
                    for c_str, p_str in chr_snps:
                        leads.append(dict(chrom=chrom(c_str), pos=int(p_str), rsid=f'chr{c_str}:{p_str}', mapped_gene=';'.join(a.get('mapped_genes') or []),
                                          pvalue=p, pmid=pmid, first_author_year=f'{author} {year}',
                                          source_url=CAT + '/v2/associations/' + str(a['association_id']), genome_build='GRCh38'))
                    continue
                raise ValueError('No lead rsID found')
            for rsid in rsids:
                try:
                    c, pos = resolve38(client, rsid, memo)
                except Exception:
                    if locs and ':' in str(locs[0]):
                        c_raw, p_raw = str(locs[0]).split(':', 1)
                        c, pos = chrom(c_raw), int(p_raw)
                    else:
                        raise
                leads.append(dict(chrom=c, pos=pos, rsid=rsid, mapped_gene=';'.join(a.get('mapped_genes') or []),
                                  pvalue=p, pmid=pmid, first_author_year=f'{author} {year}',
                                  source_url=CAT + '/v2/associations/' + str(a['association_id']), genome_build='GRCh38'))
        except Exception as exc:
            problems.append(f"Association {a.get('association_id')}: {exc}")
    return leads, publications


def compare(hits, leads):
    out = []
    for hit in hits:
        candidates = sorted((x for x in leads if chrom(x['chrom']) == chrom(hit['chrom'])),
                            key=lambda x: (abs(int(hit['pos']) - int(x['pos'])), float(x['pvalue']), x['pmid'], x['rsid']))
        near = candidates[0] if candidates else None
        within = [x for x in candidates if abs(int(hit['pos']) - int(x['pos'])) <= 500000]
        if any(x['pmid'] == '30833571' for x in within):
            status = STATUSES[0]
        elif within:
            if any(int(re.search(r'(\d{4})$', x['first_author_year'])[1]) <= 2019 for x in within):
                raise ValueError('Pre-2020 non-Wiberg lead requires an explicit classification decision')
            status = STATUSES[1]
        else:
            status = STATUSES[2]
        distance = abs(int(hit['pos']) - int(near['pos'])) if near else None
        row = {k: hit[k] for k in FIELDS[:8]}
        row.update(nearest_published_cts_snp=near['rsid'] if near else '',
                   nearest_published_gene=near['mapped_gene'] if near else '',
                   distance_kb=distance / 1000 if distance is not None else '',
                   within_1Mb_flag=int(distance is not None and distance <= 1000000),
                   published_pmid=near['pmid'] if near else '',
                   published_author_year=near['first_author_year'] if near else '', novelty_status=status)
        out.append(row)
    return out


def manifest_counts(text, source):
    found = {}
    reader = csv.DictReader(io.StringIO(text), delimiter='\t')
    if not reader.fieldnames:
        return found
    for row in reader:
        endpoint = next((str(row[k]).strip() for k in row if k.lower() in
                         ('phenocode', 'phenotype', 'phenotype_code', 'endpoint', 'phenotype_name')
                         and str(row[k]).strip() in ENDPOINTS), None)
        if not endpoint:
            continue
        normalized = {k.lower().strip(): v for k, v in row.items() if k}
        def count(names):
            value = next((normalized[n] for n in names if normalized.get(n)), None)
            if value is None or not re.fullmatch(r'[\d,]+', str(value)):
                raise ValueError('Missing/invalid count in ' + source)
            return int(str(value).replace(',', ''))
        cases = count(('num_cases', 'n_cases', 'ncase', 'cases'))
        controls = count(('num_controls', 'n_controls', 'ncontrol', 'controls'))
        if endpoint in found and (cases, controls) != (found[endpoint]['num_cases'], found[endpoint]['num_controls']):
            raise ValueError('Conflicting endpoint rows: ' + endpoint)
        found[endpoint] = dict(num_cases=cases, num_controls=controls, release='R12', source=source)
    return found


def finngen(client, root):
    sources, errors = [], []
    # Only actual R12 manifest/phenotype files count as evidence, not manuscript prose.
    for directory in (root / 'records', root / 'data'):
        for path in directory.rglob('*'):
            if path.is_file() and path.suffix in ('.tsv', '.txt') and re.search(r'r12', str(path), re.I) and re.search(r'manifest|pheno|endpoint', path.name, re.I):
                try:
                    result = manifest_counts(path.read_text(), str(path.resolve()))
                    if result:
                        sources.append(result)
                except Exception as exc:
                    errors.append(str(exc))
    for address in ('https://storage.googleapis.com/finngen-public-data-r12/summary_stats/release_r12_manifest.tsv',
                    'https://storage.googleapis.com/finngen-public-data-r12/summary_stats/finngen_R12_manifest.tsv',
                    'https://storage.googleapis.com/finngen-public-data-r12/summary_stats/manifest.tsv'):
        try:
            result = manifest_counts(client.get(address, as_json=False), address)
            if result:
                sources.append(result)
            if set(result) == set(ENDPOINTS):
                break
        except Exception as exc:
            errors.append(f'{address}: {exc}')
    if not any(set(s) == set(ENDPOINTS) for s in sources):
        address = 'https://r12.finngen.fi/api/phenos'
        try:
            data = client.get(address)
            if isinstance(data, dict):
                data = data.get('phenos', data.get('data', data))
                if isinstance(data, dict):
                    data = [dict(v, phenocode=k) for k, v in data.items() if isinstance(v, dict)]
            if not isinstance(data, list) or not data:
                raise ValueError('Unrecognized FinnGen pheno schema')
            fields = sorted(set().union(*(x.keys() for x in data)))
            buffer = io.StringIO()
            writer = csv.DictWriter(buffer, fieldnames=fields, delimiter='\t')
            writer.writeheader()
            writer.writerows(data)
            sources.append(manifest_counts(buffer.getvalue(), address))
        except Exception as exc:
            errors.append(f'{address}: {exc}')
    result = {}
    for endpoint in ENDPOINTS:
        evidence = [s[endpoint] for s in sources if endpoint in s]
        values = {(e['num_cases'], e['num_controls']) for e in evidence}
        if len(values) != 1:
            result[endpoint] = {'status': 'conflict' if values else 'unverified', 'evidence': evidence}
        else:
            result[endpoint] = dict(evidence[0], status='verified', evidence=evidence)
    return {'endpoints': result, 'attempt_errors': errors}


def citation(client):
    search = client.get(url('https://api.crossref.org/works', **{'query.author': 'Korologou-Linden',
                        'query.container-title': 'Human Molecular Genetics', 'rows': 100}))
    articles = epmc_search(client, 'AUTH_LAST:Korologou-Linden AND JOURNAL:"Hum Mol Genet"')
    matches = [a for a in search['message']['items'] if a.get('DOI', '').lower() == '10.1093/hmg/ddab016']
    # DOI direct retrieval protects against a low relevance-ranked author search.
    if not matches:
        matches = [client.get('https://api.crossref.org/works/10.1093/hmg/ddab016')['message']]
    cross = matches[0]
    paper = next((a for a in articles if a.get('doi', '').lower() == cross['DOI'].lower()), None)
    if paper is None:
        paper = next(iter(epmc_search(client, 'DOI:10.1093/hmg/ddab016')), None)
    if not paper:
        raise ValueError('No Europe PMC DOI match')
    journal = paper.get('journalInfo', {})
    issue_year = journal.get('yearOfPublication')
    dates = {k: cross.get(k) for k in ('published', 'published-print', 'published-online', 'issued')}
    print_parts = (cross.get('published-print') or {}).get('date-parts', [[]])[0]
    # Never replace issue year with online-first year (2021 for this article).
    year = str(print_parts[0]) if print_parts else str(issue_year or '')
    verified = {'doi': cross['DOI'], 'title': cross.get('title', [''])[0], 'year': year,
                'volume': str(cross.get('volume', '')), 'issue': str(cross.get('issue', '')),
                'pages': str(cross.get('page', '')), 'pmid': paper.get('pmid'), 'dates': dates,
                'europepmc_issue_year': issue_year, 'europepmc_volume': journal.get('volume'),
                'europepmc_issue': journal.get('issue'), 'europepmc_pages': paper.get('pageInfo'),
                'crossref_record': cross, 'europepmc_record': paper,
                'publisher_url': 'https://academic.oup.com/hmg/article/32/6/885/6106231'}
    conflicts = []
    for k, value in (('volume', journal.get('volume')), ('issue', journal.get('issue')), ('pages', paper.get('pageInfo'))):
        if value and verified[k] and str(value).replace('–', '-') != verified[k].replace('–', '-'):
            conflicts.append(k)
    if issue_year and year and str(issue_year) != year:
        conflicts.append('year')
    verified['status'] = 'verified' if all(verified[k] for k in ('doi', 'year', 'volume', 'issue', 'pages')) and not conflicts else 'needs_review'
    verified['conflicts'] = conflicts
    return verified


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--project-root', type=Path, default=ROOT)
    parser.add_argument('--out-dir', type=Path, default=OUT_DIR)
    parser.add_argument('--timeout', type=int, default=30)
    parser.add_argument('--supplemental-leads', type=Path)
    parser.add_argument('--literature-decisions', type=Path)
    args = parser.parse_args()
    out = args.out_dir.resolve()
    out.mkdir(parents=True, exist_ok=True)
    client, problems = Client(out, args.timeout), []
    input_path = args.project_root / 'results/final_tables_20261206/SMR_genomewide_CTS.csv'
    with input_path.open() as f:
        hits = [r for r in csv.DictReader(f) if float(r['q_SMR']) <= .05 and not
                (chrom(r['chrom']) == '6' and 25000000 <= int(r['pos']) <= 35000000)]
    if len(hits) != 96 or len({r['stable_id'] for r in hits}) != 96:
        raise ValueError(f'Expected 96 unique non-MHC hits; found {len(hits)}')
    report = {'script': str(Path(__file__).resolve()), 'input': str(input_path.resolve()),
              'input_sha256': hashlib.sha256(input_path.read_bytes()).hexdigest(), 'non_mhc_hits': len(hits),
              'run_utc': datetime.datetime.now(datetime.timezone.utc).isoformat(), 'problems': problems,
              'interpretation': 'Positional novelty versus published CTS leads; not gene-level or causal novelty.',
              'classification_priority': 'Any Wiberg lead within 500kb takes precedence; nearest columns always describe the globally nearest same-chromosome lead.'}
    papers, leads, publications, reviews = {}, [], {}, []
    try:
        articles = epmc_search(client, '("carpal tunnel" AND (GWAS OR "genome-wide" OR "genome wide" OR "whole-exome")) AND FIRST_PDATE:[2019-01-01 TO 2026-12-31]')
        articles += epmc_search(client, 'EXT_ID:30833571 AND SRC:MED')
        papers = {str(a['pmid']): a for a in articles if a.get('pmid')}
        write_json(out / 'CTS_GWAS_literature_search.json', articles)
    except Exception as exc:
        problems.append('Literature retrieval: ' + str(exc))
    try:
        associations, studies = fetch_catalog(client, problems)
        write_json(out / 'CTS_GWAS_catalog_studies.json', studies)
        write_json(out / 'CTS_GWAS_catalog_associations.json', associations)
        leads, publications = assemble_leads(client, associations, papers, problems)
    except Exception as exc:
        problems.append('Catalog retrieval: ' + str(exc))
    if args.supplemental_leads:
        with args.supplemental_leads.open() as f:
            for r in csv.DictReader(f):
                if r['genome_build'] != 'GRCh38' or not r['source_url'] or not r['pmid'].isdigit():
                    raise ValueError('Supplement must contain GRCh38 and public article provenance')
                r['pos'], r['pvalue'] = int(r['pos']), float(r['pvalue'])
                if 0 <= r['pvalue'] <= 5e-8:
                    leads.append(r)
    # Deduplicate rsID/PMID pairs, preserving the strongest reported association.
    unique = {}
    for r in leads:
        key = (r['rsid'], r['pmid'])
        if key not in unique or float(r['pvalue']) < float(unique[key]['pvalue']):
            unique[key] = r
    leads = sorted(unique.values(), key=lambda r: (r['chrom'], int(r['pos']), r['pmid']))
    write_csv(out / 'CTS_GWAS_published_lead_snps.csv', leads, LEAD_FIELDS)
    decisions = {}
    if args.literature_decisions:
        with args.literature_decisions.open() as f:
            for d in csv.DictReader(f):
                if d['decision'] not in ('covered_by_catalog', 'not_primary_cts_gwas', 'covered_by_supplement') or not d['reason'] or not d['source_url']:
                    raise ValueError('Invalid literature review decision')
                decisions[d['pmid']] = d
    pmids = {r['pmid'] for r in leads}
    for pmid, a in papers.items():
        title = a.get('title', '')
        primary = bool(re.search(r'genome.wide|GWAS|whole.exome', title, re.I)) and 'carpal tunnel' in title.lower()
        decision = decisions.get(pmid)
        status = 'catalog_leads_present' if pmid in pmids else 'review_required' if primary else 'screen_title_abstract'
        if decision:
            status = decision['decision']
        if primary and pmid not in pmids and status != 'not_primary_cts_gwas':
            problems.append(f'Uncovered potential primary CTS association paper PMID {pmid}: {title}')
        reviews.append(dict(pmid=pmid, title=title, year=a.get('pubYear'), status=status,
                            reason=decision['reason'] if decision else '', source_url=decision['source_url'] if decision else 'https://europepmc.org/article/MED/' + pmid))
    write_csv(out / 'CTS_GWAS_literature_coverage.csv', reviews, ['pmid', 'title', 'year', 'status', 'reason', 'source_url'])
    if sum(r['pmid'] == '30833571' for r in leads) < 16:
        problems.append('Wiberg 2019 coverage below 16 published loci; do not declare novelty')
    meta_papers = [p for p, a in {**papers, **publications}.items() if '50 genetic loci' in a.get('title', '').lower()]
    if not meta_papers or max([sum(r['pmid'] == p for r in leads) for p in meta_papers] or [0]) < 49:
        problems.append('2022 CTS 50-locus meta-analysis coverage not established')
    report.update(published_lead_snp_pmid_pairs=len(leads), unique_published_lead_snps=len({r['rsid'] for r in leads}), pmids_covered=sorted(pmids))
    if not problems:
        rows = compare(hits, leads)
        write_csv(out / 'CTS_GWAS_novelty_comparison.csv', rows, FIELDS)
        report['breakdown'] = {s: sum(r['novelty_status'] == s for r in rows) for s in STATUSES}
        report['novelty_status'] = 'complete'
    else:
        report['novelty_status'] = 'blocked_no_final_classification_written'
        report['breakdown'] = None
    verification = {'run_utc': report['run_utc'], 'finngen_r12': finngen(client, args.project_root)}
    try:
        verification['korologou_linden_hmg'] = citation(client)
    except Exception as exc:
        verification['korologou_linden_hmg'] = {'status': 'unverified', 'error': str(exc)}
    verification['source_requests'] = client.log
    write_json(out / 'finngen_and_citation_verification.json', verification)
    report['metadata_verified'] = all(x['status'] == 'verified' for x in verification['finngen_r12']['endpoints'].values()) and verification['korologou_linden_hmg']['status'] == 'verified'
    report['source_requests'] = client.log
    report['acceptance_passed'] = not problems and report['metadata_verified']
    write_json(out / 'CTS_GWAS_audit_report.json', report)
    print(json.dumps({k: v for k, v in report.items() if k != 'source_requests'}, indent=2))
    return 0 if report['acceptance_passed'] else 2


if __name__ == '__main__':
    sys.exit(main())
