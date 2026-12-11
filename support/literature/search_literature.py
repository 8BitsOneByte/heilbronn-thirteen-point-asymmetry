"""Reproduce the bibliographic title screen. Save accession data, not article texts."""
from concurrent.futures import ThreadPoolExecutor
from datetime import datetime, timezone
from pathlib import Path
import json, time
from urllib.parse import urlencode
from urllib.request import Request, urlopen
from urllib.error import HTTPError
import xml.etree.ElementTree as ET

BASE=Path(__file__).resolve().parent
def get(url):
    request=Request(url,headers={'User-Agent':'Heilbronn-literature-audit/1.0','Accept':'*/*'})
    with urlopen(request,timeout=35) as response:
        return response.read()
def query(registry):
    if registry=='Crossref':
        url='https://api.crossref.org/works?'+urlencode({'query.title':'Heilbronn triangle','rows':160,'filter':'until-pub-date:2026-12-11','select':'title,DOI'})
        data=json.loads(get(url))['message']['items']
        rows=[((r['title'] or [''])[0],r['DOI']) for r in data if r.get('title')]
    elif registry=='DataCite':
        url='https://api.datacite.org/dois?'+urlencode({'query':'titles.title:(Heilbronn AND (triangle OR triangles OR problem OR configuration OR configurations))','page[size]':200})
        data=json.loads(get(url))['data']
        rows=[(r['attributes']['titles'][0]['title'],r['id']) for r in data]
    elif registry=='arXiv':
        url='https://export.arxiv.org/api/query?'+urlencode({'search_query':'ti:Heilbronn AND (ti:triangle OR ti:problem OR ti:configuration)','start':0,'max_results':120})
        ns={'a':'http://www.w3.org/2005/Atom'}
        data=ET.fromstring(get(url)).findall('a:entry',ns)
        rows=[(' '.join(r.findtext('a:title',namespaces=ns).split()),r.findtext('a:id',namespaces=ns)) for r in data]
    kept=sorted({(s.strip(),v) for s,v in rows if 'heilbronn' in s.casefold()})
    return {'query_url':url,'records_read':len(rows),'title_matches':len(kept),'records':kept}
if __name__=='__main__':
    def collect(name):
        try: return name,query(name)
        except (OSError,ValueError,ET.ParseError) as exc: return name,{'error':str(exc)}
    with ThreadPoolExecutor(max_workers=3) as pool:
        sources=dict(pool.map(collect,['Crossref','DataCite','arXiv']))
    print({k:{j:v for j,v in r.items() if j not in ('records','query_url')} for k,r in sources.items()},flush=True)
    if any('records' in v for v in sources.values()):
        out={'date_utc':datetime.now(timezone.utc).isoformat(),'sources':sources}
        (BASE/'literature-index.json').write_text(json.dumps(out,ensure_ascii=False,indent=2)+'\n',encoding='utf-8')
    if any('error' in v for v in sources.values()):raise SystemExit(1)

