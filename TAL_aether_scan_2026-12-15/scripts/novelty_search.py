#!/usr/bin/env python3
"""novelty_search.py - records arXiv API and INSPIRE-HEP queries (and the web-search records written by the session into
work/novelty_web.json) for prior studies of the spin-precession alpha2-hat over the parameter space of Einstein-aether,
khronometric or scalar-aether models.  Output: results/novelty_scan.json.
Usage: python3 novelty_search.py          (runs the live queries)
       python3 novelty_search.py --check  (validates the stored JSON: every query has a timestamp, a count and hit list)
(c) 2026 David Szabolcsi (ORCID: 0009-0005-6300-074X) - CC BY-NC 4.0 International."""
import json, os, sys, time, urllib.parse, urllib.request, xml.etree.ElementTree as ET
HERE = os.path.dirname(os.path.abspath(__file__)); TOP = os.path.dirname(HERE)
OUT = os.path.join(TOP, "results", "novelty_scan.json"); WEB = os.path.join(TOP, "work", "novelty_web.json")
ARXIV = [
    'abs:"spin precession" AND abs:aether',
    'abs:"spin precession" AND abs:"Lorentz violation" AND abs:pulsar',
    'abs:"alpha_2" AND abs:aether AND abs:pulsar',
    'abs:"preferred frame" AND abs:"spin precession" AND abs:"neutron star"',
    'abs:"solitary pulsar" AND abs:aether',
    'abs:khronometric AND abs:"spin precession"',
    'abs:"scalar-tensor" AND abs:aether AND abs:"neutron star"',
    'abs:"Einstein-aether" AND abs:"parameter space" AND abs:"neutron star" AND abs:sensitivit*',
    'abs:"Nordtvedt" AND abs:"spin precession"',
    'all:aether AND all:"spin precession" AND all:pulsar',
    'all:aether AND all:"solitary pulsars"',
    'abs:"Einstein-aether" AND abs:"zero crossing"',
    'abs:"preferred frame" AND abs:"solitary" AND abs:"millisecond pulsars"',
]
INSPIRE = [
    't "spin precession" and t aether',
    'a "spin precession" and k "Einstein-aether"',
    't "solitary pulsars" and t "Lorentz"',
    'k "Einstein-aether" and t "neutron star" and t "rotating"',
    't khronometric and t "spin"',
    'refersto:arxiv:1307.2552 and t aether',
]
def fetch(url, tries=5):
    for k in range(tries):
        try:
            req = urllib.request.Request(url, headers={"User-Agent": "TAL-novelty-search/1.0 (research; contact via ORCID 0009-0005-6300-074X)"})
            return urllib.request.urlopen(req, timeout=90).read()
        except Exception as e:
            err = e; time.sleep(5 * (k + 1))
    raise err
def arxiv(q):
    url = "https://export.arxiv.org/api/query?" + urllib.parse.urlencode(dict(search_query=q, start=0, max_results=50))
    x = fetch(url); ns = {"a": "http://www.w3.org/2005/Atom", "o": "http://a9.com/-/spec/opensearch/1.1/"}
    root = ET.fromstring(x); tot = int(root.find("o:totalResults", ns).text); hits = []
    for e in root.findall("a:entry", ns):
        hits.append(dict(id=e.find("a:id", ns).text.split("/abs/")[-1], title=" ".join(e.find("a:title", ns).text.split()),
                         published=e.find("a:published", ns).text[:10]))
    return url, tot, hits
def inspire(q):
    url = "https://inspirehep.net/api/literature?" + urllib.parse.urlencode(dict(q=q, size=50, fields="titles,arxiv_eprints,dois,publication_info"))
    d = json.loads(fetch(url)); hits = []
    for h in d["hits"]["hits"]:
        m = h["metadata"]; hits.append(dict(title=m["titles"][0]["title"], arxiv=(m.get("arxiv_eprints") or [{}])[0].get("value"),
                                            doi=(m.get("dois") or [{}])[0].get("value")))
    return url, d["hits"]["total"], hits
def check():
    d = json.load(open(OUT)); ok = True
    for blk in ("arxiv", "inspire", "web"):
        for q in d[blk]:
            ok &= all(k in q for k in ("query", "when", "n_total", "hits"))
    ok &= "ads" in d and "status" in d["ads"]
    print("novelty check", "PASS" if ok else "FAIL", {k: len(d[k]) for k in ("arxiv", "inspire", "web")}); sys.exit(0 if ok else 1)
if __name__ == "__main__":
    if "--check" in sys.argv: check()
    out = dict(arxiv=[], inspire=[], web=[], ads=dict(status="not queried: the ADS API needs a personal token, which this session does not have"))
    for q in ARXIV:
        url, n, h = arxiv(q); out["arxiv"].append(dict(query=q, url=url, when=time.strftime("%Y-%m-%dT%H:%M:%S%z"), n_total=n, hits=h)); time.sleep(3.5)
        print("arXiv", n, q, flush=True)
    for q in INSPIRE:
        url, n, h = inspire(q); out["inspire"].append(dict(query=q, url=url, when=time.strftime("%Y-%m-%dT%H:%M:%S%z"), n_total=n, hits=h)); time.sleep(1)
        print("INSPIRE", n, q, flush=True)
    if os.path.exists(WEB): out["web"] = json.load(open(WEB))
    os.makedirs(os.path.dirname(OUT), exist_ok=True); json.dump(out, open(OUT, "w"), indent=1, ensure_ascii=False)
