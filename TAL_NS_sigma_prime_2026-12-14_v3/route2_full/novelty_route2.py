#!/usr/bin/env python3
"""novelty_route2.py - prior-art queries for the Route 2 extension (spin-precession alpha2-hat of a rotating neutron star with a
scalar coupled to the aether-fluid relative Lorentz factor, Hartle-Thorne O(Omega^2) deformation, Einstein-aether response).
arXiv API and INSPIRE API; ADS/SciX needs a token (the unauthenticated request returns HTTP 401; recorded).
Usage: python3 novelty_route2.py [--check]   -> novelty_route2.json  (--check: offline structure check of the stored file)
(c) 2026 David Szabolcsi (ORCID: 0009-0005-6300-074X) - CC BY-NC 4.0 International."""
import json, os, sys, time, urllib.parse, urllib.request, re
HERE = os.path.dirname(os.path.abspath(__file__)); OUT = os.path.join(HERE, "novelty_route2.json")
ARXIV = ['abs:"spin precession" AND abs:"Einstein-aether"', 'abs:"spin precession" AND abs:aether AND abs:pulsar',
         'abs:"preferred frame" AND abs:"spin precession" AND abs:"neutron star"', 'abs:"alpha_2" AND abs:aether AND abs:"spin"',
         'abs:"Hartle-Thorne" AND abs:aether', 'abs:"slowly rotating" AND abs:aether AND abs:scalar',
         'abs:"preferred frame" AND abs:"scalar-tensor" AND abs:"pulsar" AND abs:"spin"']
INSPIRE = ['abstracts.value:"spin precession" and abstracts.value:aether', 'abstracts.value:"spin precession" and abstracts.value:"preferred frame"',
           'abstracts.value:"slowly rotating" and abstracts.value:aether and abstracts.value:"neutron star"', 'abstracts.value:"Hartle-Thorne" and abstracts.value:aether',
           'fulltext:"spin precession" and fulltext:"Einstein-aether" and fulltext:"Hartle"',
           'abstracts.value:"preferred frame" and abstracts.value:scalar and abstracts.value:aether and abstracts.value:pulsar']
def get(u, hdr=None):
    try:
        return urllib.request.urlopen(urllib.request.Request(u, headers=hdr or {"User-Agent": "TAL-novelty-check/1.0"}), timeout=60).read().decode("utf-8", "replace"), 200
    except urllib.error.HTTPError as e:
        return "", e.code
    except Exception as e:
        return "", str(e)
def run():
    res = dict(date=time.strftime("%Y-%m-%d"), arxiv=[], inspire=[], ads=None)
    for q in ARXIV:
        b, st = get("https://export.arxiv.org/api/query?max_results=8&search_query=" + urllib.parse.quote(q))
        m = re.search(r"<opensearch:totalResults[^>]*>(\d+)", b); ids = re.findall(r"<id>http://arxiv.org/abs/([^<]+)</id>", b)
        res["arxiv"].append(dict(query=q, status=st, hits=int(m.group(1)) if m else None, ids=ids)); time.sleep(3.5)
    for q in INSPIRE:
        b, st = get("https://inspirehep.net/api/literature?size=8&fields=titles,arxiv_eprints&q=" + urllib.parse.quote(q))
        try:
            j = json.loads(b); hits = j["hits"]["total"]; t = [(h["metadata"].get("arxiv_eprints", [{}])[0].get("value", "-"), h["metadata"]["titles"][0]["title"]) for h in j["hits"]["hits"]]
        except Exception:
            hits, t = None, []
        res["inspire"].append(dict(query=q, status=st, hits=hits, first=t))
    b, st = get("https://api.adsabs.harvard.edu/v1/search/query?q=" + urllib.parse.quote('abs:"spin precession" abs:aether'))
    res["ads"] = dict(query='abs:"spin precession" abs:aether', status=st, note="token required; not searched")
    json.dump(res, open(OUT, "w"), indent=1); return res
if __name__ == "__main__":
    if "--check" in sys.argv:
        d = json.load(open(OUT)); ok = len(d["arxiv"]) == len(ARXIV) and len(d["inspire"]) == len(INSPIRE) and all(x["hits"] is not None for x in d["arxiv"] + d["inspire"])
        print("novelty_route2 check", "PASS" if ok else "FAIL"); sys.exit(0 if ok else 1)
    r = run()
    for k in ("arxiv", "inspire"):
        for x in r[k]: print(k, x["hits"], x["query"])
    print("ads", r["ads"]["status"])
