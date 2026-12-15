#!/usr/bin/env python3
"""novelty_search.py - reproducible prior-art queries (arXiv API, INSPIRE API, Crossref API) for the candidate results of the
alpha2-hat rescue study. Writes results/novelty_search.json with query strings, hit counts and the first titles.
ADS/SciX needs an API token and was not queried by this script.
INSPIRE field codes: abstracts.value: (abstract), t (title), fulltext. Version 1 of this script used the code "a", which INSPIRE reads as
AUTHOR; those counts are kept in results/novelty_search_superseded_author_field.json and are not used.
Usage: python3 novelty_search.py (network) | python3 novelty_search.py --check (offline: structure of the stored JSON, no author-field query). (c) 2026 David Szabolcsi (ORCID: 0009-0005-6300-074X) - CC BY-NC 4.0."""
import json, os, re, time, urllib.parse, urllib.request
HERE = os.path.dirname(os.path.abspath(__file__)); OUT = os.path.join(HERE, "results")
def get(url, hdr=None, tries=3):
    for k in range(tries):
        try:
            rq = urllib.request.Request(url, headers=hdr or {"User-Agent": "TAL-novelty-check/1.0"})
            return urllib.request.urlopen(rq, timeout=60).read().decode("utf-8", "replace")
        except Exception as ex:
            time.sleep(5)
    return ""
TOPICS = {
 "T1_disformal_aether_matter_coupling_fixed_by_gamma": dict(
   arxiv=['abs:aether AND abs:disformal', 'abs:aether AND abs:"scalar field" AND abs:"matter coupling"', 'abs:"Einstein-aether" AND abs:"scalar-tensor"'],
   inspire=['abstracts.value:aether and abstracts.value:disformal and abstracts.value:matter', 'abstracts.value:aether and abstracts.value:scalar and abstracts.value:"preferred frame" and abstracts.value:"PPN"'],
   crossref=["disformal coupling along the aether Einstein-aether scalar preferred-frame matter coupling PPN gamma"]),
 "T2_route1_orbital_vs_spin_alpha2hat": dict(
   arxiv=['abs:"spin precession" AND abs:"preferred frame" AND abs:"strong field"', 'abs:"solitary pulsar" AND abs:aether', 'abs:alpha2 AND abs:"spin precession" AND abs:sensitivit*'],
   inspire=['abstracts.value:"spin precession" and abstracts.value:"strong-field" and abstracts.value:"preferred frame"', 'fulltext "solitary pulsar" and fulltext aether and fulltext "spin precession" and fulltext "second-order sensitivity"'],
   crossref=["solitary pulsar spin precession strong-field alpha2 Einstein-aether second-order sensitivity"]),
 "T3_vainshtein_screening_of_preferred_frame_effects": dict(
   arxiv=['abs:aether AND abs:Vainshtein', 'abs:"preferred frame" AND abs:Vainshtein', 'abs:"Lorentz violation" AND abs:Vainshtein AND abs:pulsar', 'abs:galileon AND abs:"preferred frame" AND abs:pulsar'],
   inspire=['t aether and t Vainshtein', 'abstracts.value:aether and abstracts.value:Vainshtein and abstracts.value:pulsar', 'abstracts.value:galileon and abstracts.value:"Lorentz violating" and abstracts.value:"neutron star"'],
   crossref=["Vainshtein screening strong-field preferred-frame parameter alpha2 pulsar"]),
 "T4_saturated_coupling_screening_preferred_frame": dict(
   arxiv=['abs:"preferred-frame" AND abs:screening', 'abs:"strong-field" AND abs:"preferred-frame" AND abs:screening', 'abs:"field-dependent coupling" AND abs:saturat* AND abs:"neutron star"'],
   inspire=['abstracts.value:"preferred frame" and abstracts.value:screening and abstracts.value:pulsar'],
   crossref=["screening strong-field preferred-frame effects neutron star field-dependent coupling saturation"]),
 "T5_chameleon_aether": dict(
   arxiv=['abs:aether AND abs:chameleon', 'abs:aether AND abs:symmetron'], inspire=['abstracts.value:aether and abstracts.value:chameleon', 'abstracts.value:aether and abstracts.value:symmetron'],
   crossref=["chameleon screening Einstein-aether neutron star"]),
 "T6_aether_scalar_neutron_star_sensitivity": dict(
   arxiv=['abs:aether AND abs:scalar AND abs:"neutron star" AND abs:"preferred frame"', 'abs:"second-order sensitivity" AND abs:aether'],
   inspire=['abstracts.value:"Einstein-aether" and abstracts.value:scalar and abstracts.value:"neutron star" and abstracts.value:sensitivit*', 'abstracts.value:"second order sensitivity" and abstracts.value:aether'],
   crossref=["second-order sensitivity neutron star Einstein-aether scalar coupling"]),
}
def main():
    res = dict(date=time.strftime("%Y-%m-%d %H:%M %Z"), topics={})
    for key, T in TOPICS.items():
        R = dict(arxiv=[], inspire=[], crossref=[])
        for q in T["arxiv"]:
            b = get("https://export.arxiv.org/api/query?max_results=10&search_query=" + urllib.parse.quote(q))
            n = re.search(r"<opensearch:totalResults[^>]*>(\d+)", b); ents = b.split("<entry>")[1:]
            R["arxiv"].append(dict(q=q, hits=int(n.group(1)) if n else None, first=[(re.search(r"abs/(.*?)</id>", e).group(1) + " " + re.sub(r"\s+", " ", re.search(r"<title>([\s\S]*?)</title>", e).group(1))) for e in ents]))
            time.sleep(3.2)
        for q in T["inspire"]:
            b = get("https://inspirehep.net/api/literature?size=10&fields=titles,arxiv_eprints&q=" + urllib.parse.quote(q))
            try:
                j = json.loads(b); R["inspire"].append(dict(q=q, hits=j["hits"]["total"], first=[((h["metadata"].get("arxiv_eprints") or [{"value": "-"}])[0]["value"] + " " + h["metadata"]["titles"][0]["title"]) for h in j["hits"]["hits"]]))
            except Exception:
                R["inspire"].append(dict(q=q, hits=None, first=[], note="request failed"))
        for q in T["crossref"]:
            b = get("https://api.crossref.org/works?rows=5&select=DOI,title&query.bibliographic=" + urllib.parse.quote(q), {"User-Agent": "TAL-novelty-check/1.0"})
            try:
                j = json.loads(b); R["crossref"].append(dict(q=q, hits=j["message"]["total-results"], note="relevance-ranked fuzzy match; the count is not a topical count",
                                                             first=[i["DOI"] + " " + (i.get("title") or [""])[0] for i in j["message"]["items"]]))
            except Exception:
                R["crossref"].append(dict(q=q, hits=None, first=[], note="request failed"))
        res["topics"][key] = R; print(key, [(x["q"], x["hits"]) for x in R["arxiv"] + R["inspire"]], flush=True)
    json.dump(res, open(os.path.join(OUT, "novelty_search.json"), "w"), indent=1)
def check():
    import sys
    d = json.load(open(os.path.join(OUT, "novelty_search.json")))
    bad = []
    for key, T in TOPICS.items():
        R = d["topics"][key]
        if [x["q"] for x in R["arxiv"]] != T["arxiv"] or [x["q"] for x in R["inspire"]] != T["inspire"]:
            bad.append(key + ": stored queries differ from the script")
        for x in R["inspire"]:
            if re.search(r"(^|and )a ", x["q"]):
                bad.append(key + ": author-field query " + x["q"])
            if x["hits"] is None:
                bad.append(key + ": failed request " + x["q"])
        for x in R["arxiv"]:
            if x["hits"] is None:
                bad.append(key + ": failed request " + x["q"])
    print("novelty_search check:", "PASSED" if not bad else "FAILED", len(TOPICS), "topics")
    for b in bad:
        print("  ", b)
    sys.exit(1 if bad else 0)

if __name__ == "__main__":
    import sys
    check() if "--check" in sys.argv else main()
