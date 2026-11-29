"""Replay the public metadata searches used for P10. No file I/O or proof computation."""

import json
import re
import sys
from urllib.error import URLError
from urllib.parse import urlencode
from urllib.request import Request, urlopen
from xml.etree import ElementTree


GITHUB = "https://api.github.com/repos/"
DATE_RANGE = "submittedDate:[202501010000 TO 202611282359]"
ARXIV_TERMS = f"cat:math.NT AND (ti:Chen OR ti:Goldbach) AND {DATE_RANGE}"
ZENODO_TERMS = (
    'metadata.title:"Chen’s theorem" OR metadata.title:"Chen theorem" '
    'OR metadata.title:"global 1+2 Goldbach"'
)
PATH_TERMS = re.compile(r"goldbach|chen.?theorem|chen.?sieve|almost.?prime", re.I)
MAX_BYTES = 8 * 1024 * 1024


def arxiv_search(data):
    root = ElementTree.fromstring(data)
    atom = "{http://www.w3.org/2005/Atom}"
    total = root.findtext("{http://a9.com/-/spec/opensearch/1.1/}totalResults")
    if total is None:
        raise ValueError("missing OpenSearch result count")
    entries = root.findall(atom + "entry")
    print(f"  {total} titles matched; scanned {len(entries)}. New submissions only.")
    for entry in entries:
        title = " ".join(entry.findtext(atom + "title", "").split())
        if re.search(r"chen|1\s*\+\s*1\.9|binary Goldbach conjecture", title, re.I):
            print(f"  {entry.findtext(atom + 'id')}  {title}")


def zenodo_search(data):
    hits = json.loads(data)["hits"]
    print(f"  {hits['total']} metadata hits; displaying this page.")
    for item in hits["hits"]:
        print(f"  https://zenodo.org/records/{item['id']}  {item['metadata']['title']}")


def repository_search(data):
    result = json.loads(data)
    items = result["items"]
    print(f"  {result['total_count']} repositories; scanned {len(items)}; "
          f"incomplete_results={result['incomplete_results']}. Selected names follow.")
    for item in items:
        if re.search(r"chen|buchstab|global-1-plus-2", item["name"], re.I):
            print(" ", item["html_url"])


def tree_search(data):
    result = json.loads(data)
    matches = [item["path"] for item in result["tree"] if PATH_TERMS.search(item["path"])]
    print(f"  {len(result['tree'])} paths received; truncated={result['truncated']}; "
          f"{len(matches)} matching paths.")
    for path in matches[:8]:
        print(" ", path)


def openai_overview(data):
    # Each resultentry line contains both a title and the catalogue description.
    rows = [line for line in data.decode().splitlines() if line.startswith(r"\resultentry{")]
    if not rows:
        raise ValueError("no catalogue resultentry rows")
    hits = [line for line in rows if PATH_TERMS.search(line) or re.search(r"Chen['’]s theorem", line, re.I)]
    print(f"  {len(rows)} catalogue rows; {len(hits)} matching rows.")
    for line in hits[:8]:
        print(" ", line[:155])


def main():
    trure = GITHUB + "the-omega-institute/trureturing/git/trees/"
    queries = [
        ("arXiv date-limited title query", "https://export.arxiv.org/api/query?" + urlencode({
            "search_query": ARXIV_TERMS, "max_results": 100,
            "sortBy": "submittedDate", "sortOrder": "descending",
        }), arxiv_search),
        ("Zenodo title variants", "https://zenodo.org/api/records?" + urlencode({
            "q": ZENODO_TERMS, "size": 10,
        }), zenodo_search),
        ("GitHub name/description/README search", "https://api.github.com/search/repositories?" +
         urlencode({"q": '"Chen" "GRH" in:name,description,readme', "per_page": 100}),
         repository_search),
        ("formal-conjectures path inventory", GITHUB + "google-deepmind/formal-conjectures/git/trees/"
         "7efc6d1bc4e8a3ade51d63269ac108058fd6f3cc?recursive=1", tree_search),
        ("openai/math catalogue", "https://raw.githubusercontent.com/openai/math/"
         "3344da59991ed94f9ba711217b29c1d760badfa6/overview.tex", openai_overview),
        # Both directory tree IDs are from dev commit 68671084335cbb19764e2bc53e8c339d367b1366.
        ("trureturing Problems paths", trure + "ef93bb8aafd53085179e2a2ed6cee5068b6f241e?recursive=1", tree_search),
        ("trureturing Library paths", trure + "da59c5dd3466104e81392fab5a4e645128c09161?recursive=1", tree_search),
    ]
    failures = 0
    for label, url, summarize in queries:
        print(f"{label}\n  {url}", flush=True)
        headers = {"User-Agent": "P10-literature-metadata/1.0"}
        if url.startswith("https://api.github.com/"):
            headers["X-GitHub-Api-Version"] = "2022-11-28"
        try:
            with urlopen(Request(url, headers=headers), timeout=10) as response:
                data = response.read(MAX_BYTES + 1)
            if len(data) > MAX_BYTES:
                raise ValueError("response exceeds size limit")
            summarize(data)
        except (URLError, OSError, ValueError, KeyError, ElementTree.ParseError) as error:
            failures += 1
            print(f"  UNAVAILABLE: {error}")
    print(f"Search endpoints read: {len(queries) - failures}/{len(queries)}.")
    return int(bool(failures))


if __name__ == "__main__":
    sys.exit(main())
