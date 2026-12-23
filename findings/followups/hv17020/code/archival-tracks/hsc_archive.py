"""Authenticated access to the HSC-SSP PDR3 file tree (host below only). Credentials come from the environment or from the file
named in HSC_ENV_FILE (SUBARU_HSC_ACCOUNT / SUBARU_HSC_PASSWORD); they are never printed or written.
    python hsc_archive.py ls URL"""
import os, re, sys
from urllib.parse import urlparse
import requests
HOSTS = ("hsc-release.mtk.nao.ac.jp",)
def auth():
    e = dict(os.environ)
    if e.get("HSC_ENV_FILE"):
        for l in open(e["HSC_ENV_FILE"], encoding="utf-8"):
            if "=" in l and not l.startswith("#"):
                k, v = l.strip().split("=", 1); e.setdefault(k.strip(), v.strip().strip("'\""))
    return e["SUBARU_HSC_ACCOUNT"], e["SUBARU_HSC_PASSWORD"]
S = requests.Session(); S.headers["User-Agent"] = "precovery-script"
def get(url, **k):
    p = urlparse(url); assert p.scheme == "https" and p.hostname in HOSTS, url
    r = S.get(url, auth=auth(), timeout=k.pop("timeout", 110), allow_redirects=False, **k)
    if r.is_redirect:
        q = requests.compat.urljoin(url, r.headers["Location"]); return get(q, **k)
    return r
def ls(url):
    r = get(url); r.raise_for_status()
    return [x for x in re.findall(r'href="([^"?]+)"', r.text) if not x.startswith(("/", "http", ".."))]
if __name__ == "__main__":
    r = get(sys.argv[2]); print(r.status_code, r.headers.get("Content-Type"), len(r.content))
    h = re.findall(r'href="([^"?]+)"', r.text); print(len(h), h[:60])
