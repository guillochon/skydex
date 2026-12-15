"""Compare the raw-data SHA-256 manifests of the two Skydex repos that cover 1eRASS J064449.4-603704.

standalone: Belzedar94/erass-j064449-gaia-dr4-decam-tde (Skydex erass-j064449-gaia-dr4-decam-tde)
triad:      Belzedar94/allsky-3-erosita-dark-tdes-gaia-dr4 (Skydex allsky-3-erosita-dark-tdes-gaia-dr4)

Both manifests are fetched at fixed commits and matched by hash, so renamed copies of the same file are found.
Standard library only: python3 compare_manifests.py
"""
import json
import urllib.request

REPOS = {
    'standalone': ('Belzedar94/erass-j064449-gaia-dr4-decam-tde', '04d8a5205ddac804d6b3349925ef76a4599c09e2'),
    'triad': ('Belzedar94/allsky-3-erosita-dark-tdes-gaia-dr4', '635c1538c84d7e0de895dae5e916c04c6ad7dc3b'),
}


def manifest(repo, sha):
    url = f'https://raw.githubusercontent.com/{repo}/{sha}/sha256_manifest.json'
    with urllib.request.urlopen(url, timeout=60) as r:
        m = json.load(r)
    return {path: (v['sha256'] if isinstance(v, dict) else v) for path, v in m.items()}


std = manifest(*REPOS['standalone'])
tri = manifest(*REPOS['triad'])
by_hash = {h: p for p, h in tri.items()}
same = 0
for path, h in sorted(std.items()):
    if h in by_hash:
        same += 1
        print(f'identical   {path:44s} = triad {by_hash[h]}')
    else:
        print(f'only here   {path}')
print(f'\n{same} of {len(std)} standalone raw files are byte-identical to files in the triad repo '
      f'({len(tri)} files in the triad manifest).')
