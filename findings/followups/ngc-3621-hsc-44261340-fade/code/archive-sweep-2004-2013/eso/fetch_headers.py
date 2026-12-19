"""Fetch full primary headers (ESO header service) for every raw frame near the target in 2004.4-2013.0."""
import pandas as pd, requests, html, re, os
from concurrent.futures import ThreadPoolExecutor
os.makedirs("hdrs", exist_ok=True)
a = pd.read_csv("window_frames.csv"); b = pd.read_csv("raw_nonscience_window.csv")
ids = sorted(set(a.dp_id) | set(b.dp_id))
def get(i):
    fn = "hdrs/" + i.replace(":", "_") + ".hdr"
    if os.path.exists(fn) and os.path.getsize(fn) > 1000: return
    for _ in range(3):
        try:
            r = requests.get("https://archive.eso.org/hdr?DpId=" + i, timeout=60)
            m = re.search(r"<pre>(.*)</pre>", r.text, re.S)
            if m: open(fn, "w", encoding="utf-8").write(html.unescape(m.group(1))); return
        except Exception as e: pass
    print("fail", i)
with ThreadPoolExecutor(8) as ex: list(ex.map(get, ids))
print(len(ids), len(os.listdir("hdrs")))
