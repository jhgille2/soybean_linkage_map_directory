"""Download the raw sources listed in config/sources.yaml into data/raw/<source id>/.

Each source directory gets a FETCH_LOG.tsv (url, local file, bytes, sha256, date) so
the provenance of every raw file is recorded. Re-running overwrites files.

    python scripts/fetch_sources.py                 # everything
    python scripts/fetch_sources.py --only song2016,lis_maps
"""
from __future__ import annotations

import argparse
import datetime as dt
import gzip
import hashlib
import html
import io
import re
import sys
import time
import zipfile
from pathlib import Path
from urllib.parse import urljoin

import requests
import yaml

ROOT = Path(__file__).resolve().parents[1]
RAW = ROOT / "data" / "raw"
UA = {"User-Agent": "soybean-linkage-map-directory/1.0 (+https://github.com/jhgille2/soybean_linkage_map_directory)"}
LINK_RE = re.compile(r'href="([^"?#][^"]*)"')
SKIP_EXT = (".fna.gz", ".bnx.gz", ".cmap.gz", ".bw", ".bam")
SKIP_IMG = (".gif", ".jpg", ".jpeg", ".png", ".tif", ".tiff")
MAX_BYTES = 60_000_000


def http_get(url: str, stream: bool = False, tries: int = 4) -> requests.Response:
    last = None
    for i in range(tries):
        try:
            r = requests.get(url, headers=UA, timeout=300, stream=stream, allow_redirects=True)
            if r.status_code == 200:
                return r
            last = f"HTTP {r.status_code}"
            if r.status_code in (403, 404, 410):
                break
        except requests.RequestException as e:
            last = str(e)
        time.sleep(5 * (i + 1))
    raise RuntimeError(f"{url}: {last}")


class Logger:
    def __init__(self, sid: str):
        self.dir = RAW / sid
        self.dir.mkdir(parents=True, exist_ok=True)
        self.rows: list[list[str]] = []

    def save(self, url: str, name: str, content: bytes) -> None:
        path = self.dir / name
        path.parent.mkdir(parents=True, exist_ok=True)
        path.write_bytes(content)
        self.rows.append([url, name, str(len(content)), hashlib.sha256(content).hexdigest(),
                          dt.date.today().isoformat()])
        print(f"  saved {path.relative_to(ROOT)} ({len(content):,} B)")

    def close(self) -> None:
        """Write FETCH_LOG.tsv, keeping earlier rows for files not fetched this time."""
        path = self.dir / "FETCH_LOG.tsv"
        rows = {r[1]: r for r in self.rows}
        if path.exists():
            for line in path.read_text().splitlines()[1:]:
                r = line.split("\t")
                if len(r) == 5 and r[1] not in rows and (self.dir / r[1]).exists():
                    rows[r[1]] = r
        with open(path, "w") as fh:
            fh.write("url\tfile\tbytes\tsha256\tretrieved\n")
            for k in sorted(rows):
                fh.write("\t".join(rows[k]) + "\n")


def list_dir(url: str) -> list[str]:
    """Files directly inside a directory-listing page (relative or absolute hrefs)."""
    out = []
    for href in LINK_RE.findall(http_get(url).text):
        full = urljoin(url, html.unescape(href))
        if not full.startswith(url) or full.endswith("/") or full == url:
            continue
        if "/" in full[len(url):]:
            continue
        out.append(full)
    return sorted(set(out))


def fetch_lis(src: dict, cfg: dict, log: Logger) -> None:
    for coll in src["collections"]:
        url = f"{cfg['lis_base']}/{coll}/"
        name = coll.split("/")[-1]
        try:
            files = list_dir(url)
        except Exception as e:
            print(f"  WARN {e}")
            continue
        for f in files:
            fn = f.rsplit("/", 1)[-1]
            if fn.endswith(SKIP_EXT) or fn.startswith("CHECKSUM"):
                continue
            try:
                log.save(f, f"{name}/{fn}", http_get(f).content)
            except Exception as e:
                print(f"  WARN {e}")
            time.sleep(0.3)


def fetch_figshare(src: dict, log: Logger) -> None:
    meta = http_get(f"https://api.figshare.com/v2/articles/{src['article']}").json()
    log.save(f"https://api.figshare.com/v2/articles/{src['article']}", "figshare_article.json",
             yaml.safe_dump(meta, sort_keys=False, allow_unicode=True).encode())
    for f in meta.get("files", []):
        if any(re.search(p, f["name"]) for p in src.get("skip", [])):
            continue
        if f.get("size", 0) > MAX_BYTES:
            print(f"  skip large {f['name']} ({f['size']:,} B)")
            continue
        try:
            log.save(f["download_url"], f["name"], http_get(f["download_url"]).content)
        except Exception as e:
            print(f"  WARN {e}")


def fetch_epmc(src: dict, log: Logger) -> None:
    pmc = src["pmcid"]
    url = f"https://www.ebi.ac.uk/europepmc/webservices/rest/{pmc}/supplementaryFiles"
    try:
        content = http_get(url).content
        zf = zipfile.ZipFile(io.BytesIO(content))
        for info in zf.infolist():
            if info.is_dir() or info.file_size > MAX_BYTES or info.filename.lower().endswith(SKIP_IMG):
                continue
            if any(re.search(p, info.filename) for p in src.get("skip", [])):
                continue
            log.save(url, Path(info.filename).name, zf.read(info))
    except Exception as e:
        print(f"  WARN Europe PMC supplementary zip failed: {e}")
    # full-text XML (tables, licence statement)
    for u in (f"https://www.ebi.ac.uk/europepmc/webservices/rest/{pmc}/fullTextXML",):
        try:
            log.save(u, f"{pmc}.fulltext.xml", http_get(u).content)
        except Exception as e:
            print(f"  WARN {e}")


def profile_genome(url: str, asm: str, w: int) -> tuple[list[str], list[str]]:
    """Stream one gzipped FASTA; return (length rows, window rows)."""
    lens, wins = [], []
    r = http_get(url, stream=True)
    fh = gzip.GzipFile(fileobj=r.raw)
    state = {"seqid": None, "pos": 0, "tot": [0, 0, 0]}
    buf = bytearray()

    def flush(final: bool) -> None:
        while len(buf) >= w or (final and buf):
            chunk = bytes(buf[:w])
            del buf[:w]
            n = chunk.count(b"N") + chunk.count(b"n")
            low = sum(chunk.count(c) for c in (b"a", b"c", b"g", b"t"))
            gc = sum(chunk.count(c) for c in (b"G", b"C", b"g", b"c"))
            p = state["pos"]
            wins.append(f"{asm}\t{state['seqid']}\t{p}\t{p + len(chunk)}\t{n}\t{low}\t{gc}")
            t = state["tot"]
            t[0] += n; t[1] += low; t[2] += gc
            state["pos"] = p + len(chunk)

    def end_seq() -> None:
        if state["seqid"] is not None:
            flush(True)
            t = state["tot"]
            lens.append(f"{asm}\t{state['seqid']}\t{state['pos']}\t{t[0]}\t{t[1]}\t{t[2]}")
        state["pos"], state["tot"] = 0, [0, 0, 0]

    for line in fh:
        if line.startswith(b">"):
            end_seq()
            state["seqid"] = line[1:].split()[0].decode()
        else:
            buf.extend(line.strip())
            if len(buf) >= 4 * w:
                flush(False)
    end_seq()
    return lens, wins


def fetch_genome_profile(src: dict, cfg: dict, log: Logger, force: bool = False) -> None:
    """Chromosome lengths and window composition (N, soft-masked = repeat, GC) per assembly.

    Writes <assembly>.chromosome_lengths.tsv and <assembly>.windows_<w>kb.tsv.gz; an assembly
    whose files already exist is skipped unless --force.
    """
    w = int(src["window_bp"])
    chrom = re.compile(r"(Gm|Chr|chr)(0[1-9]|1[0-9]|20)$")
    for asm, rel in src["genomes"].items():
        url = f"{cfg['lis_base']}/{rel}" if isinstance(rel, str) else ""
        lens_name, win_name = f"{asm}.chromosome_lengths.tsv", f"{asm}.windows_{w // 1000}kb.tsv.gz"
        if not force and (log.dir / lens_name).exists() and (log.dir / win_name).exists():
            print(f"  {asm}: already profiled")
            continue
        for attempt in range(4):
            print(f"  streaming {url} (attempt {attempt + 1})")
            try:
                if isinstance(rel, dict):
                    # main + hard-masked FASTA (used when the soft-masked file is unusable):
                    # repeat bp = N in hard-masked minus N in main
                    lens, wins = profile_genome(f"{cfg['lis_base']}/{rel['main']}", asm, w)
                    hl, hw = profile_genome(f"{cfg['lis_base']}/{rel['hardmasked']}", asm, w)
                    hn = {tuple(x.split("\t")[1:3]): int(x.split("\t")[4]) for x in hw}
                    hl = {x.split("\t")[1]: int(x.split("\t")[3]) for x in hl}

                    def fix(row: str, key, nmap, ncol: int) -> str:
                        # ncol = column of the N count; the soft-masked column follows it
                        f = row.split("\t")
                        f[ncol + 1] = str(max(nmap.get(key(f), int(f[ncol])) - int(f[ncol]), 0))
                        return "\t".join(f)
                    wins = [fix(x, lambda f: (f[1], f[2]), hn, 4) for x in wins]
                    lens = [fix(x, lambda f: f[1], hl, 3) for x in lens]
                    url = f"{cfg['lis_base']}/{rel['main']} + {rel['hardmasked']}"
                else:
                    lens, wins = profile_genome(url, asm, w)
            except Exception as e:
                print(f"  WARN {asm}: {e}")
                time.sleep(30)
                continue
            lens = [x for x in lens if chrom.search(x.split("\t")[1])]
            wins = [x for x in wins if chrom.search(x.split("\t")[1])]
            if len(lens) == 20:
                log.save(url, lens_name, ("assembly\tseqid\tlength_bp\tn_bp\tsoftmasked_bp\tgc_bp\n"
                                          + "\n".join(lens) + "\n").encode())
                log.save(url, win_name, gzip.compress(("assembly\tseqid\tstart\tend\tn_bp\tsoftmasked_bp\tgc_bp\n"
                                                       + "\n".join(wins) + "\n").encode(), mtime=0))
                break
            print(f"  WARN {asm}: read {len(lens)} chromosomes, retrying")
            time.sleep(30)


def main() -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument("--only", default="")
    ap.add_argument("--force", action="store_true", help="re-profile genomes already done")
    a = ap.parse_args()
    cfg = yaml.safe_load(open(ROOT / "config" / "sources.yaml"))
    only = {s for s in a.only.split(",") if s}
    for src in cfg["sources"]:
        if only and src["id"] not in only:
            continue
        print(f"== {src['id']} ({src['kind']})")
        log = Logger(src["id"])
        try:
            if src["kind"] == "lis_collection":
                fetch_lis(src, cfg, log)
            elif src["kind"] == "figshare":
                fetch_figshare(src, log)
            elif src["kind"] == "europepmc_supp":
                fetch_epmc(src, log)
            elif src["kind"] == "genome_profile":
                fetch_genome_profile(src, cfg, log, a.force)
            elif src["kind"] == "url":
                for name, urls in src["files"].items():
                    for u in ([urls] if isinstance(urls, str) else urls):
                        try:
                            log.save(u, name, http_get(u).content)
                            break
                        except Exception as e:
                            print(f"  WARN {e}")
        except Exception as e:
            print(f"  ERROR {src['id']}: {e}")
        log.close()
    return 0


if __name__ == "__main__":
    sys.exit(main())
