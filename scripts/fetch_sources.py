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
        with open(self.dir / "FETCH_LOG.tsv", "w") as fh:
            fh.write("url\tfile\tbytes\tsha256\tretrieved\n")
            for r in self.rows:
                fh.write("\t".join(r) + "\n")


def list_dir(url: str) -> list[str]:
    out = []
    for href in LINK_RE.findall(http_get(url).text):
        href = html.unescape(href)
        if href.startswith(("..", "/", "http")) or href.endswith("/"):
            continue
        out.append(urljoin(url, href))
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
            if info.is_dir() or info.file_size > MAX_BYTES:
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


def fetch_genome_profile(src: dict, cfg: dict, log: Logger) -> None:
    w = int(src["window_bp"])
    lens_rows = ["assembly\tseqid\tlength_bp\tn_bp\tsoftmasked_bp\tgc_bp"]
    win_rows = ["assembly\tseqid\tstart\tend\tn_bp\tsoftmasked_bp\tgc_bp"]
    for asm, rel in src["genomes"].items():
        url = f"{cfg['lis_base']}/{rel}"
        print(f"  streaming {url}")
        try:
            r = http_get(url, stream=True)
            fh = gzip.GzipFile(fileobj=r.raw)
            seqid, buf, pos, tot = None, bytearray(), 0, [0, 0, 0]

            def flush_window(final: bool):
                nonlocal buf, pos
                while len(buf) >= w or (final and buf):
                    chunk = bytes(buf[:w]); del buf[:w]
                    n = chunk.count(b"N") + chunk.count(b"n")
                    low = sum(chunk.count(c) for c in (b"a", b"c", b"g", b"t", b"n"))
                    gc = sum(chunk.count(c) for c in (b"G", b"C", b"g", b"c"))
                    win_rows.append(f"{asm}\t{seqid}\t{pos}\t{pos+len(chunk)}\t{n}\t{low}\t{gc}")
                    tot[0] += n; tot[1] += low; tot[2] += gc
                    pos += len(chunk)

            def end_seq():
                nonlocal pos, tot
                if seqid is not None:
                    flush_window(True)
                    lens_rows.append(f"{asm}\t{seqid}\t{pos}\t{tot[0]}\t{tot[1]}\t{tot[2]}")
                pos, tot = 0, [0, 0, 0]

            for line in fh:
                if line.startswith(b">"):
                    end_seq()
                    seqid = line[1:].split()[0].decode()
                else:
                    buf.extend(line.strip())
                    if len(buf) >= 4 * w:
                        flush_window(False)
            end_seq()
        except Exception as e:
            print(f"  WARN {asm}: {e}")
    # keep only chromosome windows (scaffolds are many and tiny)
    chrom = re.compile(r"(Gm|Chr|chr)\d+")
    win_rows = [win_rows[0]] + [r for r in win_rows[1:] if chrom.search(r.split("\t")[1])]
    log.save(url, "chromosome_lengths.tsv", ("\n".join(lens_rows) + "\n").encode())
    log.save(url, "windows_100kb.tsv.gz", gzip.compress(("\n".join(win_rows) + "\n").encode()))


def main() -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument("--only", default="")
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
                fetch_genome_profile(src, cfg, log)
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
