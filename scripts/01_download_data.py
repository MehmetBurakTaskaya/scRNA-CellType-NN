"""Fetch the benchmark datasets of Abdelaal et al. (2019) from Zenodo.

The Zenodo record (doi:10.5281/zenodo.3357167, CC-BY-4.0) holds a single 3.67 GB zip. The server
answers HTTP range requests, so the zip's central directory is read remotely and only the members
that are needed are transferred; nothing else of the archive is downloaded.

    python scripts/01_download_data.py --list                 member table -> results/zenodo_members.json
    python scripts/01_download_data.py --fetch PbmcBench ...  members whose path contains any pattern

Every extracted file is written under data/raw/ with its path inside the archive, and its size and
sha256 are recorded in results/download_manifest.json. The zip's CRC-32 is checked on extraction.
"""

import argparse
import datetime
import hashlib
import io
import json
import os
import sys
import time
import urllib.request
import zipfile

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
URL = "https://zenodo.org/records/3357167/files/scRNAseq_Benchmark_datasets.zip?download=1"
ZIP_SIZE = 3671466589          # bytes, from the Zenodo record
ZIP_MD5 = "b799a660b8bcaf5f3580a9b6f9372e5b"   # of the whole archive; not checkable without the full file
RAW = os.path.join(ROOT, "data", "raw")
RESULTS = os.path.join(ROOT, "results")


class RangeFile(io.RawIOBase):
    """A read-only, seekable view of a remote file, fetched in blocks with HTTP Range."""

    def __init__(self, url, size, block=8 << 20):
        self.url, self.size, self.block = url, size, block
        self.pos = 0
        self.buf_start, self.buf = 0, b""
        self.bytes_fetched = 0

    def readable(self):
        return True

    def seekable(self):
        return True

    def tell(self):
        return self.pos

    def seek(self, offset, whence=io.SEEK_SET):
        if whence == io.SEEK_SET:
            self.pos = offset
        elif whence == io.SEEK_CUR:
            self.pos += offset
        elif whence == io.SEEK_END:
            self.pos = self.size + offset
        return self.pos

    def _fetch(self, start, end):
        req = urllib.request.Request(self.url, headers={"Range": "bytes=%d-%d" % (start, end)})
        for attempt in range(5):
            try:
                with urllib.request.urlopen(req, timeout=120) as r:
                    if r.status != 206:
                        raise IOError("server ignored the range request (HTTP %d)" % r.status)
                    data = r.read()
                if len(data) != end - start + 1:
                    raise IOError("short read: %d of %d bytes" % (len(data), end - start + 1))
                self.bytes_fetched += len(data)
                return data
            except (IOError, OSError) as e:
                if attempt == 4:
                    raise
                print("  retry %d after: %s" % (attempt + 1, e), flush=True)
                time.sleep(5 * (attempt + 1))

    def read(self, n=-1):
        if n is None or n < 0:
            n = self.size - self.pos
        n = min(n, self.size - self.pos)
        if n <= 0:
            return b""
        end = self.pos + n
        in_buf = self.buf_start <= self.pos and end <= self.buf_start + len(self.buf)
        if not in_buf:
            fetch_end = min(self.size, self.pos + max(n, self.block)) - 1
            self.buf_start, self.buf = self.pos, self._fetch(self.pos, fetch_end)
        i = self.pos - self.buf_start
        out = self.buf[i:i + n]
        self.pos += len(out)
        return out

    def readinto(self, b):
        data = self.read(len(b))
        b[:len(data)] = data
        return len(data)


def open_archive():
    rf = RangeFile(URL, ZIP_SIZE, block=1 << 20)
    zf = zipfile.ZipFile(rf)
    return rf, zf


def list_members(zf):
    rows = [{"name": i.filename, "compressed": i.compress_size, "size": i.file_size}
            for i in zf.infolist() if not i.is_dir()]
    os.makedirs(RESULTS, exist_ok=True)
    with open(os.path.join(RESULTS, "zenodo_members.json"), "w", encoding="utf-8", newline="\n") as f:
        json.dump({"url": URL, "zip_size": ZIP_SIZE, "zip_md5": ZIP_MD5, "members": rows}, f, indent=1)
    return rows


def safe_target(name):
    target = os.path.abspath(os.path.join(RAW, name))
    if not target.startswith(os.path.abspath(RAW) + os.sep):
        raise SystemExit("refusing a member path outside data/raw: %r" % name)
    return target


def fetch(zf, rf, patterns):
    chosen = [i for i in zf.infolist()
              if not i.is_dir() and any(p in i.filename for p in patterns)]
    if not chosen:
        raise SystemExit("no member matches %s" % patterns)
    total_c = sum(i.compress_size for i in chosen)
    print("fetching %d members, %.1f MB compressed" % (len(chosen), total_c / 1e6), flush=True)
    manifest_path = os.path.join(RESULTS, "download_manifest.json")
    manifest = {}
    if os.path.exists(manifest_path):
        with open(manifest_path, encoding="utf-8") as f:
            manifest = json.load(f)
    for info in chosen:
        # read ahead no further than the member itself, so small files cost kilobytes, not 8 MB
        rf.block = max(1 << 16, min(8 << 20, info.compress_size + (1 << 16)))
        target = safe_target(info.filename)
        os.makedirs(os.path.dirname(target), exist_ok=True)
        t0 = time.time()
        h = hashlib.sha256()
        with zf.open(info) as src, open(target + ".part", "wb") as dst:   # zipfile checks CRC-32
            while True:
                chunk = src.read(4 << 20)
                if not chunk:
                    break
                h.update(chunk)
                dst.write(chunk)
        os.replace(target + ".part", target)
        manifest[info.filename] = {
            "bytes": info.file_size, "compressed_bytes": info.compress_size,
            "sha256": h.hexdigest(), "crc32": "%08x" % info.CRC,
            "fetched": datetime.date.today().isoformat(), "source": URL,
        }
        print("  %-70s %8.1f MB  %5.0f s" % (info.filename, info.file_size / 1e6, time.time() - t0),
              flush=True)
        with open(manifest_path, "w", encoding="utf-8", newline="\n") as f:
            json.dump(manifest, f, indent=1)
    print("transferred %.1f MB in total" % (rf.bytes_fetched / 1e6), flush=True)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--list", action="store_true")
    ap.add_argument("--fetch", nargs="+", metavar="PATTERN")
    args = ap.parse_args()
    rf, zf = open_archive()
    if args.list:
        rows = list_members(zf)
        for r in rows:
            print("%10.1f MB  %10.1f MB  %s" % (r["compressed"] / 1e6, r["size"] / 1e6, r["name"]))
        print("%d members; directory read with %.2f MB transferred" % (len(rows), rf.bytes_fetched / 1e6))
    if args.fetch:
        fetch(zf, rf, args.fetch)
    return 0


if __name__ == "__main__":
    sys.exit(main())
