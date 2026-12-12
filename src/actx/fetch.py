"""Fetch only listed files. Serialize transfers per manifest, count partial attempts, verify SHA-256."""
import argparse
import datetime as dt
import fcntl
import hashlib
import json
import os
import time
import signal
from pathlib import Path

import requests

ROOT = Path(__file__).resolve().parents[2]
DATA = ROOT / "data"
RAW = DATA / "raw"
DERIVED = DATA / "derived"
SOURCES = json.loads((DATA / "sources.json").read_text())
TILES = json.loads((DATA / "tiles.json").read_text()) if (DATA / "tiles.json").exists() else {}
SOURCES.update(TILES)
CAL_TILES = sorted(t for t in TILES if TILES[t][0] < 40_000_000)
LEDGER = RAW / "ledger.jsonl"
# Leave a 1 GB margin for documentation, failed requests and environment setup.
LIMIT = 49_000_000_000
CHUNK = 2**20


def group(key):
    if key in TILES:
        return 'tile_'
    if key in ('wh','pointsrc'):
        return 'ancillary_'
    return ''


def raw(key):
    return RAW / SOURCES[key][1].split("/")[-1]


def now():
    return dt.datetime.now(dt.timezone.utc).isoformat()


def sha(path):
    with path.open("rb") as f:
        return hashlib.file_digest(f, "sha256").hexdigest()


def spent():
    if not LEDGER.exists():
        return 0
    return sum(json.loads(l)["bytes"] for l in LEDGER.read_text().splitlines())


def append(**record):
    with (RAW/"budget.lock").open("a") as guard:
        fcntl.flock(guard, fcntl.LOCK_EX)
        if record["bytes"] > 0 and spent()+record["bytes"] > LIMIT:
            raise RuntimeError("Data budget reached")
        with LEDGER.open("a") as log:
            log.write(json.dumps(dict(utc=now(), **record))+"\n")
            log.flush()
            os.fsync(log.fileno())


def fetch(key, record=False):
    n, url = SOURCES[key]
    path = raw(key)
    manifest = DATA / (group(key)+"checksums.json")
    checks = json.loads(manifest.read_text()) if manifest.exists() else {}
    if key not in checks and not record:
        raise ValueError(f"No checksum for {key}. First acquisition requires --record.")
    if path.exists():
        if path.stat().st_size != n or sha(path) != checks[key]["sha256"]:
            raise ValueError(f"Bad local file {path}")
        print(key, "verified local", n, flush=True)
        return
    tmp = path.with_suffix(path.suffix + ".partial")
    start = tmp.stat().st_size if tmp.exists() else 0
    if spent() + n - start > LIMIT:
        raise RuntimeError("Data budget reached")
    if start < n:
        headers = {"Accept-Encoding": "identity", "User-Agent": "act-discovery/1.0 (scientific replication)"}
        if start:
            headers["Range"] = f"bytes={start}-"
        print(now(), key, "starting at", start, "of", n, flush=True)
        with requests.get(url, stream=True, timeout=(30, 120), headers=headers) as r:
            r.raise_for_status()
            if start and (r.status_code != 206 or r.headers.get("Content-Range") != f"bytes {start}-{n-1}/{n}"):
                raise ValueError("Server did not honor Range header")
            if int(r.headers.get("Content-Length", n-start)) != n-start:
                raise ValueError("Unexpected file length")
            if r.headers.get("Content-Encoding","identity") != "identity":
                raise ValueError("Unexpected additional encoding")
            # Charge before transfer and credit unread bytes on handled interruption.
            append(key=key, bytes=n-start, url=url, etag=r.headers.get("ETag"), offset=start)
            size = start
            try:
                with tmp.open("ab") as out:
                    for chunk in r.iter_content(CHUNK):
                        size += len(chunk)
                        if size > n:
                            raise ValueError("Oversize transfer")
                        out.write(chunk)
                        if size // (256*CHUNK) > (size-len(chunk)) // (256*CHUNK):
                            print(now(), key, size, flush=True)
            finally:
                append(key=key, bytes=size-n, end=size)
    if tmp.stat().st_size != n:
        raise ValueError("Short download")
    digest = sha(tmp)
    if key in checks and digest != checks[key]["sha256"]:
        raise ValueError(f"Checksum changed for {key}")
    if key not in checks:
        checks[key] = dict(sha256=digest, first_utc=now(), bytes=n, url=url)
        fresh = manifest.with_suffix(".tmp")
        fresh.write_text(json.dumps(checks, indent=2, sort_keys=True)+"\n")
        fresh.replace(manifest)
    tmp.rename(path)
    print(now(), key, digest, "cumulative bytes", spent(), flush=True)


def interrupt(signum, frame):
    raise KeyboardInterrupt(f"Received signal {signum}, retaining partial file")


if __name__ == "__main__":
    signal.signal(signal.SIGTERM, interrupt)
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("keys", nargs="+", choices=sorted(SOURCES)+["calibration"])
    p.add_argument("--record", action="store_true", help="Record new hashes on first use only")
    args = p.parse_args()
    RAW.mkdir(parents=True, exist_ok=True)
    DERIVED.mkdir(parents=True, exist_ok=True)
    for key in args.keys:
        for k in (CAL_TILES if key == 'calibration' else [key]):
            name = group(k)+"transfer.lock"
            with (RAW / name).open("a") as f:
                fcntl.flock(f, fcntl.LOCK_EX)
                for trial in range(4):
                    try:
                        fetch(k, args.record)
                        break
                    except requests.RequestException as error:
                        if trial == 3:
                            raise
                        print(now(), k, "retry", trial+1, str(error), flush=True)
                        time.sleep(2**trial)
