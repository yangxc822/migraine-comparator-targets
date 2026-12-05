from __future__ import annotations

import concurrent.futures
import os
import shutil
import subprocess
from pathlib import Path


ROOT = Path(__file__).resolve().parents[1]
TARGET = ROOT / "data" / "raw" / "chembl" / "chembl_37_sqlite.tar.gz"
CHUNK_DIR = ROOT / "data" / "raw" / "chembl" / "chunks"
URL = (
    "https://ftp.ebi.ac.uk/pub/databases/chembl/ChEMBLdb/latest/"
    "chembl_37_sqlite.tar.gz"
)
TOTAL_SIZE = 5_764_252_857
WORKERS = 8
CHUNK_SIZE = 200 * 1024 * 1024
CURL = r"C:\Windows\System32\curl.exe"


def ranges():
    start = 0
    index = 0
    while start < TOTAL_SIZE:
        end = min(start + CHUNK_SIZE - 1, TOTAL_SIZE - 1)
        yield index, start, end
        start = end + 1
        index += 1


def download_chunk(item):
    index, start, end = item
    path = CHUNK_DIR / f"chunk_{index:03d}"
    expected = end - start + 1
    if path.exists() and path.stat().st_size == expected:
        return path
    temporary = path.with_suffix(".part")
    command = [
        CURL,
        "-fL",
        "--retry",
        "10",
        "--retry-delay",
        "2",
        "--connect-timeout",
        "30",
        "--max-time",
        "1200",
        "--range",
        f"{start}-{end}",
        "--output",
        str(temporary),
        URL,
    ]
    result = subprocess.run(command, capture_output=True, text=True)
    if result.returncode != 0:
        raise RuntimeError(
            f"Chunk {index} failed ({result.returncode}): {result.stderr[-400:]}"
        )
    if temporary.stat().st_size != expected:
        raise RuntimeError(
            f"Chunk {index} size mismatch: {temporary.stat().st_size} != {expected}"
        )
    temporary.replace(path)
    print(f"chunk {index + 1}/{len(items)}: {expected:,} bytes", flush=True)
    return path


def main():
    global items
    CHUNK_DIR.mkdir(parents=True, exist_ok=True)
    items = list(ranges())
    with concurrent.futures.ThreadPoolExecutor(max_workers=WORKERS) as executor:
        paths = list(executor.map(download_chunk, items))
    assembled = TARGET.with_suffix(".assembled")
    with assembled.open("wb") as output:
        for path in paths:
            with path.open("rb") as source:
                shutil.copyfileobj(source, output, length=8 * 1024 * 1024)
    if assembled.stat().st_size != TOTAL_SIZE:
        raise RuntimeError(
            f"Assembled size mismatch: {assembled.stat().st_size} != {TOTAL_SIZE}"
        )
    assembled.replace(TARGET)
    for path in paths:
        path.unlink(missing_ok=True)
    CHUNK_DIR.rmdir()
    print(f"Complete: {TARGET} ({TARGET.stat().st_size:,} bytes)")


if __name__ == "__main__":
    main()
