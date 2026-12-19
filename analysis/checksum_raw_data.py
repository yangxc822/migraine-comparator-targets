from __future__ import annotations

import concurrent.futures
import hashlib
import json
from pathlib import Path


ROOT = Path(__file__).resolve().parents[1]
RAW = ROOT / "data" / "raw"
OUTPUT = ROOT / "data" / "raw_sha256.json"
MANIFEST = ROOT / "data" / "download_manifest.json"


def sha256(path: Path) -> dict:
    digest = hashlib.sha256()
    with path.open("rb") as handle:
        while chunk := handle.read(8 * 1024 * 1024):
            digest.update(chunk)
    return {
        "path": path.relative_to(ROOT).as_posix(),
        "relative_path": path.relative_to(RAW).as_posix(),
        "bytes": path.stat().st_size,
        "sha256": digest.hexdigest(),
    }


def main() -> None:
    files = sorted(path for path in RAW.rglob("*") if path.is_file())
    with concurrent.futures.ThreadPoolExecutor(max_workers=4) as executor:
        records = list(executor.map(sha256, files))
    with OUTPUT.open("w", encoding="utf-8") as handle:
        json.dump(records, handle, ensure_ascii=False, indent=2)

    with MANIFEST.open("r", encoding="utf-8") as handle:
        manifest = json.load(handle)
    hashes = {
        Path(record["path"]).name: record["sha256"] for record in records
    }
    for row in manifest["files"]:
        row["sha256"] = hashes.get(Path(row["path"]).name)
    with MANIFEST.open("w", encoding="utf-8") as handle:
        json.dump(manifest, handle, ensure_ascii=False, indent=2)
    print(f"Hashed {len(records)} files -> {OUTPUT}")


if __name__ == "__main__":
    main()
