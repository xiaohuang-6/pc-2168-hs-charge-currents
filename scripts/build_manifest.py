#!/usr/bin/env python3
"""Generate or verify manifest.json with SHA-256 digests of every repository file."""
import hashlib
import json
import os
import sys
from pathlib import Path

if not __debug__ or os.environ.get("PYTHONOPTIMIZE", "") not in ("", "0"):
    sys.stderr.write("REFUSED: optimization flags (-O / PYTHONOPTIMIZE) are forbidden.\n")
    sys.exit(2)


def sha256_file(path: Path) -> str:
    h = hashlib.sha256()
    with path.open("rb") as f:
        for chunk in iter(lambda: f.read(65536), b""):
            h.update(chunk)
    return h.hexdigest()


def collect_files(root: Path):
    items = {}
    for p in sorted(root.rglob("*")):
        if not p.is_file():
            continue
        rel = p.relative_to(root).as_posix()
        if rel == "manifest.json" or rel.startswith(".git/") or rel.startswith("build/"):
            continue
        if rel.endswith(".pyc") or "__pycache__" in rel:
            continue
        items[rel] = sha256_file(p)
    return items


def main():
    root = Path(__file__).resolve().parent.parent
    mpath = root / "manifest.json"
    if "--verify" in sys.argv:
        expected = json.loads(mpath.read_text(encoding="utf-8"))["files"]
        actual = collect_files(root)
        if expected != actual:
            missing = sorted(set(expected) - set(actual))
            extra = sorted(set(actual) - set(expected))
            changed = sorted(k for k in set(expected) & set(actual) if expected[k] != actual[k])
            sys.stderr.write(f"MANIFEST MISMATCH: missing={missing} extra={extra} changed={changed}\n")
            sys.exit(1)
        print(f"MANIFEST VERIFIED: {len(actual)} files OK")
    else:
        files = collect_files(root)
        payload = {"schema": "pc-manifest/1", "file_count": len(files), "files": files}
        mpath.write_text(json.dumps(payload, indent=2, sort_keys=True) + "\n", encoding="utf-8")
        print(f"MANIFEST BUILT: {len(files)} files")


if __name__ == "__main__":
    main()
