"""Generate and verify deterministic SHA-256 manifest.json."""
import argparse
import hashlib
import json
import os
import sys

import guard  # noqa: F401

EXCLUDE_FILES = {"manifest.json", "cross_check"}
EXCLUDE_DIRS = {".git", "__pycache__"}
FORBIDDEN_EXTS = (".pyc", ".pyo", ".o", ".pdf", ".tex", ".bib", ".tar.gz")


def collect_hashes(root: str = ".") -> dict:
    entries = {}
    for dirpath, dirnames, filenames in os.walk(root):
        dirnames[:] = sorted(d for d in dirnames if d not in EXCLUDE_DIRS)
        for fn in sorted(filenames):
            if fn in EXCLUDE_FILES:
                continue
            if fn.endswith(FORBIDDEN_EXTS):
                sys.stderr.write(f"FORBIDDEN FILE IN REPO: {os.path.join(dirpath, fn)}\n")
                sys.exit(1)
            rel = os.path.relpath(os.path.join(dirpath, fn), root).replace(os.sep, "/")
            if rel == "src/cross_check":
                continue
            h = hashlib.sha256()
            with open(os.path.join(dirpath, fn), "rb") as f:
                for chunk in iter(lambda: f.read(65536), b""):
                    h.update(chunk)
            entries[rel] = h.hexdigest()
    return dict(sorted(entries.items()))


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument("--verify", action="store_true")
    parser.add_argument("--out", default="manifest.json")
    args = parser.parse_args()
    hashes = collect_hashes(".")
    doc = {
        "schema": "pc-manifest/1",
        "problem": "PC-13799",
        "file_count": len(hashes),
        "sha256": hashes,
    }
    rendered = json.dumps(doc, indent=2, sort_keys=True) + "\n"
    if args.verify:
        with open(args.out, "r", encoding="utf-8") as f:
            existing = f.read()
        if existing != rendered:
            old = json.loads(existing).get("sha256", {})
            diffs = [k for k in sorted(set(old) | set(hashes)) if old.get(k) != hashes.get(k)]
            sys.stderr.write(f"MANIFEST_MISMATCH files={diffs}\n")
            sys.exit(1)
        print(f"MANIFEST_VERIFY=PASS files={len(hashes)}")
    else:
        with open(args.out, "w", encoding="utf-8") as f:
            f.write(rendered)
        print(f"MANIFEST_WROTE {args.out} files={len(hashes)}")


if __name__ == "__main__":
    main()
