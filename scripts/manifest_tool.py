#!/usr/bin/env python3
"""SHA-256 manifest generator and strict verifier."""
import hashlib
import json
import os
import sys

if not __debug__ or sys.flags.optimize:
    sys.stderr.write("ERROR: Optimized mode (-O / PYTHONOPTIMIZE) is forbidden.\n")
    raise SystemExit(2)

SKIP_FILES = {"manifest.json"}
SKIP_DIRS = {".git", "__pycache__"}


def sha256_file(path):
    h = hashlib.sha256()
    with open(path, "rb") as f:
        for chunk in iter(lambda: f.read(65536), b""):
            h.update(chunk)
    return h.hexdigest()


def collect_files(root="."):
    items = {}
    for dp, dns, fns in os.walk(root):
        dns[:] = sorted(d for d in dns if d not in SKIP_DIRS)
        for fn in sorted(fns):
            if fn in SKIP_FILES or fn.endswith(".pyc"):
                continue
            full = os.path.join(dp, fn)
            rel = os.path.relpath(full, root).replace(os.sep, "/")
            if rel.startswith("./"):
                rel = rel[2:]
            # skip compiled scratch binary if accidentally present
            if rel in ("cpp/cross_check", "cross_check"):
                continue
            items[rel] = sha256_file(full)
    return dict(sorted(items.items()))


def main():
    mode = sys.argv[1] if len(sys.argv) > 1 else "verify"
    if mode == "build":
        items = collect_files(".")
        with open("manifest.json", "w") as f:
            json.dump({"schema": "pc-manifest/1", "file_count": len(items), "files": items}, f, indent=2)
            f.write("\n")
        print(f"MANIFEST BUILT: {len(items)} files")
    elif mode == "verify":
        with open("manifest.json") as f:
            mf = json.load(f)
        expected = mf["files"]
        actual = collect_files(".")
        if set(expected.keys()) != set(actual.keys()):
            missing = sorted(set(expected.keys()) - set(actual.keys()))
            extra = sorted(set(actual.keys()) - set(expected.keys()))
            sys.stderr.write(f"MANIFEST MISMATCH: missing={missing} extra={extra}\n")
            raise SystemExit(1)
        for k, v in expected.items():
            if actual[k] != v:
                sys.stderr.write(f"MANIFEST SHA256 FAIL: {k} expected={v} actual={actual[k]}\n")
                raise SystemExit(1)
        print(f"MANIFEST VERIFIED: {len(expected)} files")
    else:
        raise SystemExit(2)


if __name__ == "__main__":
    main()
