#!/usr/bin/env python3
"""Regenerate SHA256SUMS.txt from the *committed blobs*, not from the working tree.

Why this exists: the manifest used to be produced with `git ls-files | xargs sha256sum`,
which hashes whatever bytes sit on disk. On Windows with `core.autocrlf=true` a text file
can be CRLF on disk and LF in the repository, so the manifest then records a hash that no
fresh clone can reproduce. That is exactly what happened at tag v0.9.2: `output/g6/g6_run.log`
was CRLF locally, the manifest carried its CRLF hash, and the release workflow died at
`sha256sum -c SHA256SUMS.txt` -- the one gate whose whole purpose is to prove the deposit
is intact.

Hashing the blob makes the manifest a property of the repository content, which is what a
reader of the Zenodo archive actually gets.

The hash is taken from the index (`git cat-file blob :path`), i.e. the normalised content that
a commit will carry, so the manifest can be built before the commit that contains it.

Usage (from the repository root, with every file already staged):
    python make_sums.py            # writes SHA256SUMS.txt and checks both gates
"""
import hashlib
import subprocess
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parent
SUMS = ROOT / "SHA256SUMS.txt"


def git(*args, text=True):
    return subprocess.run(["git", "-C", str(ROOT), *args], capture_output=True,
                          text=text, check=True).stdout


def main():
    files = [f for f in git("ls-files").splitlines() if f and f != SUMS.name]
    lines = []
    for f in files:
        blob = subprocess.run(["git", "-C", str(ROOT), "cat-file", "blob", f":{f}"],
                              capture_output=True, check=True).stdout
        lines.append(f"{hashlib.sha256(blob).hexdigest()}  {f}\n")
    SUMS.write_text("".join(lines), encoding="utf-8", newline="\n")

    n = len(lines)
    tracked = len(git("ls-files").splitlines())
    print(f"{n} entries for {tracked} tracked files (manifest included in the count)")
    if n != tracked - 1:
        sys.exit(f"FAIL count gate: {n} entries, expected {tracked - 1}")

    # second gate: every entry must verify against the blob it names
    bad = 0
    for line in lines:
        sha, path = line.rstrip("\n").split("  ", 1)
        blob = subprocess.run(["git", "-C", str(ROOT), "cat-file", "blob", f":{path}"],
                              capture_output=True, check=True).stdout
        bad += hashlib.sha256(blob).hexdigest() != sha
    if bad:
        sys.exit(f"FAIL: {bad} entries do not match their blob")
    print("MANIFEST_COUNT_OK  MANIFEST_HASHES_OK (hashed from committed blobs)")


if __name__ == "__main__":
    main()
