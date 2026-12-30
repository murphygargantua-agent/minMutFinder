#!/usr/bin/env python3
"""Write a semantic-release-resolved version into the version surfaces.

Called by @semantic-release/exec (prepareCmd) with the next version as $1.
Keeps the two version files in lockstep with the git tag; CI's
version-files job asserts they agree on every push.

Surfaces:
  - minMutFinder-nf/nextflow.config  (manifest { version = '...' })
  - CITATION.cff                     (version: ... and date-released: ...)
"""
import re
import sys
from datetime import datetime, timezone
from pathlib import Path


def main() -> int:
    if len(sys.argv) != 2 or not re.fullmatch(r"\d+\.\d+\.\d+", sys.argv[1]):
        print(f"sync-version: expected one X.Y.Z argument, got {sys.argv[1:]!r}", file=sys.stderr)
        return 2
    version = sys.argv[1]
    root = Path(__file__).resolve().parent.parent

    # nextflow.config: replace `version = '...'` inside the manifest block
    # only (params also has `version = false`, which must not be touched).
    config = root / "minMutFinder-nf" / "nextflow.config"
    text = config.read_text(encoding="utf-8")
    match = re.search(r"(?ms)^manifest\s*\{.*?\n\}", text)
    if not match:
        print("sync-version: manifest block not found in nextflow.config", file=sys.stderr)
        return 3
    block, n = re.subn(r"^(\s*version\s*=\s*)'[^']*'$", rf"\g<1>'{version}'", match.group(0), count=1, flags=re.M)
    if n != 1:
        print("sync-version: version line not found in manifest block", file=sys.stderr)
        return 3
    config.write_text(text[: match.start()] + block + text[match.end() :], encoding="utf-8")

    # CITATION.cff: version + date-released (today, UTC).
    citation = root / "CITATION.cff"
    text = citation.read_text(encoding="utf-8")
    text, n = re.subn(r"(?m)^version: .*$", f"version: {version}", text, count=1)
    if n != 1:
        print("sync-version: version line not found in CITATION.cff", file=sys.stderr)
        return 3
    today = datetime.now(timezone.utc).date().isoformat()
    text, n = re.subn(r"(?m)^date-released: .*$", f"date-released: {today}", text, count=1)
    if n != 1:
        print("sync-version: date-released line not found in CITATION.cff", file=sys.stderr)
        return 3
    citation.write_text(text, encoding="utf-8")

    print(f"sync-version: {version} written to nextflow.config + CITATION.cff")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
