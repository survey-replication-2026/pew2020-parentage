"""Validate replicate pairing, then regenerate the thirteen journal tables."""

import subprocess
import sys
from pathlib import Path

from naso.estimates import build_journal_tables, write_tables
from naso.replication import Frames

ROOT = Path(__file__).resolve().parents[1]


def main() -> None:
    # Cross-file products are not releasable unless the current registered
    # files pass the fail-closed Screening/Extended suffix audit.
    subprocess.run(
        [sys.executable, str(ROOT / "validation" / "audit_replicate_alignment.py")],
        cwd=ROOT,
        check=True,
    )
    paths = write_tables(build_journal_tables(Frames()))
    print(f"wrote {len(paths)} journal tables:")
    for path in paths:
        print(f"  {path}")


if __name__ == "__main__":
    main()
