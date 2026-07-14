"""Regenerate only the twelve tables used by the journal manuscript."""

from naso.estimates import build_journal_tables, write_tables
from naso.replication import Frames


def main() -> None:
    paths = write_tables(build_journal_tables(Frames()))
    print(f"wrote {len(paths)} journal tables:")
    for path in paths:
        print(f"  {path}")


if __name__ == "__main__":
    main()
