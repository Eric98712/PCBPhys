"""Inspect passive model cards and evaluate explicit operating points."""

from ..physics.common import command
from . import catalog, schema_for, solve


def main(argv=None):
    return command(__doc__, solve, schema_for, argv, catalog=catalog)


if __name__ == "__main__":
    raise SystemExit(main())
