"""Evaluate ground shift against an explicit remote reference."""

from ..physics.common import command
from . import schema_for, solve


def main(argv=None):
    return command(__doc__, solve, schema_for, argv)


if __name__ == "__main__":
    raise SystemExit(main())
