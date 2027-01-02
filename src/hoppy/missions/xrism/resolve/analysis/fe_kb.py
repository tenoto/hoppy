"""Fit Resolve Fe K-beta with the XSPEC zbfekblor line profile."""

from .fe_ka import main as _fit_line


def main(argv=None):
    return _fit_line(argv, line='kb')


if __name__ == '__main__':
    raise SystemExit(main())
