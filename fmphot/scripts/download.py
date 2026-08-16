"""Console entry point for ``fmphot-download``.

See :func:`fmphot.common.download.main`.
"""
import fmphot.common.threads  # noqa: F401
from fmphot.common.download import main

if __name__ == '__main__':
    main()
