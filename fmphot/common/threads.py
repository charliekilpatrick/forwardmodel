"""Cap native math threads so the process pool owns the cores.

Each photometry worker already uses one core. BLAS / OpenMP / Numba
defaults would spawn more threads inside every worker and oversubscribe
a 48-process run.
"""
import os

_THREAD_ENV = (
    'OMP_NUM_THREADS',
    'MKL_NUM_THREADS',
    'OPENBLAS_NUM_THREADS',
    'NUMEXPR_NUM_THREADS',
    'NUMBA_NUM_THREADS',
)


def pin_thread_env(n_threads=1):
    """Set thread-count environment variables if they are unset.

    Parameters
    ----------
    n_threads : int, optional
        Threads per process. Default is 1.
    """
    n = str(int(n_threads))
    for key in _THREAD_ENV:
        os.environ.setdefault(key, n)


def limit_native_threads(n_threads=1):
    """Cap already-imported BLAS/OpenMP pools in this process.

    Parameters
    ----------
    n_threads : int, optional
        Threads per process. Default is 1.
    """
    n = int(n_threads)
    for key in _THREAD_ENV:
        os.environ[key] = str(n)
    try:
        from threadpoolctl import threadpool_limits
    except ImportError:
        return
    threadpool_limits(n)


def init_worker():
    """Pool initializer: one native thread per worker process.

    Returns
    -------
    None
    """
    limit_native_threads(1)


pin_thread_env()
