Traceback (most recent call last):
  File "<frozen runpy>", line 203, in _run_module_as_main
  File "<frozen runpy>", line 88, in _run_code
  File "/home/giova/z3st/z3st/__main__.py", line 14, in <module>
    from mpi4py import MPI
  File "<frozen importlib._bootstrap>", line 1371, in _find_and_load
  File "<frozen importlib._bootstrap>", line 1333, in _find_and_load_unlocked
  File "<frozen importlib._bootstrap>", line 1267, in _find_spec
  File "/home/giova/miniconda3/lib/python3.14/site-packages/mpi4py/_mpiabi.py", line 290, in find_spec
    mpiabi_suffix = _get_mpiabi_suffix(fullname)
  File "/home/giova/miniconda3/lib/python3.14/site-packages/mpi4py/_mpiabi.py", line 276, in _get_mpiabi_suffix
    mpiabi = _get_mpiabi()
  File "/home/giova/miniconda3/lib/python3.14/site-packages/mpi4py/_mpiabi.py", line 258, in _get_mpiabi
    mpiabi = _get_mpiabi_from_libmpi(libmpi)
  File "/home/giova/miniconda3/lib/python3.14/site-packages/mpi4py/_mpiabi.py", line 217, in _get_mpiabi_from_libmpi
    lib = _dlopen_libmpi(libmpi)
  File "/home/giova/miniconda3/lib/python3.14/site-packages/mpi4py/_mpiabi.py", line 210, in _dlopen_libmpi
    raise RuntimeError("\n".join(errors))
RuntimeError: cannot load MPI library
/home/giova/.local/lib: cannot open shared object file: No such file or directory
/home/giova/miniconda3/lib/libmpi.so: cannot open shared object file: No such file or directory
/home/giova/miniconda3/lib/libmpi.so.12: cannot open shared object file: No such file or directory
/home/giova/miniconda3/lib/libmpi.so.40: cannot open shared object file: No such file or directory
libmpi.so: cannot open shared object file: No such file or directory
libmpi.so.12: cannot open shared object file: No such file or directory
libmpi.so.40: cannot open shared object file: No such file or directory
