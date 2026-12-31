Forking after OpenBLAS has started its threads no longer stalls the next factorization. Every loaded OpenBLAS, including the copy bundled with NumPy, drops to one thread across the fork.
