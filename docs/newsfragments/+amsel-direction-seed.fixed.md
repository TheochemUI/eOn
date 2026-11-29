`[amsel] direction_seed` below zero is rejected when the configuration is read. It used to fail with an `OverflowError` at the first saddle search.
