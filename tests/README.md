# Tests

Native unit tests of the SSTA helpers. Run them with:
```sh
make test-ssta-max
```

`uxhw-sstaMax-test.c` tests `uxhw-modifications/uxhw-sstaMax.h`:
- Clark's moments of `max(A, B)` against closed forms and against a native Monte Carlo for correlated Gaussians, and the `theta = 0` case.
- Linked against the UxHw® compatibility library, every `--ssta-max` form returns the exact max of two samples, so the native Monte Carlo build is an exact reference.
- The canonical, lognormal and sparse records against Monte Carlo estimates of their means, variances and covariances.
