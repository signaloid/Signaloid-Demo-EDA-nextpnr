# UxHw® Modifications for nextpnr SSTA

This directory holds the nextpnr files that this application changes, and the new headers that add statistical static timing analysis (SSTA).
`setup-src.sh` links every file of `submodules/nextpnr/` into `src/`, and links these files in place of the upstream ones.
These are the only copies, so edit them here. Rerun `setup-src.sh` only when you add or remove a file.

| File | Change | Purpose |
|------|--------|---------|
| `dist_model.h` | New | The `DistModel` and `SstaMaxForm` enums, the low-voltage settings and the SSTA globals |
| `uxhw_delay_dist.h` | New | Delay distribution helpers (Gaussian and lognormal delays from min:typ:max data) and the `ssta_max`, `ssta_min` helpers |
| `uxhw-sstaMax.h` | New | The arrival-time max forms of `--ssta-max`, canonical and sparse records, and the low-voltage and die-variation models. Self-contained C and C++. `src/common/kernel/uxhw-sstaMax.h` is a symbolic link to this file |
| `common/kernel/ssta_pass.h` | New | The post-route SSTA forward timing walk on distribution enabled `double` values |
| `common/kernel/context.h` | Changed | `setting<float>()` stores its default without `std::to_string(float)`, which the Signaloid C++ runtime does not provide for builds with the `uncertain` type modifier |
| `common/kernel/nextpnr_types.h` | Changed | Adds `DelayQuad::toDistributional()`, the point where the delays of every architecture become distributions |
| `ice40/chipdb.py` | Changed | Keeps the full min:typ:max timing data when it generates the chip database |
| `ice40/arch.h`, `ice40/arch.cc` | Changed | Reads the min:typ:max timing data of cells, wires and programmable interconnect points |

The changed nextpnr files follow the nextpnr code style, and each one has a header comment that explains the change.
The code that the change adds is in `#ifdef USE_UXHW` blocks and marked with `[UxHw-SSTA Modification]`.
