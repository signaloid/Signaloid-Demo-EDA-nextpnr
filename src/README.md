# Source Directory

The build directory of the Signaloid Cloud build (`src/config.mk`) and the source tree of the native build.

- `main.c`, `kernel.c`, `utilities.c`: the application driver, the UxHw® and Monte Carlo kernels, and the command-line parsing. `kernel.c` also holds the analysis that both kernels share, `runNextpnrTimingAnalysis()`.
- `nextpnr-timing-uxhw.c`/`.h`: the UxHw helper. It runs one distributional analysis and fills every selected output from it.
- `nextpnr-timing-monte-carlo.c`/`.h`: the Monte Carlo helper. It runs one analysis per iteration and returns the selected output as one sample.
- `nextpnr_component.cc`: runs nextpnr (pack, place, route) and the SSTA pass for each analysis.
- `chipdb_loader.cc`: reads the chip database from files, in place of the database that nextpnr embeds in its binary.
- `common/`, `ice40/`, `frontend/`, `json/`, `3rdparty/`, and the other architecture directories: nextpnr sources, linked from `submodules/nextpnr/` by `setup-src.sh`, with the modified files linked from `uxhw-modifications/` instead.
- `config.mk`: the source list and flags of the Signaloid Cloud build, a copy of `config-ice40.mk` with the `uncertain` type modifier turned on. Copy another `config-<arch>.mk` over it to build another architecture.

The input files are in `../inputs/`.
