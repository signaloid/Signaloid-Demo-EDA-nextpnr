[<img src="https://assets.signaloid.io/add-to-signaloid-cloud-logo-dark-latest.png#gh-dark-mode-only" alt="[Add to signaloid.io]" height="30">](https://signaloid.io/repositories?connect=https://github.com/signaloid/Signaloid-Demo-EDA-nextpnr#gh-dark-mode-only)
[<img src="https://assets.signaloid.io/add-to-signaloid-cloud-logo-light-latest.png#gh-light-mode-only" alt="[Add to signaloid.io]" height="30">](https://signaloid.io/repositories?connect=https://github.com/signaloid/Signaloid-Demo-EDA-nextpnr#gh-light-mode-only)

# Statistical Static Timing Analysis for iCE40 FPGAs Using nextpnr

This application adds statistical static timing analysis (SSTA) to nextpnr[^1], the open-source FPGA place-and-route tool.
It places and routes a design, then times it with distribution enabled element delays and reports the distribution of the critical path delay, the critical path frequency, and the relative leakage.

## Overview

Process variation makes the delay of each gate and wire on an FPGA a random variable.
The timing analysis in nextpnr uses one number per delay, so it reports a single critical path delay.
Monte Carlo SSTA repeats the timing analysis for thousands of samples of every element delay.

This application replaces nextpnr's delays with distributions taken from the min:typ:max timing data of the iCE40 chip database.
When running on the Signaloid Cloud Compute Engine, a single timing analysis carries these distributions through the whole timing graph, so one run gives the distribution of the critical path delay.
The same source code also builds natively, where each run of the analysis uses one sample of every delay.

The arrival-time max at each timing node needs care.
On Signaloid's platform, a plain `std::max` compares the particle values of its inputs and returns one whole input distribution, not the distribution of the max.
The `--ssta-max` option selects other forms of the max, for example Clark's moments of the max of two Gaussians[^2] or classical canonical SSTA.

## Getting started

### Cloning the repository

The correct way to clone this repository to get the submodules is:
```sh
git clone --recursive git@github.com:signaloid/Signaloid-Demo-EDA-nextpnr.git
```

If you forgot to clone with `--recursive` and end up with empty submodule directories, you can remedy this with:
```sh
git submodule update --init
```

### Repository layout

- `submodules/nextpnr`: upstream nextpnr, unchanged.
- `uxhw-modifications/`: the nextpnr files that this application changes, and the new SSTA headers.
- `setup-src.sh`: links every nextpnr source file into `src/`, with the modified files linked from `uxhw-modifications/` instead. `src/` is committed, so only rerun it after bumping `submodules/nextpnr` or adding or removing a file in `uxhw-modifications/`.
- `src/`: the build directory. It holds the application driver (`main.c`, `kernel.c`, `utilities.c`, `nextpnr_component.cc`, `chipdb_loader.cc`) and the nextpnr source tree that `setup-src.sh` creates.
- `inputs/`: the input design and the iCE40 UP5K chip database. See [`inputs/README.md`](inputs/README.md).
- `tests/`: a native unit test of the arrival-time max.

## Running on Signaloid Cloud Developer Platform

To run this application on the [Signaloid Cloud Developer Platform](https://signaloid.io), you need a Signaloid account. You can sign up using [this link](https://get.signaloid.io).

Once you have an account, click the "add to signaloid.io" button at the top of this README to connect this repository to the platform and run the application.

The build directory is `src`, and runs start in `inputs/`.
Without design options, the application analyzes `sail.json` on the iCE40 UP5K in the SG48 package.
To analyze another design, pass paths relative to `inputs/`, for example:
```
-S 1 --json-file sail-routed-up5k-sg48.json --device-type up5k --package sg48
```

## Running locally

You can compile and run this application locally as a native Monte Carlo implementation using the GNU Scientific Library[^3] to generate samples for different input distributions.

### Prerequisites

The native build needs GNU Make, a C and C++ compiler, the Boost and Eigen3 headers, and the GNU Scientific Library (GSL).

On Linux (Debian/Ubuntu):
```bash
sudo apt-get install -y build-essential libboost-dev libeigen3-dev libgsl-dev
```

On macOS, install the Xcode Command Line Tools and then the libraries with [Homebrew](https://brew.sh):
```bash
xcode-select --install
brew install pkg-config boost eigen gsl
```

The iCE40 UP5K chip database is in `inputs/chipdb/`, and the native build uses it by default.
For other devices, build upstream nextpnr with CMake and pass its chip database directory to the build with `make local-build CHIPDB_ROOT=<path>`.

### Compilation

From the repository root:
```bash
make local-build
```

This builds the native Monte Carlo executable `demo-native-mc` at the repository root, against the UxHw® compatibility shim in `submodules/compat`.
`src/` is committed, so the build does not need to run `setup-src.sh` first.

### Execution

Run with Monte Carlo mode (required for local execution):
```bash
./demo-native-mc -S 0 -M 10
```

This runs 10 Monte Carlo iterations to calculate the critical path delay. Each iteration places, routes and times the whole design.
The results are stored in `data.out` where the first line contains execution time in microseconds (μs), and subsequent lines contain output sample values.
Set `GSL_RNG_SEED` to make the samples repeatable.

`make local-run` builds the application and runs the same command. `make test-ssta-max` runs the unit test in `tests/`.

## Command-line options

### Common options

| Short | Long | Type | Default | Description |
|-------|------|------|---------|-------------|
| `-o` | `--output` | string | - | Path to output CSV file |
| `-S` | `--select-output` | int | 3 | Select specific output (0-3): 0=critical path delay, 1=critical path frequency, 2=relative leakage, 3=all outputs |
| `-M` | `--multiple-executions` | int | 1 | Number of Monte Carlo iterations (only needed for local execution) |
| `-T` | `--time` | flag | false | Enable timing mode |
| `-j` | `--json` | flag | false | Output results in JSON format |
| `-h` | `--help` | flag | false | Display help message |

**Note**: When running on Signaloid's platform, you do not need to set `-M` greater than 1. Monte Carlo mode (`-M` greater than 1) needs a single output (`-S` 0, 1 or 2).

### Design options

| Short | Long | Type | Default | Description |
|-------|------|------|---------|-------------|
| | `--json-file` | string | `sail.json` | JSON netlist from yosys. The native build uses the absolute path of `inputs/sail.json` |
| `-d` | `--device-type` | string | `up5k` | Device type, for example `hx1k`, `lp8k` or `up5k` |
| | `--package` | string | `sg48` | Package type, for example `tq144` or `sg48`. The default applies only with the default device |
| `-p` | `--pcf-file` | string | - | Pin constraint file |
| | `--write-routed-json` | string | - | Write the placed and routed design. Reading it back with `--json-file` skips place and route |

### Timing model options

| Long | Type | Default | Description |
|------|------|---------|-------------|
| `--dist-model` | `gaussian`, `lognormal` | `gaussian` | Distribution of each element delay |
| `--ssta-max` | `particle`, `clark`, `canonical`, `propagate`, `hybrid`, `pure`, `sparse` | `particle` | Form of the arrival-time max |
| `--rho` | double | 0 | Die-wide correlation of the element delays, from 0 to 1 |
| `--delay-model` | `corner`, `alpha-power` | `corner` | `alpha-power` derives the element delays from a threshold-voltage model and also computes the relative leakage |
| `--variation` | `lowvoltage`, `multi-die`, `spatial` | `lowvoltage` | Die-level variation sources of the `alpha-power` model |
| `--quantile-grid` | int | 0 | Print `K` quantiles of every output after the other outputs |

Run `./demo-native-mc -h` for the full list, including the parameters of the low-voltage and die-variation models.

## Output types

Use the `-S` or `--select-output` option to choose which output to calculate:

| `-S` | Output | Unit |
|------|--------|------|
| 0 | Critical path delay | ns |
| 1 | Critical path frequency | MHz |
| 2 | Relative leakage, 1 at nominal (needs `--delay-model alpha-power`) | |
| 3 | All outputs (default) | |

## Other architectures

The native build also compiles nextpnr for other FPGA architectures:
```bash
make local-build ARCH=ecp5
```

`ARCH` can be `ice40` (default), `ecp5`, `machxo2`, `nexus` or `generic`.
Only `ice40` has a chip database with min:typ:max timing in this repository.
The Signaloid Cloud build reads `src/config.mk`, a copy of `src/config-ice40.mk`. Copy another `src/config-<arch>.mk` over it to build another architecture there.

---

## References

[^1]: YosysHQ. nextpnr, a portable FPGA place and route tool. https://github.com/YosysHQ/nextpnr

[^2]: C. E. Clark. 1961. The greatest of a finite set of random variables. Operations Research 9, 2, 145-162.

[^3]: [GNU Scientific Library](https://www.gnu.org/software/gsl/)
