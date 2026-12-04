# Submodules

## Common utility routines (`common`)
This submodule contains the files `common.c/h` that are symlinked to from `src/`.
The files `common.c/h` contain utility methods for parsing, setting, and reporting
the usage of command-line arguments common to all of our C/C++ demo applications,
as well as other methods that we commonly make use across our C/C++ demo applications,
e.g., standard methods for I/O handling.

## UxHw® compatibility for native execution (`compat`)
This submodule contains the files `uxhw.c/h` that are symlinked to from `src/`.
The files `uxhw.c/h` contain methods that implement the probabilistic versions
of the methods in the UxHw API (e.g., `UxHwDoubleGaussDist`) and uses the
GNU Scientific Library (GSL) random number generators to achieve that. This
allows building our C/C++ demo applications natively (i.e., on conventional architectures)
and running native Monte Carlo evaluations of our C/C++ demo applications
without modifying the source code.

## nextpnr (`nextpnr`)
Upstream [nextpnr](https://github.com/YosysHQ/nextpnr), unchanged. `setup-src.sh` links its sources into `src/`.

## Eigen (`eigen`)
The [Eigen](https://eigen.tuxfamily.org) headers that the nextpnr analytic placer needs. The Signaloid Cloud build uses them through the `src/Eigen` link.
The native build uses the Eigen3 headers of the host.

## Project IceStorm (`icestorm`)
[Project IceStorm](https://github.com/YosysHQ/icestorm), the source of the iCE40 timing data in the chip database in `inputs/chipdb/`.
The build does not use it.
