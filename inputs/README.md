# Input Files

- `sail.json`: the SAIL design as a yosys JSON netlist, for the iCE40 UP5K in the SG48 package (`--device-type up5k --package sg48`).
- `sail-routed-up5k-sg48.json`: the same design after native place and route (`--write-routed-json`). Reading it with `--json-file` skips place and route.
- `chipdb/ice40/chipdb-5k.bin.partaa`, `chipdb-5k.bin.partab`: the iCE40 UP5K chipdb with min:typ:max timing, split in two parts. `src/chipdb_loader.cc` joins them. The native build uses this directory by default (`CHIPDB_ROOT`).

On the Signaloid Cloud, runs start in this directory, so paths are relative to it (for example `--json-file sail.json`).
