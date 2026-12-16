#!/bin/bash
#
#  setup-src.sh — Create nextpnr source overlay under src/
#
#  [UxHw-SSTA Modification]
#
#  Symlinks all nextpnr source and header files into src/, then points the
#  links of the files modified for UxHw at uxhw-modifications/, which holds
#  the only copy of each. New UxHw-specific files are linked in the same way.
#
#  Run it after bumping submodules/nextpnr or adding or removing a file in
#  uxhw-modifications/. Edits to existing files need no rerun.
#
#  After running this script, src/ contains a complete nextpnr source tree
#  with all UxHw modifications applied, ready for compilation by both the
#  local Makefile and the SCCE build system (via config.mk).
#

set -e

SCRIPT_DIR="$(cd "$(dirname "$0")" && pwd)"

# relative_path FILE DIR: the path of FILE relative to the directory DIR, both of which must
# exist. Portable replacement for GNU "realpath --relative-to" (absent from the BSD realpath
# of macOS): both directories are resolved with "cd -P", then the common prefix is stripped.
relative_path() {
	local file_dir base common up rest
	file_dir="$(cd -P "$(dirname "$1")" && pwd)"
	base="$(cd -P "$2" && pwd)"
	common="$base"
	up=""
	while [ "$common" != "/" ] && [ "${file_dir#"$common"/}" = "$file_dir" ] && [ "$file_dir" != "$common" ]; do
		common="$(dirname "$common")"
		up="../$up"
	done
	if [ "$file_dir" = "$common" ]; then
		rest=""
	elif [ "$common" = "/" ]; then
		rest="${file_dir#/}/"
	else
		rest="${file_dir#"$common"/}/"
	fi
	printf '%s%s%s\n' "$up" "$rest" "$(basename "$1")"
}
SRC="$SCRIPT_DIR/src"
NEXTPNR="$SCRIPT_DIR/submodules/nextpnr"
MODS="$SCRIPT_DIR/uxhw-modifications"

# Directories from nextpnr to mirror into src/
NEXTPNR_DIRS=(
	common/kernel
	common/place
	common/route
	frontend
	json
	ice40
	ecp5
	machxo2
	nexus
	generic
	generic/viaduct
	generic/viaduct/example
)
# mistral and himbaechel are not mirrored: the native and Signaloid Cloud
# builds do not support them (see the Makefile).

echo "Setting up nextpnr source overlay in src/ ..."

for dir in "${NEXTPNR_DIRS[@]}"; do
	mkdir -p "$SRC/$dir"

	# Symlink all regular files (skip subdirectories like tests/)
	# Use relative paths so symlinks survive git clone on different machines.
	for f in "$NEXTPNR/$dir"/*; do
		[ -f "$f" ] || continue
		name=$(basename "$f")
		target="$SRC/$dir/$name"
		rm -f "$target"
		ln -s "$(relative_path "$f" "$SRC/$dir")" "$target"
	done
done

# Point the links of the modified files at uxhw-modifications/.

# common/kernel/ modifications (context.h, nextpnr_types.h, ssta_pass.h)
# and ice40/ modifications (arch.h, arch.cc, chipdb.py)
for dir in common/kernel ice40; do
	[ -d "$MODS/$dir" ] || continue
	for f in "$MODS/$dir"/*; do
		[ -f "$f" ] || continue
		name=$(basename "$f")
		rm -f "$SRC/$dir/$name"
		ln -s "$(relative_path "$f" "$SRC/$dir")" "$SRC/$dir/$name"
	done
done

# New UxHw headers in the include path (common/kernel/).
# These are needed by ssta_pass.h and the modified nextpnr_types.h.
for f in dist_model.h uxhw_delay_dist.h; do
	if [ -f "$MODS/$f" ]; then
		rm -f "$SRC/common/kernel/$f"
		ln -s "$(relative_path "$MODS/$f" "$SRC/common/kernel")" "$SRC/common/kernel/$f"
	fi
done

# The SSTA max header.
rm -f "$SRC/common/kernel/uxhw-sstaMax.h"
ln -s "$(relative_path "$MODS/uxhw-sstaMax.h" "$SRC/common/kernel")" "$SRC/common/kernel/uxhw-sstaMax.h"

# Symlink shared library files from submodules/ into src/
# These are needed by both the local build and SCCE build (config.mk).
for f in common.c common.h; do
	if [ -f "$SCRIPT_DIR/submodules/common/$f" ]; then
		rm -f "$SRC/$f"
		ln -s "$(relative_path "$SCRIPT_DIR/submodules/common/$f" "$SRC")" "$SRC/$f"
	fi
done

# Symlink 3rdparty sources into src/ so SCCE config.mk can reference them.
# json11 (JSON parser), oourafft (FFT for placer_heap)
THIRDPARTY_DIRS=(
	3rdparty/json11
	3rdparty/oourafft
)
for dir in "${THIRDPARTY_DIRS[@]}"; do
	mkdir -p "$SRC/$dir"
	for f in "$NEXTPNR/$dir"/*; do
		[ -f "$f" ] || continue
		name=$(basename "$f")
		target="$SRC/$dir/$name"
		rm -f "$target"
		ln -s "$(relative_path "$f" "$SRC/$dir")" "$target"
	done
done

# Symlink rust/rust.h (stub header needed by some nextpnr sources)
mkdir -p "$SRC/rust"
rm -f "$SRC/rust/rust.h"
ln -s "$(relative_path "$NEXTPNR/rust/rust.h" "$SRC/rust")" "$SRC/rust/rust.h"

echo "Source overlay ready."
echo ""
echo "Architectures: ice40 ecp5 machxo2 nexus generic"
echo ""
echo "Modified files (UxHw-SSTA), linked from uxhw-modifications/:"
echo "  common/kernel/context.h        (float setting defaults without std::to_string)"
echo "  common/kernel/nextpnr_types.h  (toDistributional() added)"
echo "  common/kernel/ssta_pass.h      (NEW — SSTA forward pass)"
echo "  common/kernel/dist_model.h     (NEW — distribution model enum)"
echo "  common/kernel/uxhw_delay_dist.h (NEW — delay distribution helpers)"
echo "  common/kernel/uxhw-sstaMax.h   (NEW — Clark / canonical SSTA max)"
echo "  ice40/arch.h                   (extended PODs, min:typ:max)"
echo "  ice40/arch.cc                  (extended cell delays)"
