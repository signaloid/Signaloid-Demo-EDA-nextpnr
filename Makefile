# Makefile for nextpnr UxHw SSTA integration
#
# [UxHw-SSTA Modification]
#
# Targets:
#   setup-src        Create the source overlay (symlinks + UxHw modifications)
#   local-build      Build the application natively (nextpnr + template + compat)
#   local-run        Build and run locally in Monte Carlo mode (-S 0 -M 10)
#   test-ssta-max    Native unit test of the Clark / canonical SSTA max
#
# Multi-architecture support:
#   make local-build ARCH=ice40        (default)
#   make local-build ARCH=ecp5
#
# The Signaloid Cloud build uses src/config.mk, a copy of src/config-ice40.mk.
# Copy another src/config-<arch>.mk over it to build another architecture there.
#
# Supported architectures: ice40, ecp5, machxo2, nexus, generic
# Deferred: mistral (needs libmistral), himbaechel (complex uarch system)
#
# Prerequisites:
#   - Boost headers (lexical_cast, functional/hash, range, optional, algorithm)
#   - Eigen3 headers (for placer_heap)
#   - GSL (for compat library Monte Carlo mode)
#   - Pre-built chipdb .bin files (set CHIPDB_ROOT; default is inputs/chipdb, which has ice40 up5k)
#
# local-build runs setup-src.sh first if the source overlay in src/ is out of date.

# --- Configuration ---

# Target architecture (default: ice40)
ARCH ?= ice40
ARCH_UPPER := $(shell echo $(ARCH) | tr a-z A-Z)

# Application binary name
APP := nextpnr-uxhw

# Test design configuration (override on command line)
TEST_JSON ?= inputs/sail.json
TEST_DEVICE ?= up5k
TEST_PACKAGE ?= sg48

# Path to pre-built chipdb .bin files.
# Default: the split ice40 chipdb in inputs/chipdb.
# Override: make local-build CHIPDB_ROOT=/path/to/chipdb
CHIPDB_ROOT ?= $(CURDIR)/inputs/chipdb

# Compiler settings
CC := gcc
CXX := g++
CFLAGS := -std=gnu99 -O2 -Wall \
	-DDEFAULT_JSON_FILE_PATH='"$(CURDIR)/inputs/sail.json"'
CXXFLAGS := -std=c++17 -O2 -Wall \
	-DUSE_UXHW \
	-DNEXTPNR_NAMESPACE=nextpnr_$(ARCH) \
	-DARCHNAME=$(ARCH) \
	-DARCH_$(ARCH_UPPER) \
	-DNO_PYTHON \
	-DNO_GUI \
	-DNO_RUST \
	-DNPNR_DISABLE_THREADS \
	-DCHIPDB_ROOT='"$(CHIPDB_ROOT)"'

# The pinned nextpnr uses std::function in router2.h, router1.cc, timing.cc and
# placer_static.cc without including <functional>. Older libstdc++ releases
# pull it in through other headers; newer ones and macOS do not. Upstream added
# the include to router2.h in 87109b99, after the pinned commit.
CXXFLAGS += -include functional

# Include paths (all relative to the setup-src overlay in src/)
NEXTPNR_INCLUDES := \
	-Isrc/common/kernel \
	-Isrc/$(ARCH) \
	-Isrc/frontend \
	-Isrc/json \
	-Isrc/common/place \
	-Isrc/common/route \
	-Isubmodules/nextpnr/3rdparty/json11 \
	-Isubmodules/nextpnr/3rdparty/oourafft \
	-Isubmodules/nextpnr/rust

GSL_CFLAGS := $(shell pkg-config --cflags gsl 2>/dev/null || echo -I/opt/local/include)
GSL_LDFLAGS := $(shell pkg-config --libs-only-L gsl 2>/dev/null || echo -L/opt/local/lib)
BOOST_CFLAGS := $(shell test -d /opt/local/libexec/boost/1.76/include && echo -I/opt/local/libexec/boost/1.76/include || pkg-config --cflags boost 2>/dev/null)

# macOS with Homebrew: Boost ships no pkg-config file, and without pkg-config
# GSL falls back to the MacPorts prefix above, so ask Homebrew instead.
ifeq ($(shell uname),Darwin)
    HOMEBREW_PREFIX := $(shell brew --prefix 2>/dev/null)
    ifneq ($(HOMEBREW_PREFIX),)
        ifeq ($(strip $(BOOST_CFLAGS)),)
            BOOST_CFLAGS := -I$(HOMEBREW_PREFIX)/include
        endif
        ifeq ($(wildcard /opt/local/include/gsl),)
            ifeq ($(shell pkg-config --exists gsl 2>/dev/null && echo yes),)
                GSL_CFLAGS  := -I$(HOMEBREW_PREFIX)/include
                GSL_LDFLAGS := -L$(HOMEBREW_PREFIX)/lib
            endif
        endif
    endif
endif

INCLUDES := -Isrc $(NEXTPNR_INCLUDES) -Isubmodules/compat -Isubmodules/common \
	$(shell pkg-config --cflags eigen3 2>/dev/null || echo -I/usr/include/eigen3) \
	$(GSL_CFLAGS) $(BOOST_CFLAGS)

# --- Source files ---

# C sources (compiled with gcc as C)
C_SRCS := \
	src/main.c \
	src/kernel.c \
	src/nextpnr-timing-uxhw.c \
	src/nextpnr-timing-monte-carlo.c \
	src/utilities.c \
	submodules/common/common.c \
	submodules/compat/uxhw.c

# Driver C++ sources
DRIVER_CXX_SRCS := \
	src/nextpnr_component.cc \
	src/chipdb_loader.cc

# nextpnr kernel sources (from setup-src overlay)
NEXTPNR_KERNEL_SRCS := \
	src/common/kernel/basectx.cc \
	src/common/kernel/bits.cc \
	src/common/kernel/context.cc \
	src/common/kernel/design_utils.cc \
	src/common/kernel/handle_error.cc \
	src/common/kernel/idstring.cc \
	src/common/kernel/idstringlist.cc \
	src/common/kernel/log.cc \
	src/common/kernel/nextpnr_assertions.cc \
	src/common/kernel/nextpnr.cc \
	src/common/kernel/nextpnr_namespaces.cc \
	src/common/kernel/nextpnr_types.cc \
	src/common/kernel/property.cc \
	src/common/kernel/report.cc \
	src/common/kernel/sdc.cc \
	src/common/kernel/sdf.cc \
	src/common/kernel/str_ring_buffer.cc \
	src/common/kernel/timing.cc \
	src/common/kernel/timing_log.cc

# nextpnr placer sources
NEXTPNR_PLACE_SRCS := \
	src/common/place/detail_place_core.cc \
	src/common/place/place_common.cc \
	src/common/place/placer1.cc \
	src/common/place/placer_heap.cc \
	src/common/place/placer_static.cc \
	src/common/place/timing_opt.cc

# nextpnr router sources
NEXTPNR_ROUTE_SRCS := \
	src/common/route/router1.cc \
	src/common/route/router2.cc

# nextpnr frontend sources
NEXTPNR_FRONTEND_SRCS := \
	src/frontend/json_frontend.cc \
	src/json/jsonwrite.cc

# nextpnr 3rdparty sources (.cpp — needs separate object list)
NEXTPNR_3RDPARTY_CPP_SRCS := \
	submodules/nextpnr/3rdparty/json11/json11.cpp

# nextpnr 3rdparty sources (.cc — added to CXX_SRCS)
NEXTPNR_3RDPARTY_CC_SRCS := \
	submodules/nextpnr/3rdparty/oourafft/fftsg.cc \
	submodules/nextpnr/3rdparty/oourafft/fftsg2d.cc

# --- Per-architecture source files ---

NEXTPNR_ICE40_SRCS := \
	src/ice40/arch.cc \
	src/ice40/arch_place.cc \
	src/ice40/cells.cc \
	src/ice40/chains.cc \
	src/ice40/delay.cc \
	src/ice40/gfx.cc \
	src/ice40/pack.cc \
	src/ice40/pcf.cc

NEXTPNR_ECP5_SRCS := \
	src/ecp5/arch.cc \
	src/ecp5/arch_place.cc \
	src/ecp5/baseconfigs.cc \
	src/ecp5/cells.cc \
	src/ecp5/config.cc \
	src/ecp5/gfx.cc \
	src/ecp5/globals.cc \
	src/ecp5/lpf.cc \
	src/ecp5/pack.cc \
	src/ecp5/pio.cc

NEXTPNR_MACHXO2_SRCS := \
	src/machxo2/arch.cc \
	src/machxo2/arch_place.cc \
	src/machxo2/baseconfigs.cc \
	src/machxo2/cells.cc \
	src/machxo2/config.cc \
	src/machxo2/gfx.cc \
	src/machxo2/globals.cc \
	src/machxo2/lpf.cc \
	src/machxo2/pack.cc \
	src/machxo2/pio.cc

NEXTPNR_NEXUS_SRCS := \
	src/nexus/arch.cc \
	src/nexus/arch_place.cc \
	src/nexus/fasm.cc \
	src/nexus/global.cc \
	src/nexus/io.cc \
	src/nexus/pack.cc \
	src/nexus/pdc.cc \
	src/nexus/pins.cc \
	src/nexus/post_place.cc

NEXTPNR_GENERIC_SRCS := \
	src/generic/arch.cc \
	src/generic/cells.cc \
	src/generic/chipdb.cc \
	src/generic/pack.cc \
	src/generic/viaduct_api.cc \
	src/generic/viaduct_helpers.cc \
	src/generic/viaduct/example/example.cc

# Select architecture sources
NEXTPNR_ARCH_SRCS := $(NEXTPNR_$(ARCH_UPPER)_SRCS)

# All C++ sources
CXX_SRCS := \
	$(DRIVER_CXX_SRCS) \
	$(NEXTPNR_KERNEL_SRCS) \
	$(NEXTPNR_PLACE_SRCS) \
	$(NEXTPNR_ROUTE_SRCS) \
	$(NEXTPNR_ARCH_SRCS) \
	$(NEXTPNR_FRONTEND_SRCS) \
	$(NEXTPNR_3RDPARTY_CC_SRCS)

# Object files, under build/<arch>/ so that the source tree and the
# submodules stay clean.
BUILD_DIR := build/$(ARCH)
C_OBJS := $(addprefix $(BUILD_DIR)/,$(C_SRCS:.c=.o))
CXX_OBJS := $(addprefix $(BUILD_DIR)/,$(CXX_SRCS:.cc=.o))
CPP_OBJS := $(addprefix $(BUILD_DIR)/,$(NEXTPNR_3RDPARTY_CPP_SRCS:.cpp=.o))

# Libraries (GSL for the compat library)
LDLIBS := $(GSL_LDFLAGS) -lgsl -lgslcblas -lm -lstdc++ -lpthread


# --- Source overlay setup ---

.PHONY: setup-src
setup-src:
	./setup-src.sh

# src/ is committed, so a fresh clone builds without setup-src.sh. Its
# modified files are links into uxhw-modifications/, so edits there need no
# rerun. Only run setup-src.sh when src/ is missing the overlay.
src/common/kernel/ssta_pass.h:
	./setup-src.sh


# --- Local (native) targets ---

.PHONY: local-build local-run clean

# The benchmarking tool runs the native build under the name demo-native-mc.
NATIVE_MC := demo-native-mc

local-build: src/common/kernel/ssta_pass.h $(APP)
	cp $(APP) $(NATIVE_MC)
	@echo "Local build complete: $(APP) (arch: $(ARCH))"

$(APP): $(C_OBJS) $(CXX_OBJS) $(CPP_OBJS)
	$(CXX) $(CXXFLAGS) -o $@ $^ $(LDLIBS)

# Compile only after setup-src.sh has finished, so that a parallel build
# does not compile a half-made source overlay.
$(C_OBJS) $(CXX_OBJS) $(CPP_OBJS): | src/common/kernel/ssta_pass.h

# Upstream placer_heap.cc calls Eigen::initParallel(), which newer Eigen
# releases mark as deprecated. Silence that warning for this file only.
$(BUILD_DIR)/src/common/place/placer_heap.o: CXXFLAGS += -Wno-deprecated-declarations

# C sources (driver, common, compat)
$(BUILD_DIR)/%.o: %.c
	@mkdir -p $(@D)
	$(CC) $(CFLAGS) $(INCLUDES) -c -o $@ $<

# C++ sources (driver and nextpnr)
$(BUILD_DIR)/%.o: %.cc
	@mkdir -p $(@D)
	$(CXX) $(CXXFLAGS) $(INCLUDES) -c -o $@ $<

# .cpp sources (3rdparty)
$(BUILD_DIR)/%.o: %.cpp
	@mkdir -p $(@D)
	$(CXX) $(CXXFLAGS) $(INCLUDES) -c -o $@ $<

local-run: local-build
	./$(NATIVE_MC) -S 0 -M 10 \
	    --dist-model gaussian \
	    --json-file $(TEST_JSON) \
	    --device-type $(TEST_DEVICE) \
	    --package $(TEST_PACKAGE)

# --- Unit test of the SSTA max (uxhw-modifications/uxhw-sstaMax.h) ---

.PHONY: test-ssta-max

tests/uxhw-sstaMax-test: tests/uxhw-sstaMax-test.c uxhw-modifications/uxhw-sstaMax.h submodules/compat/uxhw.c
	$(CC) -std=gnu99 -O2 -Wall -Werror -Iuxhw-modifications -Isubmodules/compat -c -o tests/uxhw-sstaMax-test.o tests/uxhw-sstaMax-test.c
	$(CC) -std=gnu99 -O2 -Wall -Wextra -Werror $(GSL_CFLAGS) -c -o tests/uxhw-compat.o submodules/compat/uxhw.c
	$(CC) -o $@ tests/uxhw-sstaMax-test.o tests/uxhw-compat.o $(GSL_LDFLAGS) -lgsl -lgslcblas -lm
	$(CXX) -std=c++17 -fsyntax-only -x c++ -Wall -Werror -Wno-unused-function -Iuxhw-modifications uxhw-modifications/uxhw-sstaMax.h

test-ssta-max: tests/uxhw-sstaMax-test
	./tests/uxhw-sstaMax-test

# --- Clean ---

clean:
	rm -f $(APP) $(NATIVE_MC)
	rm -f tests/uxhw-sstaMax-test tests/*.o
	rm -rf build
