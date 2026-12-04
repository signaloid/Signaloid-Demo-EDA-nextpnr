# Uncertain type modifier: only values declared `uncertain double` carry a distribution, so the
# placer, router and the rest of nextpnr run as plain scalar code. Measured on the default design
# (-S 3, Atlas 64, Autocorrelation): 1.10x fewer instructions (115.1e9 to 105.0e9) with
# bit-identical outputs. The gain is small because place and route, which the pass cannot speed
# up much, dominate the run time.
ENABLE_UNCERTAIN_TYPE_MODIFIER = ON

SOURCES =\
	main.c\
	kernel.c\
	nextpnr-timing-uxhw.c\
	nextpnr-timing-monte-carlo.c\
	common.c\
	utilities.c\
	nextpnr_component.cc\
	chipdb_loader.cc\
	common/kernel/basectx.cc\
	common/kernel/bits.cc\
	common/kernel/context.cc\
	common/kernel/design_utils.cc\
	common/kernel/handle_error.cc\
	common/kernel/idstring.cc\
	common/kernel/idstringlist.cc\
	common/kernel/log.cc\
	common/kernel/nextpnr_assertions.cc\
	common/kernel/nextpnr.cc\
	common/kernel/nextpnr_namespaces.cc\
	common/kernel/nextpnr_types.cc\
	common/kernel/property.cc\
	common/kernel/report.cc\
	common/kernel/sdc.cc\
	common/kernel/sdf.cc\
	common/kernel/str_ring_buffer.cc\
	common/kernel/timing.cc\
	common/kernel/timing_log.cc\
	common/place/detail_place_core.cc\
	common/place/place_common.cc\
	common/place/placer1.cc\
	common/place/placer_heap.cc\
	common/place/placer_static.cc\
	common/place/timing_opt.cc\
	common/route/router1.cc\
	common/route/router2.cc\
	ice40/arch.cc\
	ice40/arch_place.cc\
	ice40/cells.cc\
	ice40/chains.cc\
	ice40/delay.cc\
	ice40/gfx.cc\
	ice40/pack.cc\
	ice40/pcf.cc\
	frontend/json_frontend.cc\
	json/jsonwrite.cc\
	3rdparty/json11/json11.cpp\
	3rdparty/oourafft/fftsg.cc\
	3rdparty/oourafft/fftsg2d.cc

CXXFLAGS =\
	-std=c++17\
	-D_LIBCPP_ENABLE_CXX17_REMOVED_UNARY_BINARY_FUNCTION\
	-DUSE_UXHW\
	-DNEXTPNR_NAMESPACE=nextpnr_ice40\
	-DARCHNAME=ice40\
	-DARCH_ICE40\
	-DNO_PYTHON\
	-DNO_GUI\
	-DNO_RUST\
	-DNPNR_DISABLE_THREADS\
	-DCHIPDB_ROOT='"chipdb"'\
	-Icommon/kernel\
	-Iice40\
	-Ifrontend\
	-Ijson\
	-Icommon/place\
	-Icommon/route\
	-I3rdparty/json11\
	-I3rdparty/oourafft\
	-Irust\
	-I.

#	SDKs that link against glibc (`LINK_WITH = GLIBC` in UxHw-SDK.mk, for example SDK 8.6.2)
#	pass the system libstdc++ headers with -I, not -isystem, and clang then rejects the use
#	of `__is_pod` in <type_traits>. Pass the SDK's own directories (TARGET_CXX_INCLUDES) again
#	with -isystem, with the Debian triple (x86_64-linux-gnu) in place of x86_64-unknown-linux-gnu.
#	The SDK makefile is included after this file, so the test is evaluated when CXXFLAGS is used.
CXXFLAGS += $(if $(filter GLIBC,$(LINK_WITH)),$(subst -unknown-,-,$(patsubst -I,-isystem,$(TARGET_CXX_INCLUDES))))

CFLAGS =\
	-I.
