/*
 *	Copyright (c) 2026, Signaloid.
 *
 *	Permission is hereby granted, free of charge, to any person obtaining a copy
 *	of this software and associated documentation files (the "Software"), to deal
 *	in the Software without restriction, including without limitation the rights
 *	to use, copy, modify, merge, publish, distribute, sublicense, and/or sell
 *	copies of the Software, and to permit persons to whom the Software is
 *	furnished to do so, subject to the following conditions:
 *
 *	The above copyright notice and this permission notice shall be included in all
 *	copies or substantial portions of the Software.
 *
 *	THE SOFTWARE IS PROVIDED "AS IS", WITHOUT WARRANTY OF ANY KIND, EXPRESS OR
 *	IMPLIED, INCLUDING BUT NOT LIMITED TO THE WARRANTIES OF MERCHANTABILITY,
 *	FITNESS FOR A PARTICULAR PURPOSE AND NONINFRINGEMENT. IN NO EVENT SHALL THE
 *	AUTHORS OR COPYRIGHT HOLDERS BE LIABLE FOR ANY CLAIM, DAMAGES OR OTHER
 *	LIABILITY, WHETHER IN AN ACTION OF CONTRACT, TORT OR OTHERWISE, ARISING FROM,
 *	OUT OF OR IN CONNECTION WITH THE SOFTWARE OR THE USE OR OTHER DEALINGS IN THE
 *	SOFTWARE.
 */

/*
 *	[UxHw-SSTA Modification]
 *
 *	What:  Wraps nextpnr as a component in the Signaloid demo template.
 *	       Initializes nextpnr state once (load design, run P&R), then
 *	       runs SSTA timing analysis per iteration to produce distributional
 *	       critical path delays.
 *
 *	Why:   The template's outer loop handles Monte Carlo iteration and
 *	       result aggregation. This component provides one timing analysis
 *	       pass per call. In MC mode (native), each call gets different
 *	       random samples from the compat library. In UxHw mode (SCCE),
 *	       a single call produces the full distributional result.
 *
 *	How:   nextpnr's architecture-specific code is compiled and linked
 *	       separately. The initialization sequence (load JSON netlist,
 *	       configure device, run P&R) runs once. Each call to
 *	       calculateNextpnrCriticalPath() runs the SSTA reporting pass
 *	       on the fixed routing.
 *
 *	Source:
 *	  - nextpnr: submodules/nextpnr/
 *	  - SSTA pass: uxhw-modifications/common/kernel/ssta_pass.h
 *	  - UxHw API: https://docs.signaloid.io/docs/uxhw-api/
 */

#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <fstream>
#include <iostream>
#include <memory>

/*
 *	nextpnr headers — available after setup-src.sh creates the symlink overlay.
 *	Include paths are configured in the Makefile and config.mk.
 */
#include "nextpnr.h"
#include "log.h"
#include "json_frontend.h"
#include "jsonwrite.h"
#include "ssta_pass.h"

#ifdef ARCH_ICE40
 #include "pcf.h"
#endif
/* ecp5/machxo2 apply_lpf() and nexus read_pdc() are Arch members declared in arch.h */

#include "dist_model.h"

USING_NEXTPNR_NAMESPACE


/*
 *	Distribution model global. Defined here, declared extern in dist_model.h.
 *	Set from CLI --dist-model option via utilities.c.
 */
DistModel g_dist_model = kDistModelGaussian;

/*
 *	PropagateFunction mode global. Defined here, declared extern in dist_model.h.
 *	When nonzero, ssta_max/ssta_min use UxHwDoublePropagateFunction and
 *	ssta_greater_than/ssta_less_than use UxHwDoubleSupportMin/SupportMax.
 *	Set from CLI --use-distributional-comparemax option via utilities.c.
 */
int g_use_propagate_minmax = 0;

/*
 *	[UxHw-SSTA Modification] Arrival-time max of the SSTA pass (--ssta-max), see uxhw-sstaMax.h.
 */
SstaMaxForm g_ssta_max_form = kSstaMaxFormParticle;

/*
 *	[UxHw-SSTA Modification] Die-wide correlation of element delays (--rho) and the shared
 *	source G, set once per analysis by run_ssta_analysis() (uxhw_delay_dist.h).
 */
double  g_ssta_rho              = 0.0;
uncertain double  g_ssta_global_source    = 0.0;

/*
 *	[UxHw-SSTA Modification] Low-voltage scenario (--delay-model alpha-power), set from the CLI
 *	via utilities.c, and the per-analysis leakage state (uxhw_delay_dist.h, ssta_pass.h).
 */
SstaLowVoltageSettings  g_ssta_low_voltage          = {};
uncertain double       g_ssta_lv_leakage_sum       = 0.0;
int                     g_ssta_lv_leakage_count     = 0;
int                     g_ssta_lv_has_fixed_global  = 0;
double                  g_ssta_lv_fixed_global      = 0.0;
uncertain double       g_ssta_lv_last_leakage      = 0.0;

/*
 *	[UxHw-SSTA Modification] Version 6 state (uxhw_delay_dist.h, ssta_pass.h).
 */
int             g_ssta_sources = 1;
uncertain double g_ssta_die_values[kUxHwSstaDieMaxSources] = {};
int             g_ssta_die_has_node     = 0;
UxHwSstaDieNode g_ssta_die_node         = {};
double          g_ssta_element_x        = 0.0;
double          g_ssta_element_y        = 0.0;
int             g_ssta_element_ordinal  = 0;
UxHwSstaField   g_ssta_field            = {};
uncertain double * g_ssta_cell_values      = NULL;
uncertain double * g_ssta_field_units      = NULL;
int *           g_ssta_cell_counts      = NULL;
int             g_ssta_group_counts[kUxHwSstaDieMaxSources] = {};

/*
 *	[UxHw-SSTA Modification] --quantile-grid (dist_model.h).
 */
int             g_ssta_quantile_count   = 0;
int             g_ssta_quantile_kept    = 0;
const char *    g_ssta_quantile_names[kSstaQuantileMaxKept]     = {};
uncertain double g_ssta_quantile_values[kSstaQuantileMaxKept]    = {};


/*
 *	Persistent nextpnr context, retained across MC iterations.
 *	Initialized once by nextpnrInitialize(); reused by nextpnrRunSstaAnalysis().
 */
static std::unique_ptr<Context> g_ctx;
static bool                     nextpnrInitialized = false;


/**
 *	@brief	Map device type string to architecture-specific ArchArgs.
 *
 *	Each architecture has a different ArchArgs structure. This function
 *	handles the mapping for the compiled-in architecture.
 *
 *	@param	deviceType	: Device type string (e.g., "hx1k", "up5k", "25k"). May be NULL.
 *	@param	packageType	: Package type string (e.g., "tq144", "sg48"). May be NULL.
 *	@return	ArchArgs	: Populated architecture arguments.
 */
static ArchArgs
makeArchArgs(
	const char *    deviceType,
	const char *    packageType)
{
	ArchArgs args;

#ifdef ARCH_ICE40
	args.type = ArchArgs::NONE;

	if (deviceType != NULL)
	{
		if (strcmp(deviceType, "lp384") == 0)
		{
			args.type = ArchArgs::LP384; args.package = "qn32";
		}
		else if (strcmp(deviceType, "lp1k") == 0)
		{
			args.type = ArchArgs::LP1K;  args.package = "tq144";
		}
		else if (strcmp(deviceType, "lp4k") == 0)
		{
			args.type = ArchArgs::LP4K;  args.package = "tq144";
		}
		else if (strcmp(deviceType, "lp8k") == 0)
		{
			args.type = ArchArgs::LP8K;  args.package = "ct256";
		}
		else if (strcmp(deviceType, "hx1k") == 0)
		{
			args.type = ArchArgs::HX1K;  args.package = "tq144";
		}
		else if (strcmp(deviceType, "hx4k") == 0)
		{
			args.type = ArchArgs::HX4K;  args.package = "tq144";
		}
		else if (strcmp(deviceType, "hx8k") == 0)
		{
			args.type = ArchArgs::HX8K;  args.package = "ct256";
		}
		else if (strcmp(deviceType, "up3k") == 0)
		{
			args.type = ArchArgs::UP3K;  args.package = "sg48";
		}
		else if (strcmp(deviceType, "up5k") == 0)
		{
			args.type = ArchArgs::UP5K;  args.package = "sg48";
		}
		else if (strcmp(deviceType, "u1k") == 0)
		{
			args.type = ArchArgs::U1K;   args.package = "sg48";
		}
		else if (strcmp(deviceType, "u2k") == 0)
		{
			args.type = ArchArgs::U2K;   args.package = "sg48";
		}
		else if (strcmp(deviceType, "u4k") == 0)
		{
			args.type = ArchArgs::U4K;   args.package = "sg48";
		}
	}

	if (args.type == ArchArgs::NONE)
	{
		args.type       = ArchArgs::HX1K;
		args.package    = "tq144";
	}

	if (packageType != NULL)
	{
		args.package = packageType;
	}
#endif /* ARCH_ICE40 */

#ifdef ARCH_ECP5
	args.type = ArchArgs::NONE;

	if (deviceType != NULL)
	{
		if (strcmp(deviceType, "12k") == 0)
		{
			args.type = ArchArgs::LFE5U_12F;
		}
		else if (strcmp(deviceType, "25k") == 0)
		{
			args.type = ArchArgs::LFE5U_25F;
		}
		else if (strcmp(deviceType, "45k") == 0)
		{
			args.type = ArchArgs::LFE5U_45F;
		}
		else if (strcmp(deviceType, "85k") == 0)
		{
			args.type = ArchArgs::LFE5U_85F;
		}
	}

	if (args.type == ArchArgs::NONE)
	{
		args.type = ArchArgs::LFE5U_25F;
	}

	args.package = (packageType != NULL) ? packageType : "CABGA256";
#endif /* ARCH_ECP5 */

#if defined(ARCH_MACHXO2) || defined(ARCH_NEXUS) || defined(ARCH_MISTRAL)
	args.device = (deviceType != NULL) ? deviceType : "";
#endif

#ifdef ARCH_GENERIC
	(void) deviceType;
	(void) packageType;
#endif

	return args;
}


/**
 *	@brief	Initialize nextpnr state: create context, load JSON netlist,
 *		apply constraints, run place-and-route. This runs once;
 *		subsequent calls reuse the placed-and-routed design.
 *
 *	@param	jsonPath	: Path to the JSON netlist file (from yosys).
 *	@param	deviceType	: Device type string (e.g., "hx1k", "up5k", "25k"). May be NULL.
 *	@param	constraintPath	: Path to the constraint file (.pcf/.lpf/.pdc). May be NULL.
 *	@param	packageType	: FPGA package type (e.g., "tq144", "sg48"). May be NULL.
 *	@param	writeRoutedJsonPath	: If not NULL, write the routed design there.
 */
static void
nextpnrInitialize(
	const char *    jsonPath,
	const char *    deviceType,
	const char *    constraintPath,
	const char *    packageType,
	const char *    writeRoutedJsonPath)
{
	/*
	 *	Initialize nextpnr logging to stderr.
	 */
	log_streams.clear();
	log_streams.push_back(std::make_pair(&std::cerr, LogLevel::LOG_MSG));

	/*
	 *	Create architecture context.
	 */
	ArchArgs archArgs = makeArchArgs(deviceType, packageType);
	g_ctx.reset(new Context(archArgs));

	fprintf(
		stderr, "nextpnr: Device: %s, Package: %s\n",
		deviceType != NULL ? deviceType : "(default hx1k)",
		archArgs.package.c_str()
	);

	/*
	 *	Load JSON netlist.
	 */
	if (jsonPath == NULL)
	{
		fprintf(stderr, "nextpnr: Error: No JSON netlist path provided.\n");
		exit(EXIT_FAILURE);
	}

	{
		std::ifstream jsonFile(jsonPath);

		if (!jsonFile.is_open())
		{
			fprintf(stderr, "nextpnr: Error: Cannot open JSON file: %s\n", jsonPath);
			exit(EXIT_FAILURE);
		}

		if (!parse_json(jsonFile, std::string(jsonPath), g_ctx.get()))
		{
			fprintf(stderr, "nextpnr: Error: Failed to parse JSON netlist.\n");
			exit(EXIT_FAILURE);
		}
	}

	/*
	 *	Apply pin constraints if provided.
	 *	Each architecture uses a different constraint format.
	 */
	if (constraintPath != NULL)
	{
		std::ifstream constraintFile(constraintPath);

		if (!constraintFile.is_open())
		{
			fprintf(stderr, "nextpnr: Error: Cannot open constraint file: %s\n", constraintPath);
			exit(EXIT_FAILURE);
		}

#ifdef ARCH_ICE40

		if (!apply_pcf(g_ctx.get(), std::string(constraintPath), constraintFile))
		{
			fprintf(stderr, "nextpnr: Error: Failed to apply PCF constraints.\n");
			exit(EXIT_FAILURE);
		}
#elif defined(ARCH_ECP5) || defined(ARCH_MACHXO2)

		if (!g_ctx->apply_lpf(std::string(constraintPath), constraintFile))
		{
			fprintf(stderr, "nextpnr: Error: Failed to apply LPF constraints.\n");
			exit(EXIT_FAILURE);
		}
#elif defined(ARCH_NEXUS)
		g_ctx->read_pdc(constraintFile);
#else
		fprintf(stderr, "nextpnr: Warning: Constraint files not supported for this architecture.\n");
#endif
	}

	/*
	 *	Set default P&R settings (normally done by command.cc).
	 *	These are the minimum settings required by the placer and router.
	 *	Floating-point values are string literals (the std::to_string output)
	 *	because the SCCE C++ runtime has no uncertain-typed std::to_string(float|double).
	 */
	g_ctx->settings[g_ctx->id("arch.package")]                      = archArgs.package;
	g_ctx->settings[g_ctx->id("arch.name")]                         = std::string(g_ctx->archId().c_str(g_ctx.get()));
	g_ctx->settings[g_ctx->id("arch.type")]                         = std::string(g_ctx->archArgsToId(g_ctx->archArgs()).c_str(g_ctx.get()));
	g_ctx->settings[g_ctx->id("target_freq")]                       = std::string("12000000.000000");
	g_ctx->settings[g_ctx->id("timing_driven")]                     = true;
	g_ctx->settings[g_ctx->id("slack_redist_iter")]                 = 0;
	g_ctx->settings[g_ctx->id("auto_freq")]                         = false;
	g_ctx->settings[g_ctx->id("placer")]                            = Arch::defaultPlacer;
	g_ctx->settings[g_ctx->id("placerHeap/alpha")]                  = std::string("0.100000");
	g_ctx->settings[g_ctx->id("placerHeap/beta")]                   = std::string("0.900000");
	g_ctx->settings[g_ctx->id("placerHeap/criticalityExponent")]    = std::to_string(2);
	g_ctx->settings[g_ctx->id("placerHeap/timingWeight")]           = std::to_string(10);
	g_ctx->settings[g_ctx->id("router")]                            = Arch::defaultRouter;
	g_ctx->settings[g_ctx->id("seed")] = Property(g_ctx->rngstate, 64);

	/*
	 *	Run deterministic place-and-route.
	 *	These use int (delay_t) internally — non-distributional.
	 *	The SSTA pass converts to distributional doubles after routing.
	 */
	/*
	 *	[UxHw-SSTA Modification] A JSON written by --write-routed-json carries the packed,
	 *	placed and routed design (NEXTPNR_BEL and ROUTING attributes, restored by the JSON
	 *	frontend's attributesToArchInfo(), and the "route" setting). Then place and route
	 *	are skipped, so every platform times the same routed design: floating-point
	 *	differences between hosts otherwise change the placement.
	 */
	const bool isRouted = g_ctx->settings.count(g_ctx->id("route")) != 0;

	if (isRouted)
	{
		fprintf(stderr, "nextpnr: Routed design loaded; skipping pack, place and route.\n");
	}
	else
	{
		if (!g_ctx->pack())
		{
			fprintf(stderr, "nextpnr: Error: Packing failed.\n");
			exit(EXIT_FAILURE);
		}

		if (!g_ctx->place())
		{
			fprintf(stderr, "nextpnr: Error: Placement failed.\n");
			exit(EXIT_FAILURE);
		}

		if (!g_ctx->route())
		{
			fprintf(stderr, "nextpnr: Error: Routing failed.\n");
			exit(EXIT_FAILURE);
		}
	}

	if (writeRoutedJsonPath != NULL)
	{
		std::ofstream   out(writeRoutedJsonPath);
		std::string     name(writeRoutedJsonPath);

		if (!out.is_open() || !write_json_file(out, name, g_ctx.get()))
		{
			fprintf(stderr, "nextpnr: Error: Cannot write routed design to %s\n", writeRoutedJsonPath);
			exit(EXIT_FAILURE);
		}
		fprintf(stderr, "nextpnr: Routed design written to %s\n", writeRoutedJsonPath);
	}

	nextpnrInitialized = true;
	fprintf(stderr, "nextpnr: Place-and-route complete.\n");
}


/**
 *	@brief	Run one SSTA timing analysis pass and return the critical path delay.
 *
 *	Calls the standalone SSTA forward walk from ssta_pass.h, which:
 *	  1. Initializes per-port structures from the routed design
 *	  2. Extracts cell timing arcs, converting DelayQuad → distributional double
 *	  3. Extracts routing delays, converting DelayQuad → distributional double
 *	  4. Topological sorts the port graph
 *	  5. Propagates distributional arrival times forward
 *	  6. Returns max arrival at endpoints = critical path delay
 *
 *	@return	double	: The critical path delay in nanoseconds.
 *			  In MC mode (native), this is a scalar sample.
 *			  In UxHw mode (SCCE), this carries the full distribution.
 */
static uncertain double
nextpnrRunSstaAnalysis(void)
{
	return run_ssta_analysis(g_ctx.get());
}


/*
 *	C-callable interface for the template's kernel.
 */
extern "C" {
/**
 *	@brief	Calculate nextpnr critical path delay (distributional).
 *
 *	@param	jsonPath		: Path to the JSON netlist file (from yosys).
 *	@param	deviceType		: Device type string. May be NULL.
 *	@param	constraintPath		: Path to the constraint file (.pcf/.lpf/.pdc). May be NULL.
 *	@param	packageType		: FPGA package type. May be NULL.
 *	@param	distModel		: Distribution model (kDistModelGaussian or kDistModelLognormal).
 *	@param	sstaMaxForm		: Arrival-time max (--ssta-max), see SstaMaxForm in dist_model.h.
 *	@param	rho			: Die-wide correlation of element delays (--rho).
 *	@param	writeRoutedJsonPath	: If not NULL, write the routed design there (--write-routed-json).
 *	@return	double			: Critical path delay in nanoseconds.
 */
uncertain double
calculateNextpnrCriticalPath(
	const char *    jsonPath,
	const char *    deviceType,
	const char *    constraintPath,
	const char *    packageType,
	DistModel       distModel,
	SstaMaxForm     sstaMaxForm,
	double          rho,
	const char *    writeRoutedJsonPath)
{
	g_dist_model            = distModel;
	g_ssta_rho              = rho;
	g_ssta_max_form         = sstaMaxForm;
	g_use_propagate_minmax  = (sstaMaxForm == kSstaMaxFormPropagate);

	if (!nextpnrInitialized)
	{
		nextpnrInitialize(jsonPath, deviceType, constraintPath, packageType, writeRoutedJsonPath);
	}

	return nextpnrRunSstaAnalysis();
}

/**
 *	@brief	Relative leakage L of the last analysis (--delay-model alpha-power), 1 at nominal.
 */
uncertain double
nextpnrLowVoltageLeakage(void)
{
	return g_ssta_lv_last_leakage;
}
}  /* extern "C" */
