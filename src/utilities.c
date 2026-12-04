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

#include <math.h>
#include <ctype.h>
#include <unistd.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <getopt.h>
#include <errno.h>
#include <uxhw.h>
#include <assert.h>
#include "utilities.h"
#include "common.h"

void
printUsage(void)
{
	fprintf(stderr, "Example: nextpnr UxHw SSTA. Statistical Static Timing Analysis for iCE40 FPGAs\n");
	fprintf(stderr, "Usage: Valid command-line arguments are:\n");
	fprintf(
		stderr,
		"\t[-o, --output <Path to output CSV file : str>] (Specify the output file.)\n"
		"\t[-S, --select-output <output : int (Default: %d)>] (Compute 0-indexed output. Calculate all possible outputs if equal to %d.)\n"
		"\t[-M, --multiple-executions <Number of executions : int (Default: 1)>] (Repeated execute kernel for benchmarking.)\n"
		"\t[-T, --time] (Timing mode: Times and prints the timing of the kernel execution.)\n"
		"\t[-j, --json] (Print output in JSON format.)\n"
		"\t[-h, --help] (Display this help message.)\n",
		kOutputVariableIndexMax,
		kOutputVariableIndexMax
	);
	fprintf(
		stderr,
		"	[--json-file <path to JSON netlist from yosys: str (Default: "DEFAULT_JSON_FILE_PATH")>]\n"
		"	[-d, --device-type <device type (e.g., hx1k, lp8k, up5k): str (Default: "DEFAULT_DEVICE_TYPE")>]\n"
		"	[-p, --pcf-file <path to .pcf pin constraint file: str>]\n"
		"	[--package <FPGA package type (e.g., tq144, sg48): str (Default: "DEFAULT_PACKAGE_TYPE" with the default device)>]\n"
		"	[--dist-model <gaussian|lognormal (Default: gaussian)>]\n"
		"	[--ssta-max <particle|clark|canonical|propagate|hybrid|pure|sparse (Default: particle)>]\n"
		"	[--rho <die-wide correlation of element delays, 0 <= rho <= 1 (Default: 0)>]\n"
		"	[--write-routed-json <path: write the placed and routed design; reading it back with --json-file skips place and route>]\n"
		"	[--use-distributional-comparemax (same as --ssta-max propagate)]\n"
		"	[--delay-model <corner|alpha-power (Default: corner)>]\n"
		"	[--vdd V (0.8)] [--vth0 V (0.30)] [--alpha a (1.3)] [--sigma-global V (0.015)]\n"
		"	[--mixture-delta V (0.0225)] [--sigma-local V (0.020)] [--slope-factor n (1.5)]\n"
		"	[--thermal-voltage V (0.0259)] [--truncation sd (6)] [--lv-leakage-local <sum|clt>]\n"
		"	[--lv-global-points g1,g2,...] [--lv-harness] [--lv-delay-limits T1,...]\n"
		"	[--lv-leakage-limits L1,...] [--lv-frequency-bins f1,f2,f3 --lv-prices p1,p2,p3 --lv-leakage-reject L]\n"
		"	[--variation <lowvoltage|multi-die|spatial (Default: lowvoltage; needs --delay-model alpha-power)>]\n"
		"	[--die-sources m (multi-die: 1..12, Default: 4)] [--die-nodes <tensor:K|smolyak:L|qmc:N:SEED|hybrid:K|global:K>]\n"
		"	[--spatial-lambda l (fraction of the die, Default: 0.2)] [--spatial-components K (0: all)] [--endpoints]\n"
		"	[--quantile-grid K (print UxHwDoubleQuantile of every output at the K midpoints (i + 0.5) / K, after every other output)]\n"
		"	[--die-options key=value,... (uxhw-sstaMax.h Version 6: droop-median, droop-log-sigma, temperature-low,\n"
		"	 temperature-high, temperature-reference, mobility-exponent, threshold-temperature-coefficient,\n"
		"	 length-sigma, threshold-roll-off, extra-sigma, field-sigma, field-grid)] [--lv-harness-grid N (Default: 201)]\n"
	);
	fprintf(stderr, "\n");

	return;
}

/**
 *	@brief	Set the default values for the command line arguments.
 *
 *	@param	arguments	: command line arguments pointer.
 *	@return			: `kCommonConstantReturnTypeSuccess` if successful, else `kCommonConstantReturnTypeError`.
 */
static CommonConstantReturnType
setDefaultCommandLineArguments(CommandLineArguments * arguments)
{
	if (arguments == NULL)
	{
		fprintf(stderr, "Error: The provided pointer to arguments is NULL.\n");

		return kCommonConstantReturnTypeError;
	}

	/*
	 *	Older GCC versions have a bug which gives a spurious warning for the C universal zero
	 *	initializer `{0}`. Any workaround makes the code less portable or prevents the common code
	 *	from adding new fields to the `CommonCommandLineArguments` struct. Therefore, we surpress
	 *	this warning.
	 *
	 *	See https://gcc.gnu.org/bugzilla/show_bug.cgi?id=53119.
	 */
#pragma GCC diagnostic push
#pragma GCC diagnostic ignored "-Wmissing-braces"
	*arguments = (CommandLineArguments) {
		.common             = (CommonCommandLineArguments) { 0 },
		.kernelParameters   = (KernelParameters) {
			.distModel          = kDistModelGaussian,
			.sstaMaxForm        = kSstaMaxFormParticle,
			.rho                = 0.0,
			.hasWriteRoutedJson = false,
			.hasJsonFile        = false,
			.hasDeviceType      = false,
			.hasPcfFile         = false,
			.hasPackageType     = false,
		},
	};
#pragma GCC diagnostic pop

	return kCommonConstantReturnTypeSuccess;
}

/*
 *	[UxHw-SSTA Modification] Parse one number (0 on success).
 */
static int
parseNumber(const char * text, double *  value)
{
	char * end = NULL;

	*value = strtod(text, &end);

	return ((end == text) || (*end != '\0') || !isfinite(*value)) ? -1 : 0;
}

/*
 *	[UxHw-SSTA Modification] Parse a comma-separated list of at most maxCount numbers; returns
 *	the count, or -1 on a malformed list.
 */
static int
parseList(const char * text, double *  values, int maxCount)
{
	int             count   = 0;
	const char *    cursor  = text;

	while (*cursor != '\0')
	{
		char * end = NULL;

		if (count >= maxCount)
		{
			return -1;
		}
		values[count] = strtod(cursor, &end);

		if ((end == cursor) || !isfinite(values[count]))
		{
			return -1;
		}
		count++;

		if (*end == ',')
		{
			end++;
		}
		else if (*end != '\0')
		{
			return -1;
		}
		cursor = end;
	}

	return count;
}

CommonConstantReturnType
getCommandLineArguments(int argc, char *  argv[], CommandLineArguments *  arguments)
{
	const char *    jsonFileArg             = NULL;
	const char *    deviceTypeArg           = NULL;
	const char *    pcfFileArg              = NULL;
	const char *    packageTypeArg          = NULL;
	const char *    distModelArg            = NULL;
	bool            usePropagateFound       = false;
	const char *    sstaMaxArg              = NULL;
	const char *    rhoArg                  = NULL;
	const char *    writeRoutedJsonArg      = NULL;
	const char *    delayModelArg           = NULL;
	const char *    lowVoltageNumberArgs[9] = { NULL };
	const char *    leakageLocalArg         = NULL;
	const char *    globalPointsArg         = NULL;
	bool            harnessFound            = false;
	const char *    delayLimitsArg          = NULL;
	const char *    leakageLimitsArg        = NULL;
	const char *    frequencyBinsArg        = NULL;
	const char *    pricesArg               = NULL;
	const char *    leakageRejectArg        = NULL;
	const char *    variationArg            = NULL;
	const char *    dieSourcesArg           = NULL;
	const char *    dieNodesArg             = NULL;
	const char *    spatialLambdaArg        = NULL;
	const char *    spatialComponentsArg    = NULL;
	const char *    dieOptionsArg           = NULL;
	const char *    harnessGridArg          = NULL;
	bool            endpointsFound          = false;
	const char *    quantileGridArg         = NULL;

	if (arguments == NULL)
	{
		fprintf(stderr, "Error: The provided pointer to arguments is NULL.\n");

		return kCommonConstantReturnTypeError;
	}

	if (setDefaultCommandLineArguments(arguments) != kCommonConstantReturnTypeSuccess)
	{
		return kCommonConstantReturnTypeError;
	}

	/*
	 *	Each entry is { option, alternative, has argument, found argument, found option }.
	 */
	DemoOption options[] = {
		{ "json-file",                     NULL, true,  &jsonFileArg,             NULL               },
		{ "device-type",                   "d",  true,  &deviceTypeArg,           NULL               },
		{ "pcf-file",                      "p",  true,  &pcfFileArg,              NULL               },
		{ "package",                       NULL, true,  &packageTypeArg,          NULL               },
		{ "dist-model",                    NULL, true,  &distModelArg,            NULL               },
		{ "use-distributional-comparemax", NULL, false, NULL,                     &usePropagateFound },
		{ "ssta-max",                      NULL, true,  &sstaMaxArg,              NULL               },
		{ "rho",                           NULL, true,  &rhoArg,                  NULL               },
		{ "write-routed-json",             NULL, true,  &writeRoutedJsonArg,      NULL               },
		{ "delay-model",                   NULL, true,  &delayModelArg,           NULL               },
		{ "vdd",                           NULL, true,  &lowVoltageNumberArgs[0], NULL               },
		{ "vth0",                          NULL, true,  &lowVoltageNumberArgs[1], NULL               },
		{ "alpha",                         NULL, true,  &lowVoltageNumberArgs[2], NULL               },
		{ "sigma-global",                  NULL, true,  &lowVoltageNumberArgs[3], NULL               },
		{ "mixture-delta",                 NULL, true,  &lowVoltageNumberArgs[4], NULL               },
		{ "sigma-local",                   NULL, true,  &lowVoltageNumberArgs[5], NULL               },
		{ "slope-factor",                  NULL, true,  &lowVoltageNumberArgs[6], NULL               },
		{ "thermal-voltage",               NULL, true,  &lowVoltageNumberArgs[7], NULL               },
		{ "truncation",                    NULL, true,  &lowVoltageNumberArgs[8], NULL               },
		{ "lv-leakage-local",              NULL, true,  &leakageLocalArg,         NULL               },
		{ "lv-global-points",              NULL, true,  &globalPointsArg,         NULL               },
		{ "lv-harness",                    NULL, false, NULL,                     &harnessFound      },
		{ "lv-delay-limits",               NULL, true,  &delayLimitsArg,          NULL               },
		{ "lv-leakage-limits",             NULL, true,  &leakageLimitsArg,        NULL               },
		{ "lv-frequency-bins",             NULL, true,  &frequencyBinsArg,        NULL               },
		{ "lv-prices",                     NULL, true,  &pricesArg,               NULL               },
		{ "lv-leakage-reject",             NULL, true,  &leakageRejectArg,        NULL               },
		{ "variation",                     NULL, true,  &variationArg,            NULL               },
		{ "die-sources",                   NULL, true,  &dieSourcesArg,           NULL               },
		{ "die-nodes",                     NULL, true,  &dieNodesArg,             NULL               },
		{ "spatial-lambda",                NULL, true,  &spatialLambdaArg,        NULL               },
		{ "spatial-components",            NULL, true,  &spatialComponentsArg,    NULL               },
		{ "die-options",                   NULL, true,  &dieOptionsArg,           NULL               },
		{ "lv-harness-grid",               NULL, true,  &harnessGridArg,          NULL               },
		{ "endpoints",                     NULL, false, NULL,                     &endpointsFound    },
		{ "quantile-grid",                 NULL, true,  &quantileGridArg,         NULL               },
		{ 0 },
	};

	if (parseArgs(argc, argv, &arguments->common, options) != kCommonConstantReturnTypeSuccess)
	{
		fprintf(stderr, "Error: Parsing command line arguments failed.\n");
		printUsage();

		return kCommonConstantReturnTypeError;
	}

	if (arguments->common.isHelpEnabled)
	{
		printUsage();

		exit(EXIT_SUCCESS);
	}

	/*
	 *	If no output is selected, set `outputSelect` to `kOutputVariableIndexMax`.
	 *	This triggers the demo to compute all outputs.
	 */
	if (!arguments->common.isOutputSelected)
	{
		arguments->common.outputSelect = kOutputVariableIndexMax;
	}

	/*
	 *	When all outputs are selected, we cannot be in Monte Carlo mode.
	 */
	if (arguments->common.outputSelect == kOutputVariableIndexMax)
	{
		if (arguments->common.isMonteCarloMode)
		{
			fprintf(stderr, "Error: Please select a single output when in Monte Carlo mode.\n");

			return kCommonConstantReturnTypeError;
		}
	}
	/*
	 *	Selected output can never be greater than `kOutputVariableIndexMax`.
	 */
	else if (arguments->common.outputSelect > kOutputVariableIndexMax)
	{
		fprintf(stderr, "Error: Wrong output selection.\n");

		return kCommonConstantReturnTypeError;
	}

	if (arguments->common.isInputFromFileEnabled)
	{
		fprintf(stderr, "Error: Reading inputs from CSV file is not supported.\n");

		return kCommonConstantReturnTypeError;
	}

	if (arguments->common.isVerbose)
	{
		fprintf(stderr, "Warning: Verbose mode not supported. Continuing in non-verbose mode.\n");
	}

	/*
	 *	Parse nextpnr-specific arguments.
	 */
	if (jsonFileArg != NULL)
	{
		int ret = snprintf(arguments->kernelParameters.jsonFilePath, kCommonConstantMaxCharsPerFilepath, "%s", jsonFileArg);

		if ((ret < 0) || (ret >= kCommonConstantMaxCharsPerFilepath))
		{
			fprintf(stderr, "Error: JSON file path too long.\n");
			printUsage();

			return kCommonConstantReturnTypeError;
		}

		arguments->kernelParameters.hasJsonFile = true;
	}

	if (deviceTypeArg != NULL)
	{
		int ret = snprintf(arguments->kernelParameters.deviceType, kCommonConstantMaxCharsPerFilepath, "%s", deviceTypeArg);

		if ((ret < 0) || (ret >= kCommonConstantMaxCharsPerFilepath))
		{
			fprintf(stderr, "Error: Device type string too long.\n");
			printUsage();

			return kCommonConstantReturnTypeError;
		}

		arguments->kernelParameters.hasDeviceType = true;
	}

	if (pcfFileArg != NULL)
	{
		int ret = snprintf(arguments->kernelParameters.pcfFilePath, kCommonConstantMaxCharsPerFilepath, "%s", pcfFileArg);

		if ((ret < 0) || (ret >= kCommonConstantMaxCharsPerFilepath))
		{
			fprintf(stderr, "Error: PCF file path too long.\n");
			printUsage();

			return kCommonConstantReturnTypeError;
		}

		arguments->kernelParameters.hasPcfFile = true;
	}

	if (packageTypeArg != NULL)
	{
		int ret = snprintf(arguments->kernelParameters.packageType, kCommonConstantMaxCharsPerFilepath, "%s", packageTypeArg);

		if ((ret < 0) || (ret >= kCommonConstantMaxCharsPerFilepath))
		{
			fprintf(stderr, "Error: Package type string too long.\n");
			printUsage();

			return kCommonConstantReturnTypeError;
		}

		arguments->kernelParameters.hasPackageType = true;
	}

	/*
	 *	Defaults: the smallest committed design (inputs/sail.json, iCE40 UP5K,
	 *	SG48), so that a run without design arguments works. The package
	 *	default applies only with the default device. Other devices pick
	 *	their own default package.
	 */
	if (!arguments->kernelParameters.hasJsonFile)
	{
		snprintf(arguments->kernelParameters.jsonFilePath, kCommonConstantMaxCharsPerFilepath, "%s", DEFAULT_JSON_FILE_PATH);
		arguments->kernelParameters.hasJsonFile = true;
	}

	if (!arguments->kernelParameters.hasDeviceType)
	{
		snprintf(arguments->kernelParameters.deviceType, kCommonConstantMaxCharsPerFilepath, "%s", DEFAULT_DEVICE_TYPE);
		arguments->kernelParameters.hasDeviceType = true;

		if (!arguments->kernelParameters.hasPackageType)
		{
			snprintf(arguments->kernelParameters.packageType, kCommonConstantMaxCharsPerFilepath, "%s", DEFAULT_PACKAGE_TYPE);
			arguments->kernelParameters.hasPackageType = true;
		}
	}

	if (distModelArg != NULL)
	{
		if (strcmp(distModelArg, "gaussian") == 0)
		{
			arguments->kernelParameters.distModel = kDistModelGaussian;
		}
		else if (strcmp(distModelArg, "lognormal") == 0)
		{
			arguments->kernelParameters.distModel = kDistModelLognormal;
		}
		else
		{
			fprintf(stderr, "Error: Invalid --dist-model value '%s'. Use 'gaussian' or 'lognormal'.\n", distModelArg);
			printUsage();

			return kCommonConstantReturnTypeError;
		}
	}

	if (usePropagateFound)
	{
		arguments->kernelParameters.sstaMaxForm = kSstaMaxFormPropagate;
	}

	if (sstaMaxArg != NULL)
	{
		if (strcmp(sstaMaxArg, "particle") == 0)
		{
			arguments->kernelParameters.sstaMaxForm = kSstaMaxFormParticle;
		}
		else if (strcmp(sstaMaxArg, "clark") == 0)
		{
			arguments->kernelParameters.sstaMaxForm = kSstaMaxFormClark;
		}
		else if (strcmp(sstaMaxArg, "canonical") == 0)
		{
			arguments->kernelParameters.sstaMaxForm = kSstaMaxFormCanonical;
		}
		else if (strcmp(sstaMaxArg, "propagate") == 0)
		{
			arguments->kernelParameters.sstaMaxForm = kSstaMaxFormPropagate;
		}
		else if (strcmp(sstaMaxArg, "hybrid") == 0)
		{
			arguments->kernelParameters.sstaMaxForm = kSstaMaxFormHybrid;
		}
		else if (strcmp(sstaMaxArg, "pure") == 0)
		{
			arguments->kernelParameters.sstaMaxForm = kSstaMaxFormPure;
		}
		else if (strcmp(sstaMaxArg, "sparse") == 0)
		{
			arguments->kernelParameters.sstaMaxForm = kSstaMaxFormSparse;
		}
		else
		{
			fprintf(
				stderr, "Error: Invalid --ssta-max value '%s'. Use 'particle', 'clark', 'canonical', 'propagate', 'hybrid', 'pure' or 'sparse'.\n",
				sstaMaxArg
			);
			printUsage();

			return kCommonConstantReturnTypeError;
		}
	}

	if (rhoArg != NULL)
	{
		char *  end = NULL;
		double  rho = strtod(rhoArg, &end);

		if ((end == rhoArg) || (*end != '\0') || !(rho >= 0.0) || !(rho <= 1.0))
		{
			fprintf(stderr, "Error: Invalid --rho value '%s'. Use a number in [0, 1].\n", rhoArg);
			printUsage();

			return kCommonConstantReturnTypeError;
		}
		arguments->kernelParameters.rho = rho;
	}

	if (writeRoutedJsonArg != NULL)
	{
		int written = snprintf(arguments->kernelParameters.writeRoutedJsonPath, kCommonConstantMaxCharsPerFilepath, "%s", writeRoutedJsonArg);

		if ((written < 0) || (written >= kCommonConstantMaxCharsPerFilepath))
		{
			fprintf(stderr, "Error: --write-routed-json path is too long.\n");

			return kCommonConstantReturnTypeError;
		}
		arguments->kernelParameters.hasWriteRoutedJson = true;
	}

	/*
	 *	[UxHw-SSTA Modification] Low-voltage scenario (uxhw-sstaMax.h Version 5).
	 */
	SstaLowVoltageSettings * lowVoltage = &arguments->kernelParameters.lowVoltage;

	lowVoltage->physics         = uxHwSstaLowVoltageDefaults();
	lowVoltage->leakageLocal    = kLowVoltageLeakageLocalSum;

	if (delayModelArg != NULL)
	{
		if (strcmp(delayModelArg, "alpha-power") == 0)
		{
			lowVoltage->enabled = 1;
		}
		else if (strcmp(delayModelArg, "corner") != 0)
		{
			fprintf(stderr, "Error: Invalid --delay-model value '%s'. Use 'corner' or 'alpha-power'.\n", delayModelArg);
			printUsage();

			return kCommonConstantReturnTypeError;
		}
	}

	{
		double * targets[9] = {
			&lowVoltage->physics.supplyVoltage,
			&lowVoltage->physics.thresholdVoltage,
			&lowVoltage->physics.alpha,
			&lowVoltage->physics.sigmaGlobal,
			&lowVoltage->physics.mixtureDelta,
			&lowVoltage->physics.sigmaLocal,
			&lowVoltage->physics.slopeFactor,
			&lowVoltage->physics.thermalVoltage,
			&lowVoltage->physics.truncation,
		};

		for (int ii = 0; ii < 9; ii++)
		{
			if ((lowVoltageNumberArgs[ii] != NULL) && (parseNumber(lowVoltageNumberArgs[ii], targets[ii]) != 0))
			{
				fprintf(stderr, "Error: Invalid low-voltage parameter '%s'.\n", lowVoltageNumberArgs[ii]);

				return kCommonConstantReturnTypeError;
			}
		}
	}

	if (lowVoltage->enabled && (uxHwSstaLowVoltageCheck(&lowVoltage->physics) != 0))
	{
		fprintf(stderr, "Error: Low-voltage parameters invalid, or Vth0 + delta + truncation * (sigma-global + sigma-local) >= Vdd.\n");

		return kCommonConstantReturnTypeError;
	}

	if (leakageLocalArg != NULL)
	{
		if (strcmp(leakageLocalArg, "clt") == 0)
		{
			lowVoltage->leakageLocal = kLowVoltageLeakageLocalClt;
		}
		else if (strcmp(leakageLocalArg, "sum") != 0)
		{
			fprintf(stderr, "Error: Invalid --lv-leakage-local value '%s'. Use 'sum' or 'clt'.\n", leakageLocalArg);

			return kCommonConstantReturnTypeError;
		}
	}

	lowVoltage->harness = harnessFound;

	if (globalPointsArg != NULL)
	{
		lowVoltage->globalPointCount = parseList(globalPointsArg, lowVoltage->globalPoints, kLowVoltageMaxPoints);
	}

	if (delayLimitsArg != NULL)
	{
		lowVoltage->delayLimitCount = parseList(delayLimitsArg, lowVoltage->delayLimits, kLowVoltageMaxLimits);
	}

	if (leakageLimitsArg != NULL)
	{
		lowVoltage->leakageLimitCount = parseList(leakageLimitsArg, lowVoltage->leakageLimits, kLowVoltageMaxLimits);
	}

	if ((lowVoltage->globalPointCount < 0) || (lowVoltage->delayLimitCount < 0) || (lowVoltage->leakageLimitCount < 0))
	{
		fprintf(stderr, "Error: Malformed --lv-global-points, --lv-delay-limits or --lv-leakage-limits list.\n");

		return kCommonConstantReturnTypeError;
	}

	if ((frequencyBinsArg != NULL) || (pricesArg != NULL) || (leakageRejectArg != NULL))
	{
		if ((frequencyBinsArg == NULL) || (pricesArg == NULL) || (leakageRejectArg == NULL)
		    || (parseList(frequencyBinsArg, lowVoltage->frequencyBins, kLowVoltageBins) != kLowVoltageBins)
		    || (parseList(pricesArg, lowVoltage->prices, kLowVoltageBins) != kLowVoltageBins)
		    || (parseNumber(leakageRejectArg, &lowVoltage->leakageReject) != 0)
		    || !(lowVoltage->frequencyBins[0] > 0.0)
		    || !(lowVoltage->frequencyBins[0] < lowVoltage->frequencyBins[1])
		    || !(lowVoltage->frequencyBins[1] < lowVoltage->frequencyBins[2]))
		{
			fprintf(stderr, "Error: --lv-frequency-bins (three increasing MHz), --lv-prices (three) and --lv-leakage-reject go together.\n");

			return kCommonConstantReturnTypeError;
		}
		lowVoltage->hasRevenue = 1;
	}

	/*
	 *	[UxHw-SSTA Modification] Version 6: several die-level sources, a spatial field.
	 */
	lowVoltage->die         = uxHwSstaDieDefaults();
	lowVoltage->harnessGrid = 201;
	lowVoltage->endpoints   = endpointsFound;

	if (variationArg != NULL)
	{
		if (strcmp(variationArg, "multi-die") == 0)
		{
			lowVoltage->die.variation = kUxHwSstaVariationMultiDie;
		}
		else if (strcmp(variationArg, "spatial") == 0)
		{
			lowVoltage->die.variation = kUxHwSstaVariationSpatial;
		}
		else if (strcmp(variationArg, "lowvoltage") != 0)
		{
			fprintf(stderr, "Error: Invalid --variation value '%s'. Use 'lowvoltage', 'multi-die' or 'spatial'.\n", variationArg);

			return kCommonConstantReturnTypeError;
		}

		if ((lowVoltage->die.variation != kUxHwSstaVariationLowVoltage) && !lowVoltage->enabled)
		{
			fprintf(stderr, "Error: --variation %s needs --delay-model alpha-power.\n", variationArg);

			return kCommonConstantReturnTypeError;
		}
	}
	{
		double value;

		if ((dieOptionsArg != NULL) && (uxHwSstaDieParseOptions(&lowVoltage->die, dieOptionsArg) != 0))
		{
			fprintf(stderr, "Error: Invalid --die-options '%s'.\n", dieOptionsArg);

			return kCommonConstantReturnTypeError;
		}

		if (dieSourcesArg != NULL)
		{
			if (parseNumber(dieSourcesArg, &value) != 0)
			{
				fprintf(stderr, "Error: Invalid --die-sources '%s'.\n", dieSourcesArg);

				return kCommonConstantReturnTypeError;
			}
			lowVoltage->die.sources = (int) value;
		}

		if (spatialLambdaArg != NULL)
		{
			if (parseNumber(spatialLambdaArg, &lowVoltage->die.fieldLambda) != 0)
			{
				fprintf(stderr, "Error: Invalid --spatial-lambda '%s'.\n", spatialLambdaArg);

				return kCommonConstantReturnTypeError;
			}
		}

		if (spatialComponentsArg != NULL)
		{
			if (parseNumber(spatialComponentsArg, &value) != 0)
			{
				fprintf(stderr, "Error: Invalid --spatial-components '%s'.\n", spatialComponentsArg);

				return kCommonConstantReturnTypeError;
			}
			lowVoltage->die.fieldComponents = (int) value;
		}

		if (harnessGridArg != NULL)
		{
			if ((parseNumber(harnessGridArg, &value) != 0) || (value < 2))
			{
				fprintf(stderr, "Error: Invalid --lv-harness-grid '%s'.\n", harnessGridArg);

				return kCommonConstantReturnTypeError;
			}
			lowVoltage->harnessGrid = (int) value;
		}
	}

	if (uxHwSstaDieCheck(&lowVoltage->die) != 0)
	{
		fprintf(stderr, "Error: Invalid Version 6 parameters (--die-sources, --spatial-lambda, --spatial-components, --die-options).\n");

		return kCommonConstantReturnTypeError;
	}

	if (quantileGridArg != NULL)
	{
		double value;

		if ((parseNumber(quantileGridArg, &value) != 0) || (value < 1) || (value > 100000))
		{
			fprintf(stderr, "Error: Invalid --quantile-grid '%s'.\n", quantileGridArg);

			return kCommonConstantReturnTypeError;
		}
		arguments->kernelParameters.quantileCount = (int) value;
	}

	if (dieNodesArg != NULL)
	{
		if (strlen(dieNodesArg) >= sizeof(lowVoltage->dieNodes))
		{
			fprintf(stderr, "Error: --die-nodes '%s' too long.\n", dieNodesArg);

			return kCommonConstantReturnTypeError;
		}
		strcpy(lowVoltage->dieNodes, dieNodesArg);
		lowVoltage->hasDieNodes = 1;
	}

	return kCommonConstantReturnTypeSuccess;
}
