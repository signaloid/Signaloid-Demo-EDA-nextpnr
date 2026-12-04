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

#include <stdio.h>
#include <stdint.h>
#include <stdlib.h>
#include <string.h>
#include <stdbool.h>
#include <math.h>
#include <time.h>
#include <uxhw.h>
#include "utilities.h"
#include "kernel.h"
#include "common.h"


/*
 *	Printers for the outputs in UxHw mode. With the uncertain type modifier on, the shared printers
 *	in `submodules/common` take plain `double` arrays, which strips an output's distribution, and
 *	they print with a plain `%lf`, which no longer prints the Ux string. These versions keep the
 *	outputs `uncertain double` and print them with `SignaloidUncertainModifier`, in the same format
 *	as the shared printers. Monte Carlo mode (the native build) uses the shared printers.
 */
static void
printJSONEscaped(const char * text)
{
	for (const char * cursor = text; (cursor != NULL) && (*cursor != '\0'); cursor++)
	{
		if ((*cursor == '"') || (*cursor == '\\'))
		{
			putchar('\\');
		}
		putchar(*cursor);
	}
}

static void
printHumanConsumableOutputUncertain(
	CommonCommandLineArguments *    arguments,
	size_t                          numberOfOutputVariables,
	uncertain double *              values,
	const char *                    outputVariableDescriptions[])
{
	size_t  lowerBound;
	size_t  upperBound;

	determineIndexRangeOfSelectedOutputs(arguments, numberOfOutputVariables, &lowerBound, &upperBound);

	for (size_t ii = lowerBound; ii < upperBound; ii++)
	{
		printf("%s: %" SignaloidUncertainModifier "lf\n", outputVariableDescriptions[ii], values[ii]);
	}
}

static void
printJSONFormattedOutputUncertain(
	CommonCommandLineArguments *    arguments,
	uncertain double *              values,
	const char * *                  outputVariableDescriptions,
	size_t                          numberOfOutputVariables,
	const char *                    description)
{
	size_t  lowerBound;
	size_t  upperBound;

	determineIndexRangeOfSelectedOutputs(arguments, numberOfOutputVariables, &lowerBound, &upperBound);

	printf("{\n\t\"description\": \"");
	printJSONEscaped(description);
	printf("\",\n\t\"plots\": [\n");

	for (size_t ii = lowerBound; ii < upperBound; ii++)
	{
		printf("\t\t{\n");
		printf("\t\t\t\"variableID\": \"outputVariables[%zu]\",\n", ii);
		printf("\t\t\t\"variableSymbol\": \"outputVariables[%zu]\",\n", ii);
		printf("\t\t\t\"variableDescription\": \"");
		printJSONEscaped(outputVariableDescriptions[ii]);
		printf("\",\n");
		printf("\t\t\t\"values\": [\n\t\t\t\t\"%" SignaloidUncertainModifier "f\"\n\t\t\t],\n", values[ii]);
		printf("\t\t\t\"particleValues\": [\n\t\t\t\t% " SignaloidParticleModifier "f\n\t\t\t],\n", values[ii]);
		printf("\t\t\t\"meanValues\": [\n\t\t\t\t% " SignaloidParticleModifier "f\n\t\t\t],\n", UxHwDoubleNthMoment(values[ii], 1));
		printf("\t\t\t\"stdDevValues\": [\n\t\t\t\t% " SignaloidParticleModifier "f\n\t\t\t]\n", sqrt(UxHwDoubleNthMoment(values[ii], 2)));
		printf("\t\t}%s\n", (ii + 1 < upperBound) ? "," : "");
	}

	printf("\t]\n}\n");
}

static bool
printOutputVariablesCSVUncertain(
	const char *        outputFilePath,
	uncertain double *  values,
	const char *const * outputVariableNames,
	size_t              numberOfOutputVariables)
{
	FILE * fp = (strcmp(outputFilePath, "stdout") != 0) ? fopen(outputFilePath, "w") : stdout;

	if (fp == NULL)
	{
		return true;
	}

	for (size_t ii = 0; ii < numberOfOutputVariables; ii++)
	{
		fprintf(fp, "%s%s", outputVariableNames[ii], (ii + 1 < numberOfOutputVariables) ? ", " : "\n");
	}

	for (size_t ii = 0; ii < numberOfOutputVariables; ii++)
	{
		fprintf(fp, "%" SignaloidUncertainModifier "le%s", values[ii], (ii + 1 < numberOfOutputVariables) ? ", " : "\n");
	}

	if (fp != stdout)
	{
		fclose(fp);
	}

	return false;
}

int
main(int argc, char *  argv[])
{
	CommandLineArguments            arguments = (CommandLineArguments) { 0 };
	uncertain double                outputVariables[kOutputVariableIndexMax] = { 0 };
	const char *                    applicationDescription = "EDA Nextpnr internal demo application for critical path delay and frequency estimation.";
	const char *                    outputVariableNames[kOutputVariableIndexMax] = {
		[kOutputVariableIndexCriticalPathDelay]     = "criticalPathDelay_ns",
		[kOutputVariableIndexCriticalPathFrequency] = "criticalPathFrequency_MHz",
		[kOutputVariableIndexLeakage]               = "relativeLeakage",
	};
	const char *                    outputVariableDescriptions[kOutputVariableIndexMax] = {
		[kOutputVariableIndexCriticalPathDelay]     = "Critical path delay (ns)",
		[kOutputVariableIndexCriticalPathFrequency] = "Critical path frequency (MHz)",
		[kOutputVariableIndexLeakage]               = "Relative leakage (--delay-model alpha-power; 1 at nominal)",
	};
	const kOutputVariableTypeIndex  outputVariableTypes[kOutputVariableIndexMax] = {
		[kOutputVariableIndexCriticalPathDelay]     = kOutputVariableTypeDistribution,
		[kOutputVariableIndexCriticalPathFrequency] = kOutputVariableTypeDistribution,
		[kOutputVariableIndexLeakage]               = kOutputVariableTypeDistribution,
	};
	double *                        monteCarloOutputSamples = NULL;
	clock_t                         start                   = 0;
	clock_t                         end                     = 0;
	double                          cpuTimeUsedInSeconds    = 0.0;

	/*
	 *	Get command line arguments.
	 */
	if (getCommandLineArguments(argc, argv, &arguments) != kCommonConstantReturnTypeSuccess)
	{
		return EXIT_FAILURE;
	}

	/*
	 *	Allocate for `monteCarloOutputSamples` if in Monte Carlo mode.
	 */
	if (arguments.common.isMonteCarloMode)
	{
		monteCarloOutputSamples = (double *) checkedMalloc(
			arguments.common.numberOfMonteCarloIterations * sizeof(double),
			__FILE__,
			__LINE__
		);
	}

	const bool isScalarOutputSelected = isSelectedOutputScalar(&arguments.common, outputVariableTypes, kOutputVariableIndexMax);

	/*
	 *	Start timing if timing is enabled.
	 */
	if (arguments.common.isTimingEnabled)
	{
		start = clock();
	}

	/*
	 *	Dispatch to the mode-specific kernel. The Monte Carlo loop lives
	 *	inside `calculateOutputMonteCarlo`. UxHw mode runs a single
	 *	distributional analysis inside `calculateOutputUxHw`.
	 */
	if (arguments.common.isMonteCarloMode)
	{
		calculateOutputMonteCarlo(
			&arguments.kernelParameters,
			arguments.common.outputSelect,
			arguments.common.numberOfMonteCarloIterations,
			outputVariables,
			monteCarloOutputSamples
		);
	}
	else
	{
		calculateOutputUxHw(&arguments.kernelParameters, arguments.common.outputSelect, outputVariables);
	}

	/*
	 *	Stop timing if timing is enabled.
	 */
	if (arguments.common.isTimingEnabled)
	{
		end = clock();
		cpuTimeUsedInSeconds = ((double) (end - start)) / CLOCKS_PER_SEC;
	}

	/*
	 *	Print json outputs if in JSON output mode.
	 */
	if (arguments.common.isOutputJSONMode)
	{
		if (arguments.common.isMonteCarloMode)
		{
			printJSONFormattedOutput(
				&arguments.common,
				monteCarloOutputSamples,
				(double *) outputVariables,
				outputVariableNames,
				kOutputVariableIndexMax,
				applicationDescription,
				outputVariableTypes
			);
		}
		else
		{
			printJSONFormattedOutputUncertain(
				&arguments.common,
				outputVariables,
				outputVariableNames,
				kOutputVariableIndexMax,
				applicationDescription
			);
		}
	}
	else
	{
		if (arguments.common.isMonteCarloMode)
		{
			printHumanConsumableOutput(
				&arguments.common,
				kOutputVariableIndexMax,
				(double *) outputVariables,
				outputVariableNames,
				outputVariableDescriptions,
				monteCarloOutputSamples,
				outputVariableTypes
			);
		}
		else
		{
			printHumanConsumableOutputUncertain(
				&arguments.common,
				kOutputVariableIndexMax,
				outputVariables,
				outputVariableDescriptions
			);
		}
	}

	/*
	 *	Print timing if timing is enabled.
	 */
	if (arguments.common.isTimingEnabled)
	{
		printf("\nCPU time used: %lf seconds\n", cpuTimeUsedInSeconds);
	}

	/*
	 *	[UxHw-SSTA Modification] --quantile-grid K: the runtime's quantiles of every output,
	 *	after every other output (dist_model.h).
	 */
	if (arguments.kernelParameters.quantileCount > 0)
	{
		const char *    names[kOutputVariableIndexMax] = { "D", "f", "L" };
		const int       outputs = arguments.kernelParameters.lowVoltage.enabled ? kOutputVariableIndexMax : kOutputVariableIndexLeakage;

		for (int k = 0; k < outputs + g_ssta_quantile_kept; k++)
		{
			const char *            name    = (k < outputs) ? names[k] : g_ssta_quantile_names[k - outputs];
			const uncertain double  value   = (k < outputs) ? outputVariables[k] : g_ssta_quantile_values[k - outputs];
			bool                    kept    = false;

			/*
			 *	An output is printed only if this run computed it (-S k or all outputs) and the
			 *	pass did not keep the same value under its name.
			 */
			for (int j = 0; (k < outputs) && (j < g_ssta_quantile_kept); j++)
			{
				kept = kept || (strcmp(g_ssta_quantile_names[j], name) == 0);
			}

			if ((k < outputs) && (kept || ((arguments.common.outputSelect != kOutputVariableIndexMax) && (arguments.common.outputSelect != (size_t) k))))
			{
				continue;
			}

			printf(
				"m %s %" SignaloidParticleModifier ".17g %" SignaloidParticleModifier ".17g\n", name,
				UxHwDoubleNthMoment(value, 1), UxHwDoubleNthMoment(value, 2)
			);

			for (int i = 0; i < arguments.kernelParameters.quantileCount; i++)
			{
				printf(
					"q %s %d %" SignaloidParticleModifier ".17g\n", name, i,
					UxHwDoubleQuantile(value, (i + 0.5) / arguments.kernelParameters.quantileCount)
				);
			}
		}
	}

	/*
	 *	Save Monte Carlo data to "data.out" if in Monte Carlo mode.
	 */
	if (arguments.common.isMonteCarloMode)
	{
		saveMonteCarloDoubleDataToDataDotOutFile(
			monteCarloOutputSamples,
			(uint64_t) (cpuTimeUsedInSeconds * 1000000),
			isScalarOutputSelected ? 1 : arguments.common.numberOfMonteCarloIterations
		);
	}
	/*
	 *	Save outputs to file if not in Monte Carlo mode and write to file is enabled.
	 */
	else
	{
		if (arguments.common.isWriteToFileEnabled)
		{
			if (printOutputVariablesCSVUncertain(
					arguments.common.outputFilePath,
					outputVariables,
					outputVariableNames,
					kOutputVariableIndexMax
			))
			{
				fprintf(stderr, "Error: Could not write to output CSV file \"%s\".\n", arguments.common.outputFilePath);

				return EXIT_FAILURE;
			}
		}
	}

	/*
	 *	Free allocations.
	 */
	if (arguments.common.isMonteCarloMode)
	{
		free(monteCarloOutputSamples);
	}

	return EXIT_SUCCESS;
}
