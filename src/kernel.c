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

#include "kernel.h"
#include "nextpnr-timing-uxhw.h"
#include "nextpnr-timing-monte-carlo.h"


/*
 *	The SSTA pass inside nextpnr reads its low-voltage, die-variation and quantile-grid
 *	configuration from the globals of dist_model.h. Set them from the kernel parameters.
 */
static void
setSstaConfiguration(const KernelParameters * parameters)
{
	g_ssta_low_voltage      = parameters->lowVoltage;
	g_ssta_quantile_count   = parameters->quantileCount;

	return;
}

/*
 *	The UxHw and Monte Carlo helpers share it: the same code runs on distributional
 *	delays (UxHw) or on one sample of each delay (native Monte Carlo).
 */
uncertain double
runNextpnrTimingAnalysis(const KernelParameters * parameters)
{
	return calculateNextpnrCriticalPath(
		parameters->hasJsonFile ? parameters->jsonFilePath : NULL,
		parameters->hasDeviceType ? parameters->deviceType : NULL,
		parameters->hasPcfFile ? parameters->pcfFilePath : NULL,
		parameters->hasPackageType ? parameters->packageType : NULL,
		parameters->distModel,
		parameters->sstaMaxForm,
		parameters->rho,
		parameters->hasWriteRoutedJson ? parameters->writeRoutedJsonPath : NULL
	);
}

void
calculateOutputUxHw(
	const KernelParameters *    parameters,
	size_t                      outputSelect,
	uncertain double *          outputVariables)
{
	setSstaConfiguration(parameters);
	nextpnrTimingOutputsUxHw(parameters, outputSelect, outputVariables);

	return;
}

void
calculateOutputMonteCarlo(
	const KernelParameters *    parameters,
	size_t                      outputSelect,
	size_t                      numberOfMonteCarloIterations,
	uncertain double *          outputVariables,
	double *                    monteCarloOutputSamples)
{
	setSstaConfiguration(parameters);

	for (size_t ii = 0; ii < numberOfMonteCarloIterations; ++ii)
	{
		monteCarloOutputSamples[ii] = nextpnrTimingSampleMonteCarlo(parameters, outputSelect, outputVariables);
	}

	return;
}
