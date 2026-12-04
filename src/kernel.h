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

#pragma once

#include <stdlib.h>
#include <stdbool.h>
#include "common.h"
#include "dist_model.h"

typedef enum
{
	kOutputVariableIndexCriticalPathDelay = 0,
	kOutputVariableIndexCriticalPathFrequency,
	kOutputVariableIndexLeakage,
	kOutputVariableIndexMax,
} OutputVariableIndex;

/**
 *	@brief	Place-and-route and timing analysis parameters consumed by the
 *		kernels. The command-line parser sets the defaults and fills it
 *		in, so the kernels do not depend on the command-line parsing. A
 *		path or name whose `has*` flag is false is passed on as NULL. The
 *		kernels copy `lowVoltage` and `quantileCount` into the SSTA globals
 *		of dist_model.h, which the timing pass inside nextpnr reads.
 */
typedef struct
{
	char                    jsonFilePath[kCommonConstantMaxCharsPerFilepath];           /* Path to the JSON netlist file (from yosys). */
	char                    deviceType[kCommonConstantMaxCharsPerFilepath];             /* Device type string (e.g., "hx1k", "up5k"). */
	char                    pcfFilePath[kCommonConstantMaxCharsPerFilepath];            /* Path to the .pcf pin constraint file. */
	char                    packageType[kCommonConstantMaxCharsPerFilepath];            /* FPGA package type (e.g., "tq144", "sg48"). */
	DistModel               distModel;                                                  /* Distribution model of the element delays. */
	SstaMaxForm             sstaMaxForm;                                                /* Arrival-time max of the timing analysis. */
	double                  rho;                                                        /* Die-wide correlation of the element delays. */
	char                    writeRoutedJsonPath[kCommonConstantMaxCharsPerFilepath];    /* Where to write the routed design. */
	bool                    hasWriteRoutedJson;                                         /* True if `writeRoutedJsonPath` is set. */
	bool                    hasJsonFile;                                                /* True if `jsonFilePath` is set. */
	bool                    hasDeviceType;                                              /* True if `deviceType` is set. */
	bool                    hasPcfFile;                                                 /* True if `pcfFilePath` is set. */
	bool                    hasPackageType;                                             /* True if `packageType` is set. */
	SstaLowVoltageSettings  lowVoltage;                                                 /* Low-voltage and die-variation models (--delay-model, --variation, ...). */
	int                     quantileCount;                                              /* --quantile-grid K, 0 for off. */
} KernelParameters;

/**
 *	@brief	UxHw-mode calculation kernel. Runs one analysis with distributional
 *		element delays and writes the selected output(s) into `outputVariables`.
 *
 *	@param	parameters	: The place-and-route and timing analysis parameters.
 *	@param	outputSelect	: Index of the output to calculate, or
 *				  `kOutputVariableIndexMax` for all outputs.
 *	@param	outputVariables	: Array of size `kOutputVariableIndexMax` to fill.
 */
void
calculateOutputUxHw(
	const KernelParameters *    parameters,
	size_t                      outputSelect,
	uncertain double *          outputVariables);

/**
 *	@brief	Monte Carlo calculation kernel. Runs
 *		`numberOfMonteCarloIterations` analyses. In the native
 *		build each element delay is one sample, so each analysis gives one sample
 *		of the selected output, which goes into `monteCarloOutputSamples`.
 *
 *	@param	parameters			: The place-and-route and timing analysis parameters.
 *	@param	outputSelect			: Index of the output to calculate.
 *	@param	numberOfMonteCarloIterations	: Number of Monte Carlo iterations to run.
 *	@param	outputVariables			: Array of size `kOutputVariableIndexMax` to fill.
 *	@param	monteCarloOutputSamples		: Array of `numberOfMonteCarloIterations` doubles, filled with samples.
 */
void
calculateOutputMonteCarlo(
	const KernelParameters *    parameters,
	size_t                      outputSelect,
	size_t                      numberOfMonteCarloIterations,
	uncertain double *          outputVariables,
	double *                    monteCarloOutputSamples);

/**
 *	@brief	Run one place-and-route and timing analysis with the given parameters.
 *		Shared by the UxHw and Monte Carlo helpers in `nextpnr-timing-uxhw.c`
 *		and `nextpnr-timing-monte-carlo.c`.
 *
 *	@param	parameters	: The place-and-route and timing analysis parameters.
 *	@return	double		: Critical path delay in nanoseconds.
 */
uncertain double
runNextpnrTimingAnalysis(const KernelParameters * parameters);

/**
 *	@brief	Calculate nextpnr critical path delay (distributional).
 *		Defined in nextpnr_component.cc (C++ with extern "C" linkage).
 *
 *	@param	jsonPath		: Path to the JSON netlist file (from yosys).
 *	@param	deviceType		: Device type string (e.g., "hx1k", "up5k"). May be NULL.
 *	@param	pcfPath			: Path to the .pcf pin constraint file. May be NULL.
 *	@param	packageType		: FPGA package type (e.g., "tq144", "sg48"). May be NULL.
 *	@param	distModel		: Distribution model (kDistModelGaussian or kDistModelLognormal).
 *	@param	sstaMaxForm		: Arrival-time max (--ssta-max), see SstaMaxForm in dist_model.h
 *	@param	rho			: Die-wide correlation of element delays (--rho)
 *	@param	writeRoutedJsonPath	: If not NULL, write the routed design there (--write-routed-json)
 *					  and UxHwDoubleSupportMin/SupportMax for comparisons.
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
	const char *    writeRoutedJsonPath);

/**
 *	@brief	Relative leakage of the last analysis (--delay-model alpha-power).
 *		Defined in nextpnr_component.cc.
 */
uncertain double
nextpnrLowVoltageLeakage(void);
