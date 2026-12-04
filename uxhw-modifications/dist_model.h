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

#include "uxhw-sstaMax.h"

/**
 *	@brief	Distribution model selection for delay uncertainty.
 *
 *	[UxHw-SSTA Modification]
 *
 *	What:  Selects between Gaussian and log-normal delay distributions.
 *
 *	Why:   Gate delay distribution depends on operating regime:
 *	       - Above-threshold (Vdd >> Vth): Gaussian [Visw2006] [Blaauw2008]
 *	       - Near/sub-threshold (Vdd ~ Vth): log-normal [Shiomi2015] [Balef2016]
 *	       All current nextpnr targets operate well above threshold, so
 *	       Gaussian is well-justified. Supporting both allows empirical
 *	       comparison and future near-threshold targets.
 */
typedef enum
{
	kDistModelGaussian  = 0,
	kDistModelLognormal = 1,
} DistModel;

/**
 *	@brief	Arrival-time max used by the SSTA pass (--ssta-max).
 *
 *	[UxHw-SSTA Modification]
 *
 *	The first three values equal UxHwSstaMaxForm in uxhw-sstaMax.h.
 *	  particle	std::max: a branch on the particle values, which returns one input.
 *	  clark		Clark's moments of max(A, B) as a fresh Gaussian [Clark1961].
 *	  canonical	T*A + (1 - T)*B + c*Z + d, the tightness form [Visw2006].
 *	  propagate	two-input UxHwDoublePropagateFunction(fmax), the former
 *			--use-distributional-comparemax path.
 *	  hybrid	UxHw values, theta^2 from canonical records (uxhw-sstaMax.h Version 2).
 *	  pure		canonical SSTA on records in plain doubles; UxHw only for the result.
 *	  sparse	pure on sparse records, which keep every element's local variation as a
 *			source of its own (uxhw-sstaMax.h Version 4).
 */
typedef enum
{
	kSstaMaxFormParticle    = 0,
	kSstaMaxFormClark       = 1,
	kSstaMaxFormCanonical   = 2,
	kSstaMaxFormPropagate   = 3,
	kSstaMaxFormHybrid      = 4,
	kSstaMaxFormPure        = 5,
	kSstaMaxFormSparse      = 6,
} SstaMaxForm;

/**
 *	@brief	Low-voltage scenario (--delay-model alpha-power), uxhw-sstaMax.h Version 5.
 *
 *	[UxHw-SSTA Modification]
 *
 *	Element delays follow the alpha-power law of a threshold voltage with a mixture global
 *	shift and per-element local mismatch; the analysis also returns the relative leakage L.
 *	  leakageLocal		sum: the mean over the elements of each element's local leakage
 *				factor, from the same local source as its delay; clt: one Gaussian with
 *				that mean's exact mean and variance (used by the record-only forms).
 *	  globalPoints		--lv-global-points: after the analysis, the sparse record walk at each
 *				fixed global shift (the conditional records of the quadrature baseline).
 *	  harness		--lv-harness: a one-input UxHwDoublePropagateFunction over the global
 *				source whose callback runs the conditional sparse walk.
 *	  delayLimits, leakageLimits, frequencyBins, prices, leakageReject: the joint-yield grid
 *				and the speed-bin revenue that the harness evaluates.
 *	Version 6 (--variation multi-die or spatial):
 *	  die			the die sources and the field (uxhw-sstaMax.h UxHwSstaDie).
 *	  dieNodes		--die-nodes: the die points of the conditional record walks
 *				(tensor:K, smolyak:L, qmc:N:SEED, hybrid:K, global:K).
 *	  endpoints		--endpoints: report three endpoints (the latest, the latest near it,
 *				the latest far from it) and their joint questions.
 *	  harnessGrid		points of the --lv-harness distribution-function grids.
 */
typedef enum
{
	kLowVoltageLeakageLocalSum  = 0,
	kLowVoltageLeakageLocalClt  = 1,
} LowVoltageLeakageLocal;

typedef enum
{
	kLowVoltageMaxPoints    = 64,
	kLowVoltageMaxLimits    = 8,
	kLowVoltageBins         = 3,
} LowVoltageSize;

typedef struct
{
	int                     enabled;
	UxHwSstaLowVoltage      physics;
	LowVoltageLeakageLocal  leakageLocal;
	int                     globalPointCount;
	double                  globalPoints[kLowVoltageMaxPoints];
	int                     harness;
	int                     delayLimitCount;
	double                  delayLimits[kLowVoltageMaxLimits];
	int                     leakageLimitCount;
	double                  leakageLimits[kLowVoltageMaxLimits];
	int                     hasRevenue;
	double                  frequencyBins[kLowVoltageBins];
	double                  prices[kLowVoltageBins];
	double                  leakageReject;
	UxHwSstaDie             die;
	int                     hasDieNodes;
	char                    dieNodes[64];
	int                     endpoints;
	int                     harnessGrid;
} SstaLowVoltageSettings;

#ifdef __cplusplus
extern "C" {
#endif

extern SstaLowVoltageSettings g_ssta_low_voltage;

/*
 *	[UxHw-SSTA Modification] --quantile-grid K: after every other output, main() prints
 *	UxHwDoubleQuantile(x, (i + 0.5) / K), i = 0 ... K - 1, of D, f (and L with
 *	--delay-model alpha-power) and of the values the pass keeps here (G, D1, D2, M, E1, Ec,
 *	Ef), as "q <name> <i> <value>" lines, each output after an "m <name> <mean> <variance>"
 *	line (UxHwDoubleNthMoment 1 and 2). 0 (the default) turns the grid off.
 */
enum
{
	kSstaQuantileMaxKept = 16,
};
extern int              g_ssta_quantile_count;
extern int              g_ssta_quantile_kept;
extern const char *     g_ssta_quantile_names[kSstaQuantileMaxKept];
extern uncertain double g_ssta_quantile_values[kSstaQuantileMaxKept];
extern uncertain double g_ssta_lv_leakage_sum;
extern int              g_ssta_lv_leakage_count;
extern int              g_ssta_lv_has_fixed_global;
extern double           g_ssta_lv_fixed_global;
extern uncertain double g_ssta_lv_last_leakage;

/*
 *	[UxHw-SSTA Modification] Version 6 state: the record sources of the current walk, the die
 *	source values of the analysis (UxHw values, samples, or a node's values), the die node of the
 *	record walks, the element whose delay is being made, the field and its cells.
 */
extern int                  g_ssta_sources;
extern uncertain double     g_ssta_die_values[kUxHwSstaDieMaxSources];
extern int                  g_ssta_die_has_node;
extern UxHwSstaDieNode      g_ssta_die_node;
extern double               g_ssta_element_x;
extern double               g_ssta_element_y;
extern int                  g_ssta_element_ordinal;
extern UxHwSstaField        g_ssta_field;
extern uncertain double *   g_ssta_cell_values;
extern uncertain double *   g_ssta_field_units;
extern int *                g_ssta_cell_counts;
extern int                  g_ssta_group_counts[kUxHwSstaDieMaxSources];

extern DistModel        g_dist_model;
extern int              g_use_propagate_minmax;
extern SstaMaxForm      g_ssta_max_form;
extern double           g_ssta_rho;
extern uncertain double g_ssta_global_source;

#ifdef __cplusplus
}
#endif
