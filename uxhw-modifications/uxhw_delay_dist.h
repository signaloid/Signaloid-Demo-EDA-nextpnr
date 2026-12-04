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
 *	uxhw_delay_dist.h — Distributional delay helpers for SSTA via Signaloid UxHw
 *
 *	This file provides functions to convert deterministic delay values (from
 *	nextpnr's chipdb) into UxHw distributional doubles for statistical static
 *	timing analysis on the Signaloid SCCE.
 *
 *	nextpnr's timing analyzer already computes worst-case delays using ordinary
 *	int/double arithmetic (+, max, comparisons). On the SCCE, if we inject
 *	distributional values at the point where delays enter the system, the
 *	sums along each path become distributional. The max at reconvergent
 *	nodes does not: std::max branches on the particle values and returns one
 *	input. The SSTA pass therefore takes its max from ssta_max(), selected by
 *	--ssta-max (Clark's moments or the canonical tightness form, see
 *	uxhw-sstaMax.h).
 *
 *	Literature references:
 *
 *	  [Visw2006]    Visweswariah et al., "First-order incremental block-based
 *	                statistical timing analysis," IEEE Trans. CAD, vol. 25,
 *	                no. 10, 2006. — Foundational SSTA. Gaussian delay model
 *	                valid above threshold.
 *
 *	  [Blaauw2008]  Blaauw, Chopra, Srivastava, Scheffer, "Statistical timing
 *	                analysis: basic principles to state of the art," IEEE
 *	                Trans. CAD, vol. 27, no. 4, 2008. — Comprehensive SSTA
 *	                survey. Gaussian delay is the standard assumption for
 *	                above-threshold CMOS.
 *
 *	  [Balef2016]   Balef et al., "Log-skew-normal: a unified model for short
 *	                to long channel MOS delay distribution," IEEE Trans. CAD,
 *	                vol. 35, no. 12, 2016. — Unified LSN family: Gaussian at
 *	                above-threshold, log-normal at near/sub-threshold.
 *
 *	  [Clark1961]   Clark, "The greatest of a finite set of random variables,"
 *	                Operations Research, vol. 9, no. 2, 1961. — max() of two
 *	                Gaussians: exact mean and variance for jointly Gaussian
 *	                inputs. Used by --ssta-max=clark|canonical.
 *
 *	  [Borkar2003]  Borkar et al., "Parameter variations and impact on circuits
 *	                and microarchitecture," DAC 2003, pp. 338–342.
 *
 *	  [Pelgrom1989] Pelgrom et al., "Matching properties of MOS transistors,"
 *	                IEEE JSSC, vol. 24, no. 5, 1989.
 *
 *	  PROCESS PARAMETERS: Vth, L, Tox are universally Gaussian in SPICE MC,
 *	  validated by silicon [Borkar2003] [Pelgrom1989]. Above threshold:
 *	  delay ≈ linear(Vth, L) → Gaussian. Near/sub-threshold: delay ∝ exp(Vth)
 *	  → log-normal. [Visw2006] [Balef2016]
 *
 *	  3σ CORNER CONVENTION: Industry-standard SDF/timing files use min:typ:max
 *	  triples where corners = ±3σ from nominal. σ = (max − min) / 6.
 *
 *	  POSITIVITY: Delays ≥ 0. Gaussian is clamped via
 *	  UxHwDoubleLimitDistributionSupport(d, 0, ∞). Log-normal is strictly
 *	  positive by construction. At typical CV (~3–5%), clamping is academic;
 *	  meaningful at CV > ~20% (near-threshold). [Balef2016]
 *
 *	  SKEWNESS AT RECONVERGENT max() NODES: Even with Gaussian cell delays,
 *	  max() introduces skewness into path delays [Visw2006] [Blaauw2008]
 *	  [Clark1961]. std::max on the SCCE does not produce it (it returns one
 *	  input); Clark's max keeps the first two moments and drops the skew.
 *
 *	  UxHw API: https://docs.signaloid.io/docs/uxhw-api/
 */

#pragma once

#include <cmath>
#include <cstdint>

#include "dist_model.h"
#include "uxhw-sstaMax.h"


/*
 *	Forward-declare the UxHw API functions we use, rather than including
 *	uxhw.h directly, because uxhw.h has an unclosed extern "C" block
 *	that is incompatible with C++ inclusion.
 */
extern "C" {
uncertain double
UxHwDoubleGaussDist(double mean, double stddev);

uncertain double
UxHwDoubleUniformDist(double low, double high);

uncertain double
UxHwDoubleLognormalDist(double mu, double sigma);

uncertain double
UxHwDoubleMixture(uncertain double dist1, uncertain double dist2, double p);

uncertain double
UxHwDoubleLimitDistributionSupport(uncertain double value, double supportMin, double supportMax);

double
UxHwDoubleNthMoment(uncertain double value, size_t n);

double
UxHwDoubleSupportMin(uncertain double value);

double
UxHwDoubleSupportMax(uncertain double value);

void
UxHwDoublePropagateFunction(
	void ( * functionPtr )(void * args, double * input, size_t sizeOfInput, double * output, size_t sizeOfOutput),
	void *      args,
	uncertain double *    input,
	size_t sizeOfInput,
	uncertain double *    output,
	size_t sizeOfOutput);
}

/*
 *	[UxHw-SSTA Modification]
 *
 *	What:  Create a distributional delay from a (mean, std) pair.
 *
 *	Why:   Chipdb timing data provides min/typ/max corners per cell and
 *	       routing element. We convert these to a probability distribution
 *	       representing process variation, rather than collapsing to a
 *	       single worst-case value.
 *
 *	How:   Gaussian: direct parameterization, clamped to [0, ∞).
 *	       Log-normal: convert physical (mean, std) to log-space (μ_ln, σ_ln):
 *	         σ_ln² = ln(1 + CV²),  μ_ln = ln(mean) − σ_ln²/2
 *	       UxHwDoubleLognormalDist takes the parameters of the *underlying*
 *	       normal distribution ln(X) ~ N(μ_ln, σ_ln²).
 *
 *	Source:
 *	  [Visw2006]   Gaussian model valid above threshold.
 *	  [Balef2016]  Log-normal for near/sub-threshold; parameterization.
 *	  UxHw API:    https://docs.signaloid.io/docs/uxhw-api/
 */
static inline uncertain double
make_delay_dist(double mean, double std);

/*
 *	[UxHw-SSTA Modification]
 *
 *	What:  The unit normal of one element delay under the die-wide variation model
 *	       (--rho): rho * G + sqrt(1 - rho^2) * L, with G = g_ssta_global_source, ONE
 *	       value shared by every element (one UxHw ancestor), and L ~ N(0, 1) fresh.
 *	       sigma stays (max - min) / 6, so rho is the correlation between any two
 *	       element delays. For the lognormal model the split applies to ln(delay).
 */
static inline uncertain double
ssta_unit_normal(void)
{
	if (g_ssta_rho >= 1.0)
	{
		return g_ssta_global_source;
	}

	return g_ssta_rho * g_ssta_global_source + sqrt(1.0 - g_ssta_rho * g_ssta_rho) * UxHwDoubleGaussDist(0.0, 1.0);
}

static inline uncertain double
make_delay_dist(double mean, double std)
{
	/*
	 *	If std is zero or negligible, return deterministic value.
	 *	This handles architectures where min == max in the chipdb.
	 */
	if (std < 1e-15)
	{
		return mean;
	}

	/*
	 *	Pure canonical SSTA (--ssta-max pure) walks on records only: plain delays.
	 */
	if (g_ssta_max_form == kSstaMaxFormPure)
	{
		return mean;
	}

	uncertain double d;

	switch (g_dist_model)
	{
		case kDistModelGaussian:

			if (g_ssta_rho > 0.0)
			{
				d = mean + std * ssta_unit_normal();
			}
			else
			{
				d = UxHwDoubleGaussDist(mean, std);
			}
			d = UxHwDoubleLimitDistributionSupport(d, 0.0, INFINITY);
			break;

		case kDistModelLognormal:
			/*
			 *	LOG-NORMAL PARAMETERIZATION CONVERSION
			 *
			 *	UxHwDoubleLognormalDist(mu_ln, sigma_ln) expects the parameters
			 *	of the *underlying* normal distribution — i.e., the mean and
			 *	standard deviation of ln(X), NOT of X itself.
			 *
			 *	We have the physical mean and std of delay X in nanoseconds.
			 *
			 *	DERIVATION [Balef2016]:
			 *	  If Z ~ N(mu_ln, sigma_ln) and X = exp(Z), then X ~ LogNormal.
			 *	  sigma_ln^2 = ln(1 + std^2/mean^2)
			 *	  mu_ln      = ln(mean) - sigma_ln^2 / 2
			 */
		{
			double  cv2         = (std * std) / (mean * mean);
			double  sigma_ln    = sqrt(log(1.0 + cv2));
			double  mu_ln       = log(mean) - 0.5 * sigma_ln * sigma_ln;

			if (g_ssta_rho > 0.0)
			{
				d = uxHwSstaExpUncertain(mu_ln + sigma_ln * ssta_unit_normal());
			}
			else
			{
				d = UxHwDoubleLognormalDist(mu_ln, sigma_ln);
			}
		}
		break;

		default:
			d = mean;
			break;
	}

	return d;
}



/*
 *	[UxHw-SSTA Modification]
 *
 *	What:  Low-voltage element delays (--delay-model alpha-power, uxhw-sstaMax.h Version 5).
 *
 *	How:   An element with nominal delay dNom (the mean of its rise and fall corners, so the
 *	       nominal timing is unchanged) has delay dNom * F(G + dVl), with G the die-wide
 *	       threshold shift (g_ssta_global_source, one value per analysis) and dVl the element's
 *	       own local shift. The element also adds its local leakage factor exp(-dVl / (n vT))
 *	       to g_ssta_lv_leakage_sum; the analysis multiplies the mean by exp(-G / (n vT)).
 *	         UxHw cores: dVl = UxHwDoubleGaussDist(0, sigmaL) and G is the mixture's quantile
 *	           function of a uniform value (ssta_lv_global_source()), so F acts on the
 *	           distributions.
 *	         Native (compat library): dVl a truncated sample (rejection at +-truncation sd) and G
 *	           an inverse-transform sample, the whole-tool Monte Carlo ground truth.
 *	       Record-only forms (pure, sparse) return dNom: their records come from
 *	       make_delay_quad_record(), linearised at Vth0, or conditional on a fixed G.
 */
static inline int
ssta_lv_is_uxhw(void)
{
	static int  isKnown = 0;
	static int  isUxHw  = 0;

	if (!isKnown)
	{
		isUxHw  = (UxHwDoubleNthMoment(UxHwDoubleGaussDist(0.0, 1.0), 2) > 0.0);
		isKnown = 1;
	}

	return isUxHw;
}

static inline uncertain double
ssta_lv_truncated_unit_sample(void)
{
	const double        limit = g_ssta_low_voltage.physics.truncation;
	uncertain double    unit;

	do
	{
		unit = UxHwDoubleGaussDist(0.0, 1.0);
	} while (uxHwSstaFabsUncertain(unit) > limit);

	return unit;
}

static void
ssta_lv_global_quantile_callback(void * args, double *  input, size_t inputSize, double *  output, size_t outputSize)
{
	(void) args;
	(void) inputSize;
	(void) outputSize;
	output[0] = uxHwSstaLowVoltageGlobalQuantile(&g_ssta_low_voltage.physics, input[0]);
}

/*
 *	The global source: the mixture's quantile function of one uniform value, through a one-input
 *	UxHwDoublePropagateFunction, on every platform (natively, inverse-transform sampling). The
 *	SCCE toolchain stopped in main-unc.bc (Error 134) on C0Pro-L+ builds of this tool that call
 *	UxHwDoubleDistFromSamples or UxHwDoubleMixture here (2026-10-29), so neither is used.
 *	The uniform value is kept inside [p, 1 - p], p the normal tail beyond the truncation, so the
 *	component draws stay within +-truncation sd.
 */
static inline uncertain double
ssta_lv_global_source(void)
{
	const double        tail    = 0.5 * erfc(g_ssta_low_voltage.physics.truncation * 0.70710678118654752440);
	uncertain double    uniform = UxHwDoubleUniformDist(tail, 1.0 - tail);
	uncertain double    global  = 0.0;

	UxHwDoublePropagateFunction(ssta_lv_global_quantile_callback, NULL, &uniform, 1, &global, 1);

	return global;
}

/*
 *	[UxHw-SSTA Modification] Version 6: the field cell of the element being made (its position,
 *	g_ssta_element_x and _y, set by the caller in fractions of the larger die dimension).
 */
static inline int
ssta_v6_element_cell(void)
{
	return uxHwSstaFieldCell(&g_ssta_field, g_ssta_element_x, g_ssta_element_y);
}

/*
 *	[UxHw-SSTA Modification] Version 6: the die sources of one analysis, after the threshold
 *	source G (g_ssta_global_source): on UxHw cores UxHw values (droop median exp(s Z), temperature
 *	UxHwDoubleUniformDist, length and extra factors sigma Z, Z = UxHwDoubleGaussDist(0, 1)), natively
 *	one sample each (Z truncated at the truncation). With --variation spatial, the field's
 *	components Z_k (the first fieldComponents, all if 0) and the cell values sum_k L_ck Z_k.
 */
static inline uncertain double
ssta_v6_unit(void)
{
	return ssta_lv_is_uxhw() ? UxHwDoubleGaussDist(0.0, 1.0) : ssta_lv_truncated_unit_sample();
}

static inline void
ssta_v6_die_sources(void)
{
	const UxHwSstaDie * die     = &g_ssta_low_voltage.die;
	const int           active  = uxHwSstaDieActive(die);

	for (int jj = 0; jj < kUxHwSstaDieMaxSources; jj++)
	{
		g_ssta_die_values[jj] = uxHwSstaDieNominal(die, jj);
	}

	g_ssta_die_values[kUxHwSstaDieThreshold] = g_ssta_global_source;

	for (int g = 0; g < kUxHwSstaDieMaxSources; g++)
	{
		g_ssta_group_counts[g] = 0;
	}

	for (int jj = 1; jj < active; jj++)
	{
		if (jj == kUxHwSstaDieDroop)
		{
			g_ssta_die_values[jj] = die->droopMedian * uxHwSstaExpUncertain(die->droopLogSigma * ssta_v6_unit());
		}
		else if (jj == kUxHwSstaDieTemperature)
		{
			g_ssta_die_values[jj] = UxHwDoubleUniformDist(die->temperatureLow, die->temperatureHigh);
		}
		else
		{
			g_ssta_die_values[jj] = ((jj == kUxHwSstaDieLength) ? die->lengthSigma : die->extraSigma) * ssta_v6_unit();
		}
	}

	if (die->variation == kUxHwSstaVariationSpatial)
	{
		const int cells = g_ssta_field.cells;

		for (int k = 0; k < g_ssta_field.components; k++)
		{
			g_ssta_field_units[k] = ssta_v6_unit();
		}

		for (int c = 0; c < cells; c++)
		{
			uncertain double value = 0.0;

			for (int k = 0; k < g_ssta_field.components; k++)
			{
				value = value + g_ssta_field.loading[c * cells + k] * g_ssta_field_units[k];
			}

			g_ssta_cell_values[c]   = value;
			g_ssta_cell_counts[c]   = 0;
		}
	}
}

static inline uncertain double
make_delay_lowvoltage(double nominal)
{
	const UxHwSstaLowVoltage *  lv = &g_ssta_low_voltage.physics;
	uncertain double            local;

	if (nominal <= 0.0)
	{
		return nominal;
	}
	g_ssta_lv_leakage_count++;

	if ((g_ssta_low_voltage.die.variation == kUxHwSstaVariationSpatial) && !g_ssta_die_has_node && !g_ssta_lv_has_fixed_global)
	{
		g_ssta_cell_counts[ssta_v6_element_cell()]++;
	}

	if (g_ssta_low_voltage.die.extraThreshold && !g_ssta_die_has_node && (uxHwSstaDieActive(&g_ssta_low_voltage.die) > kUxHwSstaDieFirstExtra))
	{
		g_ssta_group_counts[g_ssta_element_ordinal % (uxHwSstaDieActive(&g_ssta_low_voltage.die) - kUxHwSstaDieFirstExtra)]++;
	}

	if ((g_ssta_max_form == kSstaMaxFormPure) || (g_ssta_max_form == kSstaMaxFormSparse) || g_ssta_lv_has_fixed_global
	    || g_ssta_die_has_node)
	{
		return nominal;
	}

	local = ssta_lv_is_uxhw() ? UxHwDoubleGaussDist(0.0, lv->sigmaLocal) : lv->sigmaLocal * ssta_lv_truncated_unit_sample();

	if (g_ssta_low_voltage.die.variation != kUxHwSstaVariationLowVoltage)
	{
		/*
		 *	Version 6: the die sources g_ssta_die_values (UxHw values or one sample each) and,
		 *	with --variation spatial, the field value of the element's cell.
		 */
		const UxHwSstaDie * die     = &g_ssta_low_voltage.die;
		const int           active  = uxHwSstaDieActive(die);
		uncertain double    shift   = g_ssta_global_source + local;

		if (die->variation == kUxHwSstaVariationSpatial)
		{
			shift = shift + g_ssta_cell_values[ssta_v6_element_cell()];
		}

		if (g_ssta_low_voltage.leakageLocal == kLowVoltageLeakageLocalSum)
		{
			g_ssta_lv_leakage_sum += uxHwSstaDieLeakageFactorUncertain(
				lv, die, g_ssta_die_values, active,
				shift + uxHwSstaDieGroupShiftUncertain(die, g_ssta_die_values, active, g_ssta_element_ordinal)
			);
		}

		return nominal * uxHwSstaDieDelayFactorUncertain(lv, die, g_ssta_die_values, active, g_ssta_element_ordinal, shift);
	}

	if (g_ssta_low_voltage.leakageLocal == kLowVoltageLeakageLocalSum)
	{
		g_ssta_lv_leakage_sum += uxHwSstaLowVoltageLeakageFactorUncertain(lv, local);
	}

	return nominal * uxHwSstaLowVoltageDelayFactorUncertain(lv, g_ssta_global_source + local);
}

static inline UxHwSstaCanonical
make_delay_lowvoltage_record(double nominal)
{
	if (nominal <= 0.0)
	{
		return uxHwSstaCanonicalConstant(nominal);
	}

	if (g_ssta_low_voltage.die.variation != kUxHwSstaVariationLowVoltage)
	{
		/*
		 *	Version 6: the record at the current die node (uxHwSstaDieElementRecord).
		 */
		const UxHwSstaDie * die             = &g_ssta_low_voltage.die;
		const double *      row             = NULL;
		double              fieldVariance   = 0.0;

		if (die->variation == kUxHwSstaVariationSpatial)
		{
			row             = &g_ssta_field.loading[ssta_v6_element_cell() * g_ssta_field.cells];
			fieldVariance   = die->fieldSigma * die->fieldSigma;
		}

		return uxHwSstaDieElementRecord(
			&g_ssta_low_voltage.physics, die, &g_ssta_die_node, row, fieldVariance,
			g_ssta_element_ordinal, nominal
		);
	}

	if (g_ssta_lv_has_fixed_global)
	{
		return uxHwSstaLowVoltageConditionalElement(&g_ssta_low_voltage.physics, nominal, g_ssta_lv_fixed_global);
	}

	return uxHwSstaLowVoltageLinearElement(&g_ssta_low_voltage.physics, nominal);
}

/*
 *	[UxHw-SSTA Modification]
 *
 *	What:  Convert a four-corner delay (minRise, maxRise, minFall, maxFall)
 *	       from any architecture's DelayQuad into a distributional double.
 *
 *	Why:   Rise and fall delays have different means and spreads. A 50/50
 *	       mixture better represents the true cell behavior than collapsing
 *	       to a single worst-case value.
 *
 *	How:   Uses min/max as ±3σ corners: μ = (min+max)/2, σ = (max−min)/6.
 *	       Constructs rise and fall distributions separately, then combines
 *	       as a 50/50 mixture. If rise == fall, skips the mixture.
 *
 *	       All input values are in picoseconds (the internal unit of most
 *	       nextpnr architectures). Converted to nanoseconds internally (÷1000).
 *
 *	Note on the max() operation and skewness:
 *
 *	  Even though we model individual cell delays as Gaussian (symmetric),
 *	  the max() operation at reconvergent nodes naturally introduces
 *	  RIGHT SKEWNESS (positive skew) into path delays. This is a
 *	  fundamental mathematical property: max(X, Y) of symmetric RVs is
 *	  asymmetric.
 *
 *	  std::max on the SCCE is a branch on the particle values and returns
 *	  one input, so it does not produce this skew; see ssta_max() below.
 *
 *	Source:
 *	  [Clark1961]   Clark, "The greatest of a finite set of random
 *	                variables," Oper. Res., vol. 9, no. 2, 1961.
 *	  [Blaauw2008]  Blaauw et al., "Statistical timing analysis: basic
 *	                principles to state of the art," IEEE TCAD 2008.
 *	  UxHw API:     https://docs.signaloid.io/docs/uxhw-api/
 */
static inline uncertain double
make_delay_quad(
	int32_t min_rise,
	int32_t max_rise,
	int32_t min_fall,
	int32_t max_fall)
{
	double  rise_mu     = (min_rise + max_rise) / 2000.0;
	double  rise_sig    = (max_rise - min_rise) / 6000.0;
	double  fall_mu     = (min_fall + max_fall) / 2000.0;
	double  fall_sig    = (max_fall - min_fall) / 6000.0;

	if (g_ssta_low_voltage.enabled)
	{
		return make_delay_lowvoltage(0.5 * (rise_mu + fall_mu));
	}

	/*
	 *	If rise == fall (degenerate DelayQuad), skip the mixture.
	 */
	if (rise_mu == fall_mu && rise_sig == fall_sig)
	{
		return make_delay_dist(rise_mu, rise_sig);
	}

	uncertain double    rise    = make_delay_dist(rise_mu, rise_sig);
	uncertain double    fall    = make_delay_dist(fall_mu, fall_sig);

	/*
	 *	UxHwDoubleMixture(a, b, aScale) creates a mixture distribution
	 *	containing distribution 'a' with probability aScale and
	 *	distribution 'b' with probability (1 - aScale).
	 *	Ref: https://docs.signaloid.io/docs/uxhw-api/inserting-uncertainty/mixture/
	 */
	return UxHwDoubleMixture(rise, fall, 0.5);
}


/*
 *	[UxHw-SSTA Modification]
 *
 *	What:  Convert a min:typ:max triple (in picoseconds) to a distributional
 *	       double.
 *
 *	Why:   Used for ice40 IOPATH lines that have full min:typ:max triples
 *	       per edge direction, and for SETUP/HOLD constraint lines.
 *
 *	How:   When typ is available, use it as the mean (more accurate than
 *	       midpoint for asymmetric corners). σ = (max − min) / 6.
 *
 *	Note:  If all values are 0 (common for HOLD), return 0.0 directly —
 *	       log(0) is undefined and a distribution around zero is unphysical.
 *	       If min == max (no spread), return the deterministic value.
 */
static inline uncertain double
make_delay_single(int32_t min_ps, int32_t typ_ps, int32_t max_ps)
{
	if (min_ps == 0 && typ_ps == 0 && max_ps == 0)
	{
		return 0.0;
	}

	double  mu  = typ_ps / 1000.0;
	double  sig = (max_ps - min_ps) / 6000.0;

	if ((sig <= 0.0) || g_ssta_low_voltage.enabled)
	{
		return mu;
	}

	return make_delay_dist(mu, sig);
}


/*
 *	[UxHw-SSTA Modification]
 *
 *	What:  Convert a min/max pair (in picoseconds) to a distributional double.
 *
 *	Why:   Used when typ is not available (ECP5, MachXO2, Nexus, Himbaechel).
 *	       μ = (min+max)/2, σ = (max−min)/6.
 *
 *	How:   For a symmetric distribution (Gaussian), the midpoint is exact.
 *	       For log-normal, the midpoint is a close approximation at small CV.
 */
static inline uncertain double
make_delay_minmax(int32_t min_ps, int32_t max_ps)
{
	if (min_ps == 0 && max_ps == 0)
	{
		return 0.0;
	}

	double  mu  = (min_ps + max_ps) / 2000.0;
	double  sig = (max_ps - min_ps) / 6000.0;

	if ((sig <= 0.0) || g_ssta_low_voltage.enabled)
	{
		return mu;
	}

	return make_delay_dist(mu, sig);
}


/*
 *	[UxHw-SSTA Modification]
 *
 *	What:  Canonical records (uxhw-sstaMax.h) of the delays above, for --ssta-max
 *	       hybrid and pure. One shared source, G (g_ssta_sources = 1; Version 6 sets it to the
 *	       record sources of the walk: free die sources and field components).
 *
 *	How:   uxHwSstaCanonicalElement() (uxhw-sstaMax.h Version 3) for each element under
 *	       --dist-model: sensitivity Cov(d, G), rho * std (gaussian) or rho * mean * s_ln
 *	       (lognormal), and the residual that gives the element variance std^2. A rise/fall
 *	       50:50 mixture is uxHwSstaCanonicalMixture() of the two element records: mean
 *	       (mu_r + mu_f) / 2, the mean of the two sensitivities, and the mixture variance
 *	       (var_r + var_f) / 2 + (mu_r - mu_f)^2 / 4. The [0, inf) clamp of the Gaussian
 *	       model is not modelled.
 */
static inline UxHwSstaCanonical
make_delay_record(double mean, double std)
{
	if (std < 1e-15)
	{
		return uxHwSstaCanonicalConstant(mean);
	}

	return uxHwSstaCanonicalElement(
		mean, std, g_ssta_rho,
		(g_dist_model == kDistModelLognormal) ? kUxHwSstaSourceModelLognormal : kUxHwSstaSourceModelGaussian
	);
}

static inline UxHwSstaCanonical
make_delay_quad_record(int32_t min_rise, int32_t max_rise, int32_t min_fall, int32_t max_fall)
{
	const double    rise_mu     = (min_rise + max_rise) / 2000.0;
	const double    rise_sig    = (max_rise - min_rise) / 6000.0;
	const double    fall_mu     = (min_fall + max_fall) / 2000.0;
	const double    fall_sig    = (max_fall - min_fall) / 6000.0;

	if (g_ssta_low_voltage.enabled)
	{
		return make_delay_lowvoltage_record(0.5 * (rise_mu + fall_mu));
	}

	if (rise_mu == fall_mu && rise_sig == fall_sig)
	{
		return make_delay_record(rise_mu, rise_sig);
	}

	{
		const UxHwSstaCanonical rise    = make_delay_record(rise_mu, rise_sig);
		const UxHwSstaCanonical fall    = make_delay_record(fall_mu, fall_sig);

		return uxHwSstaCanonicalMixture(&rise, &fall, 0.5, g_ssta_sources);
	}
}


/*
 *	[UxHw-SSTA Modification]
 *
 *	What:  Distributional max/min and comparison helpers for the SSTA pass.
 *
 *	Why:   On the SCCE, std::max(a, b) is (a < b) ? b : a. The comparison
 *	       sees only the particle values, so it returns one whole input
 *	       distribution, not the distribution of the max. --ssta-max selects
 *	       the max instead (uxhw-sstaMax.h): Clark's moments as a Gaussian, or
 *	       the canonical tightness form. UxHwDoublePropagateFunction is a
 *	       further alternative that evaluates fmax/fmin on the distributions.
 *
 *	       Similarly, for greater-than / less-than comparisons on distributional
 *	       values, UxHwDoubleSupportMin / UxHwDoubleSupportMax provide the
 *	       bounds of each distribution's support, enabling conservative
 *	       comparisons that account for the full range of possible values.
 *
 *	How:   When g_use_propagate_minmax is set (via --use-distributional-comparemax CLI flag):
 *	         - ssta_max / ssta_min use UxHwDoublePropagateFunction with fmax/fmin
 *	         - ssta_greater_than / ssta_less_than compare SupportMax values
 *	       When not set, these fall back to std::max / std::min / operator< / operator>.
 *
 *	Source:
 *	  UxHw PropagateFunction API:
 *	    https://docs.signaloid.io/docs/uxhw-api/
 *	  UxHw SupportMin/SupportMax API:
 *	    https://docs.signaloid.io/docs/uxhw-api/
 */


/*
 *	Callback functions for UxHwDoublePropagateFunction.
 *	Static linkage: each translation unit gets its own copy (required
 *	because this is a header file, and function pointers need stable
 *	addresses — cannot be inline).
 */
static void
ssta_max_callback(
	void *      args,
	double *    input,
	size_t      sizeOfInput,
	double *    output,
	size_t      sizeOfOutput)
{
	(void) args;
	(void) sizeOfInput;
	(void) sizeOfOutput;
	output[0] = fmax(input[0], input[1]);
}

static void
ssta_min_callback(
	void *      args,
	double *    input,
	size_t      sizeOfInput,
	double *    output,
	size_t      sizeOfOutput)
{
	(void) args;
	(void) sizeOfInput;
	(void) sizeOfOutput;
	output[0] = fmin(input[0], input[1]);
}


/*
 *	ssta_max — Arrival-time max of two delay values, as selected by --ssta-max.
 *
 *	  particle	std::max. On the SCCE this is a branch on the particle values: it
 *			returns one whole input distribution, not the distribution of the max.
 *	  clark		Clark's moments of max(a, b) as a fresh Gaussian [Clark1961].
 *	  canonical	T*a + (1 - T)*b + c*Z + d, the tightness form [Visw2006].
 *	  propagate	UxHwDoublePropagateFunction(fmax) on both inputs
 *			(--use-distributional-comparemax).
 *	On native (Monte Carlo) builds every form returns the max of the two samples.
 */
static inline uncertain double
ssta_max(uncertain double a, uncertain double b)
{
	if (g_ssta_max_form == kSstaMaxFormPropagate)
	{
		uncertain double    input[2] = { a, b };
		uncertain double    output;

		UxHwDoublePropagateFunction(
			&ssta_max_callback,
			NULL,
			input,
			2,
			&output,
			1
		);

		return output;
	}

	return uxHwSstaMax((UxHwSstaMaxForm) g_ssta_max_form, a, b);
}


/*
 *	ssta_min — Distributional min of two delay values.
 *
 *	When g_use_propagate_minmax is set, uses UxHwDoublePropagateFunction
 *	to compute the true distributional min(a, b). Otherwise, falls back
 *	to std::min.
 */
static inline uncertain double
ssta_min(uncertain double a, uncertain double b)
{
	if (g_use_propagate_minmax)
	{
		uncertain double    input[2] = { a, b };
		uncertain double    output;

		UxHwDoublePropagateFunction(
			&ssta_min_callback,
			NULL,
			input,
			2,
			&output,
			1
		);

		return output;
	}

	return std::min(a, b);
}


/*
 *	ssta_greater_than — Distributional comparison: is a > b?
 *
 *	When g_use_propagate_minmax is set, compares the upper support bounds
 *	of both distributions: UxHwDoubleSupportMax(a) > UxHwDoubleSupportMax(b).
 *	This selects the value whose worst-case (maximum possible) is larger —
 *	appropriate for timing analysis where we track worst-case paths.
 *
 *	When not set, falls back to plain operator>.
 */
static inline bool
ssta_greater_than(uncertain double a, uncertain double b)
{
	if (g_use_propagate_minmax)
	{
		return UxHwDoubleSupportMax(a) > UxHwDoubleSupportMax(b);
	}

	return a > b;
}


/*
 *	ssta_less_than — Distributional comparison: is a < b?
 *
 *	When g_use_propagate_minmax is set, compares the upper support bounds:
 *	UxHwDoubleSupportMax(a) < UxHwDoubleSupportMax(b).
 *
 *	When not set, falls back to plain operator<.
 */
static inline bool
ssta_less_than(uncertain double a, uncertain double b)
{
	if (g_use_propagate_minmax)
	{
		return UxHwDoubleSupportMax(a) < UxHwDoubleSupportMax(b);
	}

	return a < b;
}
