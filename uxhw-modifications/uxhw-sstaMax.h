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
 *	uxhw-sstaMax.h: the arrival-time max of block-based SSTA on UxHw values.
 *
 *	Version 7.1, 2026-10-30 (conditional element records drop quadrature nodes at which Vth reaches the supply).
 *	Version 7, 2026-10-30 (adds threshold-shift extra sources on element groups, up to 16 die sources,
 *	and die points conditional on leading field components). Version 6, 2026-10-30 (adds several die-level sources: supply droop, temperature, channel
 *	length and extra factors; a spatially correlated within-die field with its principal
 *	components; element records at die nodes; tensor, Smolyak and quasi-Monte Carlo die points).
 *	Version 5, 2026-10-29, added low-voltage delay physics: alpha-power element delays of a
 *	threshold voltage with a mixture global shift and local mismatch, leakage, and the linearised
 *	and conditional element records. Version 4, 2026-10-28, added sparse canonical records, in
 *	which every element's local variation is a source of its own, and the joint final step of two
 *	outputs. Version 3, 2026-10-25, added
 *	lognormal sources: element records and the lognormal final step of pure canonical SSTA. Version 2, 2026-10-20, added the canonical record, the hybrid max and
 *	pure canonical SSTA; Version 1 had particle, clark and canonical only.
 *	Master copy: uxhw-modifications/uxhw-sstaMax.h in Signaloid-Demo-EDA-nextpnr.
 *	Bump the version when the formulas change.
 *
 *	Self-contained (C99 or C++, no nextpnr types), so other timing tools can include it.
 *
 *	Forms (UxHwSstaMaxForm):
 *	  particle	(a < b) ? b : a, as std::max. The branch sees only the particle values,
 *			so it returns one whole input distribution.
 *	  clark		Clark's moments of max(A, B) [Clark1961], returned as a fresh Gaussian.
 *	  canonical	T*A + (1 - T)*B + c*Z + d, the tightness form of block-based SSTA
 *			[Visw2006]: T = Phi(alpha) is the tightness, d = theta*phi(alpha) restores
 *			Clark's mean, Z ~ N(0, 1) is fresh and c tops the variance up to Clark's.
 *			The T*A + (1 - T)*B part keeps whatever dependence on shared sources the
 *			core tracks in A and B, through every later reconvergence.
 *
 *	Canonical records (Version 2): a record {mean, sensitivity[K], residual} beside each
 *	value is the first-order canonical form d0 + sum_i a_i X_i + r R of [Visw2006], with
 *	K shared unit sources X_i and an independent unit residual R, in plain doubles.
 *	  hybrid	the values stay UxHw values, but theta^2 = varA + varB - 2 sum_i a_i b_i
 *			comes from the records, not from NthMoment. The result is
 *			T*A + (1 - T)*B + c*Z + d, with c^2 = v - Var(T*A + (1 - T)*B) from the
 *			records. Use it on cores whose tracked covariance is wrong.
 *	  pure		classical canonical SSTA: the walk runs on records only and UxHw is
 *			used only to turn the final record into a distribution.
 *	Record arithmetic: a sum adds means and sensitivities and combines residuals in
 *	quadrature. A max takes Clark's mean m and variance v, sensitivities
 *	T a_A + (1 - T) a_B, and the residual that makes the record's variance equal v.
 *	The residuals of two records are treated as independent of each other.
 *
 *	Inputs to Clark's formulas, all read from UxHw:
 *	  muA, muB	UxHwDoubleNthMoment(., 1)
 *	  varA, varB	UxHwDoubleNthMoment(., 2), the central moment (the variance)
 *	  theta^2	UxHwDoubleNthMoment(A - B, 2), which carries Cov(A, B) as the core
 *			tracks it: theta^2 = varA + varB - 2 Cov(A, B).
 *
 *	With alpha = (muA - muB) / theta and T = Phi(alpha):
 *	  m  = muA T + muB (1 - T) + theta phi(alpha)
 *	  s2 = (muA^2 + varA) T + (muB^2 + varB) (1 - T) + (muA + muB) theta phi(alpha)
 *	  v  = s2 - m^2
 *	These are the exact mean and variance of max(A, B) when A and B are jointly Gaussian.
 *	When theta is negligible (A - B is deterministic, or the platform has no moments, as in
 *	the native Monte Carlo build, where NthMoment(x, 2) is 0), every form returns the input
 *	with the larger mean, which on samples is the exact max.
 *
 *	References:
 *	  [Clark1961]	C. E. Clark, "The greatest of a finite set of random variables,"
 *			Operations Research, 9(2), 1961.
 *	  [Visw2006]	C. Visweswariah et al., "First-order incremental block-based
 *			statistical timing analysis," IEEE TCAD, 25(10), 2006.
 */

#ifndef UXHW_SSTA_MAX_H
 #define UXHW_SSTA_MAX_H

 #include <math.h>
 #include <stddef.h>
 #include <stdlib.h>
 #include <string.h>

/*
 *	The uncertain type modifier. The SDK defines `uncertain` (in uncertain-datatype.h)
 *	when ENABLE_UNCERTAIN_TYPE_MODIFIER is set, and the native compatibility header
 *	defines nothing, so the fallbacks here make the annotation compile away natively.
 */
 #ifndef SignaloidUncertainModifier
  #if defined(__SIGNALOID_STDIO__) && defined(ENABLE_UNCERTAIN_TYPE_MODIFIER)
   #define SignaloidUncertainModifier "U"
  #else
   #define SignaloidUncertainModifier ""
  #endif
 #endif

 #ifndef uncertain
  #ifdef ENABLE_UNCERTAIN_TYPE_MODIFIER
   #define uncertain __attribute__((__uncertain))
  #else
   #define uncertain
  #endif
 #endif

 #ifdef __cplusplus
extern "C" {
 #endif

uncertain double
UxHwDoubleGaussDist(double mean, double standardDeviation);

double
UxHwDoubleNthMoment(uncertain double value, size_t n);

 #ifdef ENABLE_UNCERTAIN_TYPE_MODIFIER

uncertain double
uexp(uncertain double value);

uncertain double
ulog(uncertain double value);

uncertain double
usqrt(uncertain double value);

uncertain double
ufabs(uncertain double value);

uncertain double
upow(uncertain double base, uncertain double exponent);
 #endif

 #ifdef __cplusplus
}
 #endif

/*
 *	Math functions of `uncertain double` values. In C++ with the system libstdc++ (SDKs that
 *	link against glibc, for example 8.6.2), `exp(x)` of an uncertain value is ambiguous: no
 *	overload of <cmath> matches exactly. libc++ (SDKs that link against musl) maps these
 *	overloads to the `u` functions of the UxHw API, so calling those directly gives the same
 *	result with both libraries. Native builds have no uncertain type, so the plain functions
 *	serve.
 */
 #ifdef ENABLE_UNCERTAIN_TYPE_MODIFIER
static inline uncertain double
uxHwSstaExpUncertain(uncertain double value)
{
	return uexp(value);
}

static inline uncertain double
uxHwSstaLogUncertain(uncertain double value)
{
	return ulog(value);
}

static inline uncertain double
uxHwSstaSqrtUncertain(uncertain double value)
{
	return usqrt(value);
}

static inline uncertain double
uxHwSstaFabsUncertain(uncertain double value)
{
	return ufabs(value);
}

static inline uncertain double
uxHwSstaPowBothUncertain(uncertain double base, uncertain double exponent)
{
	return upow(base, exponent);
}
 #else
static inline uncertain double
uxHwSstaExpUncertain(uncertain double value)
{
	return exp(value);
}

static inline uncertain double
uxHwSstaLogUncertain(uncertain double value)
{
	return log(value);
}

static inline uncertain double
uxHwSstaSqrtUncertain(uncertain double value)
{
	return sqrt(value);
}

static inline uncertain double
uxHwSstaFabsUncertain(uncertain double value)
{
	return fabs(value);
}

static inline uncertain double
uxHwSstaPowBothUncertain(uncertain double base, uncertain double exponent)
{
	return pow(base, exponent);
}
 #endif

typedef enum
{
	kUxHwSstaMaxFormParticle    = 0,
	kUxHwSstaMaxFormClark       = 1,
	kUxHwSstaMaxFormCanonical   = 2,
} UxHwSstaMaxForm;

typedef struct
{
	double  mean;
	double  variance;
	double  tightness;
	double  meanShift;
	int     isDegenerate;
} UxHwSstaMaxMoments;

/*
 *	theta below this fraction of the larger |mean| (or below the absolute floor) is
 *	treated as zero: A - B is then deterministic to working precision.
 */
static const double kUxHwSstaMaxConstantRelativeThetaFloor      = 1e-9;
static const double kUxHwSstaMaxConstantAbsoluteThetaFloor      = 1e-300;
static const double kUxHwSstaMaxConstantInverseSquareRootTwo    = 0.70710678118654752440;
static const double kUxHwSstaMaxConstantInverseSquareRootTwoPi  = 0.39894228040143267794;

/*
 *	Clark's moments from scalars. Pure arithmetic, so it is testable without UxHw.
 */
static inline UxHwSstaMaxMoments
uxHwSstaMaxClarkMoments(double meanA, double varianceA, double meanB, double varianceB, double thetaSquared)
{
	UxHwSstaMaxMoments  moments;
	const double        scale   = fmax(fabs(meanA), fabs(meanB));
	const double        theta   = (thetaSquared > 0.0) ? sqrt(thetaSquared) : 0.0;

	if ((theta <= kUxHwSstaMaxConstantRelativeThetaFloor * scale) || (theta <= kUxHwSstaMaxConstantAbsoluteThetaFloor))
	{
		const int isAGreater = (meanA >= meanB);

		moments.mean            = isAGreater ? meanA : meanB;
		moments.variance        = isAGreater ? varianceA : varianceB;
		moments.tightness       = isAGreater ? 1.0 : 0.0;
		moments.meanShift       = 0.0;
		moments.isDegenerate    = 1;

		return moments;
	}

	{
		const double    alpha           = (meanA - meanB) / theta;
		const double    tightness       = 0.5 * erfc(-alpha * kUxHwSstaMaxConstantInverseSquareRootTwo);
		const double    density         = kUxHwSstaMaxConstantInverseSquareRootTwoPi * exp(-0.5 * alpha * alpha);
		const double    mean            = meanA * tightness + meanB * (1.0 - tightness) + theta * density;
		const double    secondMoment    = (meanA * meanA + varianceA) * tightness
		                                  + (meanB * meanB + varianceB) * (1.0 - tightness)
		                                  + (meanA + meanB) * theta * density;
		const double variance = secondMoment - mean * mean;

		moments.mean            = mean;
		moments.variance        = (variance > 0.0) ? variance : 0.0;
		moments.tightness       = tightness;
		moments.meanShift       = theta * density;
		moments.isDegenerate    = 0;
	}

	return moments;
}

/*
 *	Clark's moments of max(a, b) for two UxHw values.
 */
static inline UxHwSstaMaxMoments
uxHwSstaMaxMomentsOf(uncertain double a, uncertain double b)
{
	return uxHwSstaMaxClarkMoments(
		UxHwDoubleNthMoment(a, 1),
		UxHwDoubleNthMoment(a, 2),
		UxHwDoubleNthMoment(b, 1),
		UxHwDoubleNthMoment(b, 2),
		UxHwDoubleNthMoment(a - b, 2)
	);
}

static inline uncertain double
uxHwSstaMaxParticle(uncertain double a, uncertain double b)
{
	return (a < b) ? b : a;
}

static inline uncertain double
uxHwSstaMaxClark(uncertain double a, uncertain double b)
{
	const UxHwSstaMaxMoments moments = uxHwSstaMaxMomentsOf(a, b);

	if (moments.isDegenerate)
	{
		return (moments.tightness > 0.5) ? a : b;
	}

	if (moments.variance <= 0.0)
	{
		return moments.mean;
	}

	return UxHwDoubleGaussDist(moments.mean, sqrt(moments.variance));
}

static inline uncertain double
uxHwSstaMaxCanonical(uncertain double a, uncertain double b)
{
	const UxHwSstaMaxMoments moments = uxHwSstaMaxMomentsOf(a, b);

	if (moments.isDegenerate)
	{
		return (moments.tightness > 0.5) ? a : b;
	}

	{
		const uncertain double  blend               = moments.tightness * a + (1.0 - moments.tightness) * b;
		const double            blendVariance       = UxHwDoubleNthMoment(blend, 2);
		const double            residualVariance    = moments.variance - blendVariance;

		if (residualVariance <= 0.0)
		{
			return blend + moments.meanShift;
		}

		return blend + UxHwDoubleGaussDist(0.0, sqrt(residualVariance)) + moments.meanShift;
	}
}

static inline uncertain double
uxHwSstaMax(UxHwSstaMaxForm form, uncertain double a, uncertain double b)
{
	switch (form)
	{
		case kUxHwSstaMaxFormClark:
		{
			return uxHwSstaMaxClark(a, b);
		}

		case kUxHwSstaMaxFormCanonical:
		{
			return uxHwSstaMaxCanonical(a, b);
		}

		case kUxHwSstaMaxFormParticle:
		default:
		{
			return uxHwSstaMaxParticle(a, b);
		}
	}
}

/*
 *	Version 2: canonical records, the hybrid max and pure canonical SSTA.
 */
/*
 *	Capacity of a record's sensitivity list. Version 6 needs the die sources and the retained
 *	field components (at most 8 x 8 cells by default); a build may lower it with
 *	-DUXHW_SSTA_CANONICAL_MAX_SOURCES=N to save memory.
 */
 #ifndef UXHW_SSTA_CANONICAL_MAX_SOURCES
  #define UXHW_SSTA_CANONICAL_MAX_SOURCES 76
 #endif

typedef enum
{
	kUxHwSstaCanonicalMaxSources = UXHW_SSTA_CANONICAL_MAX_SOURCES,
} UxHwSstaCanonicalSize;

typedef struct
{
	double  mean;
	double  sensitivity[kUxHwSstaCanonicalMaxSources];
	double  residual;
} UxHwSstaCanonical;

static inline UxHwSstaCanonical
uxHwSstaCanonicalConstant(double value)
{
	UxHwSstaCanonical record;

	record.mean = value;

	for (int ii = 0; ii < kUxHwSstaCanonicalMaxSources; ii++)
	{
		record.sensitivity[ii] = 0.0;
	}

	record.residual = 0.0;

	return record;
}

static inline double
uxHwSstaCanonicalVariance(const UxHwSstaCanonical * record, int sources)
{
	double variance = record->residual * record->residual;

	for (int ii = 0; ii < sources; ii++)
	{
		variance += record->sensitivity[ii] * record->sensitivity[ii];
	}

	return variance;
}

static inline double
uxHwSstaCanonicalCovariance(const UxHwSstaCanonical * a, const UxHwSstaCanonical *  b, int sources)
{
	double covariance = 0.0;

	for (int ii = 0; ii < sources; ii++)
	{
		covariance += a->sensitivity[ii] * b->sensitivity[ii];
	}

	return covariance;
}

static inline UxHwSstaCanonical
uxHwSstaCanonicalAdd(const UxHwSstaCanonical * a, const UxHwSstaCanonical *  b, int sources)
{
	UxHwSstaCanonical sum = uxHwSstaCanonicalConstant(a->mean + b->mean);

	for (int ii = 0; ii < sources; ii++)
	{
		sum.sensitivity[ii] = a->sensitivity[ii] + b->sensitivity[ii];
	}

	sum.residual = sqrt(a->residual * a->residual + b->residual * b->residual);

	return sum;
}

/*
 *	Clark's moments of max(A, B) from two records, with theta^2 from their sensitivities.
 */
static inline UxHwSstaMaxMoments
uxHwSstaCanonicalMoments(const UxHwSstaCanonical * a, const UxHwSstaCanonical *  b, int sources)
{
	const double    varianceA       = uxHwSstaCanonicalVariance(a, sources);
	const double    varianceB       = uxHwSstaCanonicalVariance(b, sources);
	const double    thetaSquared    = varianceA + varianceB - 2.0 * uxHwSstaCanonicalCovariance(a, b, sources);

	return uxHwSstaMaxClarkMoments(a->mean, varianceA, b->mean, varianceB, thetaSquared);
}

/*
 *	The record of max(A, B). Also returns Clark's moments, for the hybrid max.
 */
static inline UxHwSstaCanonical
uxHwSstaCanonicalMax(const UxHwSstaCanonical * a, const UxHwSstaCanonical *  b, int sources, UxHwSstaMaxMoments *  momentsOut)
{
	const UxHwSstaMaxMoments    moments = uxHwSstaCanonicalMoments(a, b, sources);
	UxHwSstaCanonical           result;

	if (momentsOut != NULL)
	{
		*momentsOut = moments;
	}

	if (moments.isDegenerate)
	{
		return (moments.tightness > 0.5) ? *a : *b;
	}

	result = uxHwSstaCanonicalConstant(moments.mean);

	for (int ii = 0; ii < sources; ii++)
	{
		result.sensitivity[ii] = moments.tightness * a->sensitivity[ii] + (1.0 - moments.tightness) * b->sensitivity[ii];
	}

	{
		const double residualVariance = moments.variance - uxHwSstaCanonicalVariance(&result, sources);

		result.residual = (residualVariance > 0.0) ? sqrt(residualVariance) : 0.0;
	}

	return result;
}

/*
 *	Hybrid max: UxHw values a, b with records recordA, recordB. theta^2, T and Clark's
 *	moments come from the records; the result is T*a + (1 - T)*b + c*Z + d, with c^2 the
 *	part of Clark's variance that the records' blend T*A + (1 - T)*B does not carry.
 *	*recordOut receives the record of the max.
 */
static inline uncertain double
uxHwSstaMaxHybrid(
	uncertain double            a,
	uncertain double            b,
	const UxHwSstaCanonical *   recordA,
	const UxHwSstaCanonical *   recordB,
	int                         sources,
	UxHwSstaCanonical *         recordOut)
{
	UxHwSstaMaxMoments      moments;
	const UxHwSstaCanonical record = uxHwSstaCanonicalMax(recordA, recordB, sources, &moments);

	*recordOut = record;

	if (moments.isDegenerate)
	{
		return (moments.tightness > 0.5) ? a : b;
	}

	{
		const double    t               = moments.tightness;
		double          blendVariance   = (t * recordA->residual) * (t * recordA->residual)
		                                  + ((1.0 - t) * recordB->residual) * ((1.0 - t) * recordB->residual);
		double residualVariance;

		for (int ii = 0; ii < sources; ii++)
		{
			blendVariance += record.sensitivity[ii] * record.sensitivity[ii];
		}

		residualVariance = moments.variance - blendVariance;

		if (residualVariance <= 0.0)
		{
			return t * a + (1.0 - t) * b + moments.meanShift;
		}

		return t * a + (1.0 - t) * b + UxHwDoubleGaussDist(0.0, sqrt(residualVariance)) + moments.meanShift;
	}
}

/*
 *	Pure canonical SSTA: the distribution of a final record, d0 + sum_i a_i X_i + r R, with
 *	sources[i] the UxHw values of the shared sources X_i and R a fresh N(0, 1).
 */
static inline uncertain double
uxHwSstaCanonicalToDistribution(const UxHwSstaCanonical * record, int sources, const uncertain double *  sourceValues)
{
	uncertain double value = record->mean;

	for (int ii = 0; ii < sources; ii++)
	{
		value += record->sensitivity[ii] * sourceValues[ii];
	}

	if (record->residual > 0.0)
	{
		value += UxHwDoubleGaussDist(0.0, record->residual);
	}

	return value;
}

/*
 *	Version 3: lognormal sources.
 *
 *	Source models (UxHwSstaSourceModel) of one element delay with mean m and standard
 *	deviation sigma, with G the shared unit source, L a fresh unit normal and rho in [0, 1]:
 *	  gaussian	d = m + sigma (rho G + sqrt(1 - rho^2) L).
 *	  lognormal	d = exp(mu + s (rho G + sqrt(1 - rho^2) L)), s^2 = ln(1 + sigma^2 / m^2),
 *			mu = ln(m) - s^2 / 2, so d keeps the mean m and the sd sigma, and rho is the
 *			correlation of ln(d) between elements. The shared source acts as the factor
 *			exp(rho s G - rho^2 s^2 / 2) on every element: multiplicative, never negative.
 *
 *	Element record (uxHwSstaCanonicalElement): the first-order canonical form keeps the mean, the
 *	variance and the covariance with G. The sensitivity is the regression coefficient Cov(d, G),
 *	which by Stein's lemma is E[dd/dG]: rho sigma (gaussian) or rho m s (lognormal, smaller than
 *	rho sigma by a factor s / sqrt(exp(s^2) - 1)). The residual carries the rest of the variance.
 *	A 50:50 rise/fall mixture (uxHwSstaCanonicalMixture) has the weighted mean, the weighted
 *	sensitivities and the mixture variance, including the spread of the two means.
 *
 *	Lognormal final step (uxHwSstaCanonicalToLognormalDistribution): sums and maxima are
 *	positively homogeneous (max(F x, F y) = F max(x, y) for F > 0), so if every element had the
 *	same s, the whole timing graph would factor exactly into D = F * D_L, with
 *	F = exp(s_G G - s_G^2 / 2) (mean 1) and D_L the delay under local variation only, independent
 *	of F. With unequal s, the step uses that factorisation as a model: s_G = a / d0 for each
 *	source (by Stein's lemma, E[D G] = s_G E[D] for D = F D_L, so the record's sensitivity a
 *	fixes s_G), and D_L ~ N(d0, sL^2) with sL^2 = (v + d0^2) exp(-sum s_G^2) - d0^2, which gives
 *	D the record's mean d0 and variance v exactly. With rho = 0 (a = 0) it is the Gaussian step.
 *	The factor alone has variance d0^2 (exp(sum s_G^2) - 1) > sum a_i^2. A first-order record can
 *	carry less than that when the residual is small (rho near 1): then sL = 0, and D keeps the
 *	record's mean and covariance with each source but has the factor's variance, not v.
 */
typedef enum
{
	kUxHwSstaSourceModelGaussian    = 0,
	kUxHwSstaSourceModelLognormal   = 1,
} UxHwSstaSourceModel;

static inline UxHwSstaCanonical
uxHwSstaCanonicalElement(double mean, double standardDeviation, double rho, UxHwSstaSourceModel model)
{
	UxHwSstaCanonical   record = uxHwSstaCanonicalConstant(mean);
	double              sensitivity;

	if ((standardDeviation <= 0.0) || (mean <= 0.0))
	{
		return record;
	}

	if (model == kUxHwSstaSourceModelLognormal)
	{
		const double logSigma = sqrt(log(1.0 + (standardDeviation * standardDeviation) / (mean * mean)));

		sensitivity = rho * mean * logSigma;
	}
	else
	{
		sensitivity = rho * standardDeviation;
	}

	record.sensitivity[0]   = sensitivity;
	record.residual         = sqrt(fmax(0.0, standardDeviation * standardDeviation - sensitivity * sensitivity));

	return record;
}

/*
 *	Record of the mixture that is a with probability weightA and b otherwise.
 */
static inline UxHwSstaCanonical
uxHwSstaCanonicalMixture(const UxHwSstaCanonical * a, const UxHwSstaCanonical *  b, double weightA, int sources)
{
	const double    weightB     = 1.0 - weightA;
	const double    meanGap     = a->mean - b->mean;
	const double    variance    = weightA * uxHwSstaCanonicalVariance(a, sources)
	                              + weightB * uxHwSstaCanonicalVariance(b, sources)
	                              + weightA * weightB * meanGap * meanGap;
	UxHwSstaCanonical record = uxHwSstaCanonicalConstant(weightA * a->mean + weightB * b->mean);

	for (int ii = 0; ii < sources; ii++)
	{
		record.sensitivity[ii] = weightA * a->sensitivity[ii] + weightB * b->sensitivity[ii];
	}

	record.residual = sqrt(fmax(0.0, variance - uxHwSstaCanonicalVariance(&record, sources)));

	return record;
}

/*
 *	The functions below do arithmetic on uncertain values with libm calls, which the compiler can
 *	track only in C++ (in C the call takes a plain double), so with the modifier on they are C++ only.
 */
 #if defined(__cplusplus) || !defined(ENABLE_UNCERTAIN_TYPE_MODIFIER)
/*
 *	Pure canonical SSTA with lognormal sources: F * D_L as above, with sourceValues[i] the UxHw
 *	values of the unit sources X_i and a fresh N(0, 1) for D_L's spread.
 */
static inline uncertain double
uxHwSstaCanonicalToLognormalDistribution(const UxHwSstaCanonical * record, int sources, const uncertain double *  sourceValues)
{
	const double        mean        = record->mean;
	const double        variance    = uxHwSstaCanonicalVariance(record, sources);
	uncertain double    exponent    = 0.0;
	double              logVariance = 0.0;

	if (mean <= 0.0)
	{
		return uxHwSstaCanonicalToDistribution(record, sources, sourceValues);
	}

	for (int ii = 0; ii < sources; ii++)
	{
		const double logSensitivity = record->sensitivity[ii] / mean;

		exponent    += logSensitivity * sourceValues[ii];
		logVariance += logSensitivity * logSensitivity;
	}

	{
		const double            localVariance   = (variance + mean * mean) * exp(-logVariance) - mean * mean;
		const uncertain double  local           = (localVariance > 0.0) ? UxHwDoubleGaussDist(mean, sqrt(localVariance)) : mean;

		if (logVariance <= 0.0)
		{
			return local;
		}

		return uxHwSstaExpUncertain(exponent - 0.5 * logVariance) * local;
	}
}
 #endif

/*
 *	Version 4: sparse canonical records.
 *
 *	The record of Version 2 folds the local variation of every element into one residual r, and a
 *	sum or a max treats the residuals of its two inputs as independent. Two arrival times that share
 *	gates share those gates' local variation, so the record loses their covariance: at a
 *	reconvergent max it overestimates theta^2, and between two outputs (two clock domains, two
 *	endpoints) it gives Cov = sum_i a_i b_i only.
 *
 *	A sparse record {mean, sensitivity[K], local} keeps the local part as sum_j l_j L_j over unit
 *	sources L_j that belong to one element each (index j), in a list sorted by index. Then
 *	Cov(A, B) = sum_i a_i b_i + sum_j l_Aj l_Bj, so sums and maxima see the sharing exactly to first
 *	order. A max is Clark's moments with that theta^2, the blend T A + (1 - T) B over every source,
 *	and the variance that the blend lacks as one new local source (index *nextLocalIndex), which
 *	every arrival time downstream of the max then shares. This is the first-order canonical form of
 *	[Visw2006] with one independent random variable per element.
 *
 *	The lists are heap arrays: uxHwSstaSparseFree() releases one, uxHwSstaSparseCopy() duplicates.
 *	Returns of 0 are success; -1 means an allocation failed.
 *
 *	Joint final step (uxHwSstaSparsePairToDistributions): two outputs as UxHw values that share the
 *	unit sources X_i and one shared local source S. With r_A^2, r_B^2 the local variances and
 *	c = sum_j l_Aj l_Bj their covariance, rho_L = c / (r_A r_B), each output's local part is
 *	r (sqrt(rho_L) S + sqrt(1 - rho_L) E), with E fresh per output: the two outputs then have the
 *	sparse records' means, variances and covariance. Lognormal sources use the factor form of
 *	Version 3 per output, with the local Gaussians D_L correlated by rho_L in the same way.
 */
typedef struct
{
	int         count;
	int         capacity;
	int *       index;
	double *    coefficient;
} UxHwSstaLocalTerms;

typedef struct
{
	double              mean;
	double              sensitivity[kUxHwSstaCanonicalMaxSources];
	UxHwSstaLocalTerms  local;
} UxHwSstaSparse;

static inline UxHwSstaSparse
uxHwSstaSparseConstant(double value)
{
	UxHwSstaSparse record;

	record.mean = value;

	for (int ii = 0; ii < kUxHwSstaCanonicalMaxSources; ii++)
	{
		record.sensitivity[ii] = 0.0;
	}

	record.local.count          = 0;
	record.local.capacity       = 0;
	record.local.index          = NULL;
	record.local.coefficient    = NULL;

	return record;
}

static inline void
uxHwSstaSparseFree(UxHwSstaSparse * record)
{
	free(record->local.index);
	free(record->local.coefficient);
	record->local.index         = NULL;
	record->local.coefficient   = NULL;
	record->local.count         = 0;
	record->local.capacity      = 0;
}

static inline int
uxHwSstaLocalReserve(UxHwSstaLocalTerms * terms, int capacity)
{
	int *       index;
	double *    coefficient;

	if (capacity <= terms->capacity)
	{
		return 0;
	}

	index = (int *) realloc(terms->index, (size_t) capacity * sizeof(int));

	if (index == NULL)
	{
		return -1;
	}
	terms->index = index;

	coefficient = (double *) realloc(terms->coefficient, (size_t) capacity * sizeof(double));

	if (coefficient == NULL)
	{
		return -1;
	}
	terms->coefficient  = coefficient;
	terms->capacity     = capacity;

	return 0;
}

/*
 *	*out = weightA * A + weightB * B, over the shared sources and the local lists. out may not
 *	alias a or b; it is overwritten (its old list is freed).
 */
static inline int
uxHwSstaSparseLinear(UxHwSstaSparse * out, double weightA, const UxHwSstaSparse *  a, double weightB, const UxHwSstaSparse *  b, int sources)
{
	int ia      = 0;
	int ib      = 0;
	int count   = 0;

	uxHwSstaSparseFree(out);
	*out = uxHwSstaSparseConstant(weightA * a->mean + weightB * b->mean);

	for (int ii = 0; ii < sources; ii++)
	{
		out->sensitivity[ii] = weightA * a->sensitivity[ii] + weightB * b->sensitivity[ii];
	}

	if (uxHwSstaLocalReserve(&out->local, a->local.count + b->local.count + 1) != 0)
	{
		return -1;
	}

	while ((ia < a->local.count) || (ib < b->local.count))
	{
		if ((ib >= b->local.count) || ((ia < a->local.count) && (a->local.index[ia] < b->local.index[ib])))
		{
			out->local.index[count]         = a->local.index[ia];
			out->local.coefficient[count]   = weightA * a->local.coefficient[ia];
			ia++;
		}
		else if ((ia >= a->local.count) || (b->local.index[ib] < a->local.index[ia]))
		{
			out->local.index[count]         = b->local.index[ib];
			out->local.coefficient[count]   = weightB * b->local.coefficient[ib];
			ib++;
		}
		else
		{
			out->local.index[count]         = a->local.index[ia];
			out->local.coefficient[count]   = weightA * a->local.coefficient[ia] + weightB * b->local.coefficient[ib];
			ia++;
			ib++;
		}
		count++;
	}
	out->local.count = count;

	return 0;
}

static inline int
uxHwSstaSparseCopy(UxHwSstaSparse * out, const UxHwSstaSparse *  a, int sources)
{
	const UxHwSstaSparse zero = uxHwSstaSparseConstant(0.0);

	return uxHwSstaSparseLinear(out, 1.0, a, 0.0, &zero, sources);
}

/*
 *	*out = A + element, where the element's record is a Version 2/3 record whose residual is the
 *	coefficient of its own local source, localIndex.
 */
static inline int
uxHwSstaSparseAddElement(UxHwSstaSparse * out, const UxHwSstaSparse *  a, const UxHwSstaCanonical *  element, int localIndex, int sources)
{
	UxHwSstaSparse  term                = uxHwSstaSparseConstant(element->mean);
	int             indexStorage        = localIndex;
	double          coefficientStorage  = element->residual;

	for (int ii = 0; ii < sources; ii++)
	{
		term.sensitivity[ii] = element->sensitivity[ii];
	}

	if (element->residual > 0.0)
	{
		term.local.count        = 1;
		term.local.index        = &indexStorage;
		term.local.coefficient  = &coefficientStorage;
	}

	return uxHwSstaSparseLinear(out, 1.0, a, 1.0, &term, sources);
}

static inline double
uxHwSstaLocalDot(const UxHwSstaLocalTerms * a, const UxHwSstaLocalTerms *  b)
{
	int     ia  = 0;
	int     ib  = 0;
	double  dot = 0.0;

	while ((ia < a->count) && (ib < b->count))
	{
		if (a->index[ia] < b->index[ib])
		{
			ia++;
		}
		else if (b->index[ib] < a->index[ia])
		{
			ib++;
		}
		else
		{
			dot += a->coefficient[ia] * b->coefficient[ib];
			ia++;
			ib++;
		}
	}

	return dot;
}

static inline double
uxHwSstaSparseVariance(const UxHwSstaSparse * record, int sources)
{
	double variance = 0.0;

	for (int ii = 0; ii < record->local.count; ii++)
	{
		variance += record->local.coefficient[ii] * record->local.coefficient[ii];
	}

	for (int ii = 0; ii < sources; ii++)
	{
		variance += record->sensitivity[ii] * record->sensitivity[ii];
	}

	return variance;
}

static inline double
uxHwSstaSparseCovariance(const UxHwSstaSparse * a, const UxHwSstaSparse *  b, int sources)
{
	double covariance = uxHwSstaLocalDot(&a->local, &b->local);

	for (int ii = 0; ii < sources; ii++)
	{
		covariance += a->sensitivity[ii] * b->sensitivity[ii];
	}

	return covariance;
}

/*
 *	The Version 2 record of a sparse record: the same mean and sensitivities, and the local part
 *	folded into one residual.
 */
static inline UxHwSstaCanonical
uxHwSstaSparseToCanonical(const UxHwSstaSparse * record, int sources)
{
	UxHwSstaCanonical   out             = uxHwSstaCanonicalConstant(record->mean);
	double              localVariance   = 0.0;

	for (int ii = 0; ii < sources; ii++)
	{
		out.sensitivity[ii] = record->sensitivity[ii];
	}

	for (int ii = 0; ii < record->local.count; ii++)
	{
		localVariance += record->local.coefficient[ii] * record->local.coefficient[ii];
	}

	out.residual = sqrt(localVariance);

	return out;
}

/*
 *	*out = the sparse record of max(A, B). out may not alias a or b.
 */
static inline int
uxHwSstaSparseMax(UxHwSstaSparse * out, const UxHwSstaSparse *  a, const UxHwSstaSparse *  b, int sources, int *  nextLocalIndex)
{
	const double                varianceA       = uxHwSstaSparseVariance(a, sources);
	const double                varianceB       = uxHwSstaSparseVariance(b, sources);
	const double                thetaSquared    = varianceA + varianceB - 2.0 * uxHwSstaSparseCovariance(a, b, sources);
	const UxHwSstaMaxMoments    moments         = uxHwSstaMaxClarkMoments(a->mean, varianceA, b->mean, varianceB, thetaSquared);

	if (moments.isDegenerate)
	{
		return uxHwSstaSparseCopy(out, (moments.tightness > 0.5) ? a : b, sources);
	}

	if (uxHwSstaSparseLinear(out, moments.tightness, a, 1.0 - moments.tightness, b, sources) != 0)
	{
		return -1;
	}
	out->mean = moments.mean;

	{
		const double excess = moments.variance - uxHwSstaSparseVariance(out, sources);

		if (excess > 0.0)
		{
			if (uxHwSstaLocalReserve(&out->local, out->local.count + 1) != 0)
			{
				return -1;
			}
			out->local.index[out->local.count]          = (*nextLocalIndex)++;
			out->local.coefficient[out->local.count]    = sqrt(excess);
			out->local.count++;
		}
	}

	return 0;
}

 #if defined(__cplusplus) || !defined(ENABLE_UNCERTAIN_TYPE_MODIFIER)
/*
 *	Two outputs A and B as UxHw values that share the sources sourceValues[i] and one shared local
 *	source, with the sparse records' means, variances and covariance (Gaussian sources), or the
 *	factor form of Version 3 per output with correlated local parts (lognormal sources).
 */
static inline void
uxHwSstaSparsePairToDistributions(
	const UxHwSstaSparse *      a,
	const UxHwSstaSparse *      b,
	int                         sources,
	int                         isLognormal,
	const uncertain double *    sourceValues,
	uncertain double *          outA,
	uncertain double *          outB)
{
	const UxHwSstaCanonical     recordA             = uxHwSstaSparseToCanonical(a, sources);
	const UxHwSstaCanonical     recordB             = uxHwSstaSparseToCanonical(b, sources);
	const double                localCovariance     = uxHwSstaLocalDot(&a->local, &b->local);
	double                      localCorrelation    = 0.0;
	uncertain double            shared;
	const UxHwSstaCanonical *   records[2]  = { &recordA, &recordB };
	uncertain double *          outputs[2]  = { outA, outB };

	if ((recordA.residual > 0.0) && (recordB.residual > 0.0))
	{
		localCorrelation    = localCovariance / (recordA.residual * recordB.residual);
		localCorrelation    = fmin(1.0, fmax(0.0, localCorrelation));
	}
	shared = UxHwDoubleGaussDist(0.0, 1.0);

	for (int kk = 0; kk < 2; kk++)
	{
		const UxHwSstaCanonical *   record      = records[kk];
		const double                mean        = record->mean;
		double                      localSpread = record->residual;
		uncertain double            exponent    = 0.0;
		double                      logVariance = 0.0;
		uncertain double            unit;
		uncertain double            value;

		if (isLognormal && (mean > 0.0))
		{
			const double variance = uxHwSstaCanonicalVariance(record, sources);

			for (int ii = 0; ii < sources; ii++)
			{
				const double logSensitivity = record->sensitivity[ii] / mean;

				exponent    += logSensitivity * sourceValues[ii];
				logVariance += logSensitivity * logSensitivity;
			}

			localSpread = sqrt(fmax(0.0, (variance + mean * mean) * exp(-logVariance) - mean * mean));
		}

		unit = sqrt(localCorrelation) * shared;

		if (localCorrelation < 1.0)
		{
			unit += UxHwDoubleGaussDist(0.0, sqrt(1.0 - localCorrelation));
		}

		if (isLognormal && (mean > 0.0))
		{
			value = (mean + localSpread * unit);

			if (logVariance > 0.0)
			{
				value = uxHwSstaExpUncertain(exponent - 0.5 * logVariance) * value;
			}
		}
		else
		{
			value = mean + localSpread * unit;

			for (int ii = 0; ii < sources; ii++)
			{
				value += record->sensitivity[ii] * sourceValues[ii];
			}
		}
		*outputs[kk] = value;
	}
}
 #endif

/*
 *	Version 5: low-voltage delay physics and leakage.
 *
 *	Every element e has a threshold voltage Vth_e = Vth0 + dVg + dVl_e: dVg is one die-wide
 *	(global) shift shared by every element, and dVl_e is the element's own local (Pelgrom)
 *	mismatch. Delay follows the alpha-power law [Sakurai1990] relative to the nominal delay:
 *	  d_e = dNom_e * F(dVg + dVl_e),	F(dV) = ((Vdd - Vth0) / (Vdd - Vth0 - dV))^alpha,
 *	so F(0) = 1 and the nominal timing is unchanged. Subthreshold leakage [Roy2003], relative to
 *	its nominal value: exp(-dV / (n vT)) per element; the total leakage L is the mean over the
 *	elements (equal leakage weight per element), so L = 1 at nominal.
 *
 *	Sources: dVg is a two-component mixture 0.5 N(-delta, sigmaG^2) + 0.5 N(+delta, sigmaG^2)
 *	(two populations, for example two lots or two wafer groups); dVl_e ~ N(0, sigmaL^2),
 *	independent per element. Every source is truncated at +-truncation standard deviations
 *	about its own mean. uxHwSstaLowVoltageCheck() refuses parameters for which the largest
 *	possible Vth reaches Vdd, so F stays finite for every value the sources can take.
 *
 *	Element records:
 *	  uxHwSstaLowVoltageLinearElement	first-order canonical form linearised at Vth0, with
 *		the global source taken as one Gaussian of the mixture's variance: mean dNom,
 *		sensitivity dNom F'(0) sqrt(sigmaG^2 + delta^2), residual dNom F'(0) sigmaL, with
 *		F'(0) = alpha / (Vdd - Vth0).
 *	  uxHwSstaLowVoltageConditionalElement	the record at a fixed global shift g: mean and
 *		local standard deviation of dNom F(g + dVl) over the local source (16-point
 *		Gauss-Hermite), no global sensitivity.
 *	uxHwSstaLowVoltageConditional() returns, at a fixed g, the moments of one element's delay
 *	factor and leakage factor over the local source, and their covariance.
 *
 *	References:
 *	  [Sakurai1990]	T. Sakurai and A. R. Newton, "Alpha-power law MOSFET model and its
 *			applications to CMOS inverter delay and other formulas," IEEE JSSC 25(2), 1990.
 *	  [Pelgrom1989]	M. J. M. Pelgrom, A. C. J. Duinmaijer and A. P. G. Welbers, "Matching
 *			properties of MOS transistors," IEEE JSSC 24(5), 1989.
 *	  [Roy2003]	K. Roy, S. Mukhopadhyay and H. Mahmoodi-Meimand, "Leakage current mechanisms
 *			and leakage reduction techniques in deep-submicrometer CMOS circuits,"
 *			Proceedings of the IEEE 91(2), 2003.
 */
typedef struct
{
	double  supplyVoltage;
	double  thresholdVoltage;
	double  alpha;
	double  sigmaGlobal;
	double  mixtureDelta;
	double  sigmaLocal;
	double  slopeFactor;
	double  thermalVoltage;
	double  truncation;
} UxHwSstaLowVoltage;

typedef struct
{
	double  delayMean;
	double  delayVariance;
	double  leakageMean;
	double  leakageVariance;
	double  covariance;
} UxHwSstaLowVoltageMoments;

typedef enum
{
	kUxHwSstaLowVoltageNodes = 16,
} UxHwSstaLowVoltageSize;

/*
 *	Probabilists' Gauss-Hermite nodes and normalised weights (16 points): E[h(Z)], Z ~ N(0, 1).
 */
static const double kUxHwSstaLowVoltageHermiteNode[kUxHwSstaLowVoltageNodes] = {
	-6.6308781983931286, -5.4722257059493433, -4.4929553025200111, -3.6008736241715482,
	-2.7602450476307014, -1.9519803457163336, -1.1638291005549648, -0.38676060450055738,
	0.38676060450055738, 1.1638291005549648,  1.9519803457163336,  2.7602450476307014,
	3.6008736241715482,  4.4929553025200111,  5.4722257059493433,  6.6308781983931286,
};
static const double kUxHwSstaLowVoltageHermiteWeight[kUxHwSstaLowVoltageNodes] = {
	1.4978147231618412e-10, 1.3094732162868248e-07, 1.530003216248732e-05,  0.00052598492657390968,
	0.0072669376011847489,  0.047284752354014047,   0.1583383727509497,     0.28656852123801202,
	0.28656852123801202,    0.1583383727509497,     0.047284752354014047,   0.0072669376011847489,
	0.00052598492657390968, 1.530003216248732e-05,  1.3094732162868248e-07, 1.4978147231618412e-10,
};

static inline UxHwSstaLowVoltage
uxHwSstaLowVoltageDefaults(void)
{
	UxHwSstaLowVoltage lv;

	lv.supplyVoltage    = 0.8;
	lv.thresholdVoltage = 0.30;
	lv.alpha            = 1.3;
	lv.sigmaGlobal      = 0.015;
	lv.mixtureDelta     = 0.0225;
	lv.sigmaLocal       = 0.020;
	lv.slopeFactor      = 1.5;
	lv.thermalVoltage   = 0.0259;
	lv.truncation       = 6.0;

	return lv;
}

/*
 *	0 if every parameter is valid and the largest possible Vth stays below Vdd; -1 otherwise.
 */
static inline int
uxHwSstaLowVoltageCheck(const UxHwSstaLowVoltage * lv)
{
	const double largest = lv->thresholdVoltage + fabs(lv->mixtureDelta)
	                       + lv->truncation * (lv->sigmaGlobal + lv->sigmaLocal);

	if (!(lv->supplyVoltage > 0.0) || !(lv->thresholdVoltage >= 0.0) || !(lv->alpha > 0.0)
	    || !(lv->sigmaGlobal >= 0.0) || !(lv->sigmaLocal >= 0.0) || !(lv->slopeFactor > 0.0)
	    || !(lv->thermalVoltage > 0.0) || !(lv->truncation > 0.0))
	{
		return -1;
	}

	return (largest < lv->supplyVoltage) ? 0 : -1;
}

/*
 *	F(dV). On UxHw, dV may be a distributional value; pow() then acts on its distribution.
 */
static inline double
uxHwSstaLowVoltageDelayFactor(const UxHwSstaLowVoltage * lv, double thresholdShift)
{
	const double overdrive = lv->supplyVoltage - lv->thresholdVoltage;

	return pow(overdrive / (overdrive - thresholdShift), lv->alpha);
}

static inline double
uxHwSstaLowVoltageLeakageFactor(const UxHwSstaLowVoltage * lv, double thresholdShift)
{
	return exp(-thresholdShift / (lv->slopeFactor * lv->thermalVoltage));
}

/*
 *	F'(0) = alpha / (Vdd - Vth0), the relative delay sensitivity per volt at Vth0.
 */
static inline double
uxHwSstaLowVoltageSlope(const UxHwSstaLowVoltage * lv)
{
	return lv->alpha / (lv->supplyVoltage - lv->thresholdVoltage);
}

static inline double
uxHwSstaLowVoltageGlobalVariance(const UxHwSstaLowVoltage * lv)
{
	return lv->sigmaGlobal * lv->sigmaGlobal + lv->mixtureDelta * lv->mixtureDelta;
}

/*
 *	The standard normal quantile, by bisection on erfc (to double precision).
 */
static inline double
uxHwSstaInverseNormal(double probability)
{
	double  low     = -40.0;
	double  high    = 40.0;

	for (int ii = 0; ii < 200; ii++)
	{
		const double middle = 0.5 * (low + high);

		if (0.5 * erfc(-middle * kUxHwSstaMaxConstantInverseSquareRootTwo) < probability)
		{
			low = middle;
		}
		else
		{
			high = middle;
		}
	}

	return 0.5 * (low + high);
}

/*
 *	2 * half points that represent the global mixture: the quantiles at (i + 0.5) / half of
 *	each component (a deterministic sample set of the mixture).
 */
static inline void
uxHwSstaLowVoltageGlobalPoints(const UxHwSstaLowVoltage * lv, double *  points, int half)
{
	for (int ii = 0; ii < half; ii++)
	{
		const double unit = uxHwSstaInverseNormal((ii + 0.5) / half);

		points[ii]          = -lv->mixtureDelta + lv->sigmaGlobal * unit;
		points[half + ii]   = lv->mixtureDelta + lv->sigmaGlobal * unit;
	}
}

/*
 *	The quantile of the global mixture at probability p, by bisection on the mixture's distribution
 *	function (to double precision). A one-input UxHwDoublePropagateFunction of a uniform value through
 *	this function is the UxHw global source; natively it is inverse-transform sampling.
 */
static inline double
uxHwSstaLowVoltageGlobalQuantile(const UxHwSstaLowVoltage * lv, double probability)
{
	const double    reach   = fabs(lv->mixtureDelta) + 40.0 * lv->sigmaGlobal + 1e-300;
	double          low     = -reach;
	double          high    = reach;
	const double    scale   = (lv->sigmaGlobal > 0.0) ? lv->sigmaGlobal : 1e-300;

	for (int ii = 0; ii < 200; ii++)
	{
		const double    middle      = 0.5 * (low + high);
		const double    cumulative  = 0.25 * erfc(-(middle + lv->mixtureDelta) / scale * kUxHwSstaMaxConstantInverseSquareRootTwo)
		                              + 0.25 * erfc(-(middle - lv->mixtureDelta) / scale * kUxHwSstaMaxConstantInverseSquareRootTwo);

		if (cumulative < probability)
		{
			low = middle;
		}
		else
		{
			high = middle;
		}
	}

	return 0.5 * (low + high);
}

/*
 *	Moments over the local source, at the fixed global shift g, of one element's delay factor
 *	F(g + dVl) and leakage factor exp(-(g + dVl) / (n vT)). Returns -1 if the overdrive is not
 *	positive at a quadrature node.
 */
static inline int
uxHwSstaLowVoltageConditional(const UxHwSstaLowVoltage * lv, double globalShift, UxHwSstaLowVoltageMoments *  moments)
{
	double  delay           = 0.0;
	double  delaySquare     = 0.0;
	double  leakage         = 0.0;
	double  leakageSquare   = 0.0;
	double  product         = 0.0;

	for (int ii = 0; ii < kUxHwSstaLowVoltageNodes; ii++)
	{
		const double    shift   = globalShift + lv->sigmaLocal * kUxHwSstaLowVoltageHermiteNode[ii];
		const double    weight  = kUxHwSstaLowVoltageHermiteWeight[ii];
		double          factor;
		double          leak;

		if (!(lv->supplyVoltage - lv->thresholdVoltage - shift > 0.0))
		{
			return -1;
		}
		factor          = uxHwSstaLowVoltageDelayFactor(lv, shift);
		leak            = uxHwSstaLowVoltageLeakageFactor(lv, shift);
		delay           += weight * factor;
		delaySquare     += weight * factor * factor;
		leakage         += weight * leak;
		leakageSquare   += weight * leak * leak;
		product         += weight * factor * leak;
	}

	moments->delayMean          = delay;
	moments->delayVariance      = fmax(0.0, delaySquare - delay * delay);
	moments->leakageMean        = leakage;
	moments->leakageVariance    = fmax(0.0, leakageSquare - leakage * leakage);
	moments->covariance         = product - delay * leakage;

	return 0;
}

static inline UxHwSstaCanonical
uxHwSstaLowVoltageLinearElement(const UxHwSstaLowVoltage * lv, double nominalDelay)
{
	UxHwSstaCanonical   record  = uxHwSstaCanonicalConstant(nominalDelay);
	const double        slope   = nominalDelay * uxHwSstaLowVoltageSlope(lv);

	record.sensitivity[0]   = slope * sqrt(uxHwSstaLowVoltageGlobalVariance(lv));
	record.residual         = slope * lv->sigmaLocal;

	return record;
}

static inline UxHwSstaCanonical
uxHwSstaLowVoltageConditionalElement(const UxHwSstaLowVoltage * lv, double nominalDelay, double globalShift)
{
	UxHwSstaCanonical           record = uxHwSstaCanonicalConstant(nominalDelay);
	UxHwSstaLowVoltageMoments   moments;

	if (uxHwSstaLowVoltageConditional(lv, globalShift, &moments) != 0)
	{
		return record;
	}
	record.mean     = nominalDelay * moments.delayMean;
	record.residual = nominalDelay * sqrt(moments.delayVariance);

	return record;
}

/*
 *	Version 6: several die-level sources and a spatially correlated within-die field.
 *
 *	Version 5 has one die-level source, the threshold shift G. Version 6 adds die-level sources
 *	(--variation multi-die) and a within-die Gaussian random field (--variation spatial). Each
 *	die source is one value per die, shared by every element; die source values below are in
 *	physical units:
 *	  0 threshold	G, the Version 5 mixture (V).
 *	  1 droop	static supply droop as a fraction of Vdd, lognormal (median droopMedian,
 *			log-sd droopLogSigma): the supply is Vdd (1 - droop) [Borkar2003].
 *	  2 temperature	the die temperature in degrees Celsius, uniform on [temperatureLow,
 *			temperatureHigh]. Mobility goes as T^-mobilityExponent [SzeNg2007] and
 *			Vth falls by thresholdTemperatureCoefficient per kelvin. At low Vdd the
 *			two effects cancel near a zero-temperature-coefficient overdrive, so the sign
 *			of the delay's temperature sensitivity depends on the other sources
 *			(temperature inversion, [Park1995], [Wolpert2012]).
 *	  3 length	die channel-length factor dL (relative), Gaussian (lengthSigma): delay
 *			scales as (1 + dL) and Vth rises by thresholdRollOff dL (short-channel roll-off,
 *			so a shorter channel is faster and leaks more) [Bowman2002].
 *	  4 ... 11	extra sources: log-factors e_j ~ N(0, extraSigma^2); element e has delay
 *			factor exp(e_k) with k = e mod (sources - 4): a stand-in for independent
 *			die-level factors of separate metal layers or device flavours (the timing
 *			models do not record which layer or flavour an element uses).
 *	The first `sources` of these are active; the rest stay at their nominal values (droop 0,
 *	temperature temperatureReference, length 0, no extra factor), so sources = 1 is Version 5.
 *
 *	Element e with nominal delay dNom, threshold shift s = G + S(x_e) + l_e (field S, local l):
 *	  Vth - Vth0 = s + thresholdRollOff dL - kT (T - Tref),	Vs = Vdd (1 - droop),
 *	  d_e = dNom (1 + dL) (Vs / Vdd) (T / Tref)^mu ((Vdd - Vth0) / (Vs - Vth))^alpha exp(e_k),
 *	with T in kelvin in the ratio [Sakurai1990]. Leakage, relative to nominal [Roy2003], with
 *	vT(T) = vT0 T / Tref:
 *	  l_e = (T / Tref)^(2 - mu) exp(-(Vth - Vth0) / (n vT) - Vth0 / (n vT) + Vth0 / (n vT0)).
 *	Droop does not change leakage here (no drain-induced barrier lowering term).
 *
 *	Spatial field (--variation spatial): S is a zero-mean Gaussian field with sd fieldSigma and
 *	the exponential correlation exp(-r / fieldLambda) (r and fieldLambda as fractions of the
 *	larger die dimension), a valid correlation function in the plane [Xiong2007], on a
 *	fieldGrid x fieldGrid grid of cells: each element takes its cell's value. The grid
 *	covariance is diagonalised (cyclic Jacobi) into principal components [Chang2003]
 *	[Chang2005]: S_c = sum_k L_ck Z_k, L_ck = sqrt(lambda_k) phi_k(c), Z_k ~ N(0, 1).
 *
 *	Records (uxHwSstaDieElementRecord): a die node fixes some die sources and keeps the others
 *	as linear sources of the record (sensitivity slots), and the first fieldComponents principal
 *	components as linear sources too.
 *	  Taylor (record A, the textbook first-order canonical form): mean dNom F at the point;
 *		sensitivities dNom dF/dx_j sd_j (free die sources, Gaussianised: sd_j is the
 *		source's sd) and dNom dF/ds L_ck (field); residual dNom |dF/ds| times the sd of the
 *		local term and of the field's unretained part.
 *	  Conditional: mean and variance of dNom F exact over the local term and the field's
 *		marginal at the element's cell (16-point Gauss-Hermite); sensitivities
 *		dNom E[dF/dx_j] sd_j and dNom E[dF/ds] L_ck (statistical linearisation); the
 *		residual carries the rest of the element's variance.
 *
 *	Die points (uxHwSstaDiePoints) for the conditional walks:
 *	  tensor:K	K probabilists' Gauss-Hermite nodes in every active source's normal
 *			coordinate (Gauss-Legendre nodes on [0, 1] in the uniform coordinate of the
 *			temperature), for each of the two mixture components: 2 K^sources points.
 *	  smolyak:L	Smolyak's construction [Smolyak1963] [Barthelmann2000] of level L over the
 *			same coordinates, with 2 i - 1 Gauss-Hermite (temperature: Gauss-Legendre) nodes
 *			for 1-D level i, for each mixture component.
 *	  qmc:N:SEED	N points of the Halton sequence [Halton1960] with a random shift modulo 1
 *			[Cranley1976] (seeded), mapped through each source's quantile function.
 *	  hybrid:K	the tensor rule over threshold and droop only; the other die sources are
 *			linear in the record.
 *	  global:K	the tensor rule over the threshold only (Version 5's conditional walks);
 *			the other die sources and the field are linear in the record.
 *	Version 7 additions: with --variation spatial, tensor:K:P and smolyak:L:P condition on G and on
 *	the first P principal components of the field (normal coordinates, Gauss-Hermite nodes); the
 *	element records stay exact over the rest of the field's marginal and linear in the other
 *	components. extra-threshold=1 makes extra source k a threshold shift (V, sd extraSigma) of the
 *	elements of group k (element index modulo m - 4), so the extra sources enter the alpha-power
 *	law and the leakage like G. Up to 16 die sources.
 *	Coordinate of each source: threshold (+-delta) + sigmaG z per component; droop
 *	droopMedian exp(droopLogSigma z); temperature low + (high - low) u, u in [0, 1] (for QMC
 *	points, low + (high - low) Phi(z) with z = Phi^-1(u), the same value); length lengthSigma z;
 *	extra extraSigma z.
 *
 *	References:
 *	  [Borkar2003]	S. Borkar et al., "Parameter variations and impact on circuits and
 *			microarchitecture," DAC 2003.
 *	  [Bowman2002]	K. A. Bowman, S. G. Duvall and J. D. Meindl, "Impact of die-to-die and
 *			within-die parameter fluctuations on the maximum clock frequency
 *			distribution for gigascale integration," IEEE JSSC 37(2), 2002.
 *	  [Park1995]	C. Park et al., "Reversal of temperature dependence of integrated circuits
 *			operating at very low voltages," IEDM 1995.
 *	  [Wolpert2012]	D. Wolpert and P. Ampadu, Managing Temperature Effects in Nanoscale
 *			Adaptive Systems, Springer, 2012.
 *	  [SzeNg2007]	S. M. Sze and K. K. Ng, Physics of Semiconductor Devices, 3rd ed., Wiley, 2007.
 *	  [Chang2003]	H. Chang and S. S. Sapatnekar, "Statistical timing analysis considering
 *			spatial correlations using a single PERT-like traversal," ICCAD 2003.
 *	  [Chang2005]	H. Chang and S. S. Sapatnekar, "Statistical timing analysis under spatial
 *			correlations," IEEE TCAD 24(9), 2005.
 *	  [Xiong2007]	J. Xiong, V. Zolotov and L. He, "Robust extraction of spatial correlation,"
 *			IEEE TCAD 26(4), 2007.
 *	  [Smolyak1963]	S. A. Smolyak, "Quadrature and interpolation formulas for tensor products
 *			of certain classes of functions," Soviet Math. Dokl. 4, 1963.
 *	  [Barthelmann2000] V. Barthelmann, E. Novak and K. Ritter, "High dimensional polynomial
 *			interpolation on sparse grids," Adv. Comput. Math. 12, 2000.
 *	  [Halton1960]	J. H. Halton, "On the efficiency of certain quasi-random sequences of points
 *			in evaluating multi-dimensional integrals," Numer. Math. 2, 1960.
 *	  [Cranley1976]	R. Cranley and T. N. L. Patterson, "Randomization of number theoretic
 *			methods for multiple integration," SIAM J. Numer. Anal. 13(6), 1976.
 */
typedef enum
{
	kUxHwSstaVariationLowVoltage    = 0,
	kUxHwSstaVariationMultiDie      = 1,
	kUxHwSstaVariationSpatial       = 2,
} UxHwSstaVariation;

typedef enum
{
	kUxHwSstaDieThreshold       = 0,
	kUxHwSstaDieDroop           = 1,
	kUxHwSstaDieTemperature     = 2,
	kUxHwSstaDieLength          = 3,
	kUxHwSstaDieFirstExtra      = 4,
	kUxHwSstaDieMaxSources      = 16,
	kUxHwSstaFieldMaxGrid       = 12,
	kUxHwSstaHermiteMaxNodes    = 15,
	kUxHwSstaDieMaxPoints       = 20000,
} UxHwSstaDieSize;

static const double kUxHwSstaDieConstantCelsiusToKelvin = 273.15;
static const double kUxHwSstaDieConstantDerivativeStep  = 1e-4;

typedef struct
{
	UxHwSstaVariation   variation;
	int                 sources;
	double              droopMedian;
	double              droopLogSigma;
	double              temperatureLow;
	double              temperatureHigh;
	double              temperatureReference;
	double              mobilityExponent;
	double              thresholdTemperatureCoefficient;
	double              lengthSigma;
	double              thresholdRollOff;
	double              extraSigma;
	int                 extraThreshold;
	double              fieldSigma;
	double              fieldLambda;
	int                 fieldGrid;
	int                 fieldComponents;
} UxHwSstaDie;

static inline UxHwSstaDie
uxHwSstaDieDefaults(void)
{
	UxHwSstaDie die;

	die.variation                       = kUxHwSstaVariationLowVoltage;
	die.sources                         = 4;
	die.droopMedian                     = 0.02;
	die.droopLogSigma                   = 0.4;
	die.temperatureLow                  = 0.0;
	die.temperatureHigh                 = 100.0;
	die.temperatureReference            = 27.0;
	die.mobilityExponent                = 1.5;
	die.thresholdTemperatureCoefficient = 0.001;
	die.lengthSigma                     = 0.03;
	die.thresholdRollOff                = 0.2;
	die.extraSigma                      = 0.03;
	die.extraThreshold                  = 0;
	die.fieldSigma                      = 0.012;
	die.fieldLambda                     = 0.2;
	die.fieldGrid                       = 8;
	die.fieldComponents                 = 0;

	return die;
}

/*
 *	The die sources active in the scenario: Version 5 and the spatial scenario have the
 *	threshold only.
 */
static inline int
uxHwSstaDieActive(const UxHwSstaDie * die)
{
	return (die->variation == kUxHwSstaVariationMultiDie) ? die->sources : 1;
}

/*
 *	Parse "key=value,key=value,..." into die; 0 on success, -1 on an unknown key or a bad value.
 */
static inline int
uxHwSstaDieParseOptions(UxHwSstaDie * die, const char *  text)
{
	static const char * keys[] = {
		"sources",                           "droop-median",          "droop-log-sigma",    "temperature-low",
		"temperature-high",                  "temperature-reference", "mobility-exponent",
		"threshold-temperature-coefficient", "length-sigma",          "threshold-roll-off",
		"extra-sigma",                       "field-sigma",           "field-lambda",       "field-grid",
		"field-components",                  "extra-threshold",
	};
	double *            targets[] = {
		NULL,                                  &die->droopMedian,          &die->droopLogSigma,
		&die->temperatureLow,
		&die->temperatureHigh,                 &die->temperatureReference, &die->mobilityExponent,
		&die->thresholdTemperatureCoefficient, &die->lengthSigma,          &die->thresholdRollOff,
		&die->extraSigma,                      &die->fieldSigma,           &die->fieldLambda,
		NULL,
		NULL,                                  NULL,
	};
	const int           keyCount    = (int) (sizeof(keys) / sizeof(keys[0]));
	const char *        cursor      = text;

	while ((cursor != NULL) && (*cursor != '\0'))
	{
		const char *    equals  = cursor;
		char *          end     = NULL;
		double          value;
		int             found = -1;

		while ((*equals != '\0') && (*equals != '='))
		{
			equals++;
		}

		if (*equals != '=')
		{
			return -1;
		}

		for (int ii = 0; ii < keyCount; ii++)
		{
			const size_t    length  = (size_t) (equals - cursor);
			size_t          jj      = 0;

			while ((jj < length) && (keys[ii][jj] != '\0') && (keys[ii][jj] == cursor[jj]))
			{
				jj++;
			}

			if ((jj == length) && (keys[ii][jj] == '\0'))
			{
				found = ii;
				break;
			}
		}

		if (found < 0)
		{
			return -1;
		}
		value = strtod(equals + 1, &end);

		if ((end == equals + 1) || !isfinite(value) || ((*end != ',') && (*end != '\0')))
		{
			return -1;
		}

		if (found == 0)
		{
			die->sources = (int) value;
		}
		else if (found == 13)
		{
			die->fieldGrid = (int) value;
		}
		else if (found == 14)
		{
			die->fieldComponents = (int) value;
		}
		else if (found == 15)
		{
			die->extraThreshold = (value != 0.0);
		}
		else
		{
			*targets[found] = value;
		}
		cursor = (*end == ',') ? end + 1 : end;
	}

	return 0;
}

static inline int
uxHwSstaDieCheck(const UxHwSstaDie * die)
{
	if ((die->sources < 1) || (die->sources > kUxHwSstaDieMaxSources) || !(die->droopMedian >= 0.0)
	    || !(die->droopMedian < 0.5) || !(die->droopLogSigma >= 0.0)
	    || !(die->temperatureHigh >= die->temperatureLow) || !(die->temperatureLow > -kUxHwSstaDieConstantCelsiusToKelvin)
	    || !(die->lengthSigma >= 0.0) || !(die->extraSigma >= 0.0) || !(die->fieldSigma >= 0.0)
	    || !(die->fieldLambda > 0.0) || (die->fieldGrid < 1) || (die->fieldGrid > kUxHwSstaFieldMaxGrid)
	    || (die->fieldComponents < 0) || (die->fieldComponents > die->fieldGrid * die->fieldGrid))
	{
		return -1;
	}

	return 0;
}

static inline double
uxHwSstaNormalCdf(double x)
{
	return 0.5 * erfc(-x * kUxHwSstaMaxConstantInverseSquareRootTwo);
}

/*
 *	The nominal value of a die source (inactive sources keep it): threshold 0, droop 0,
 *	temperature temperatureReference, length 0, extra 0.
 */
static inline double
uxHwSstaDieNominal(const UxHwSstaDie * die, int index)
{
	return (index == kUxHwSstaDieTemperature) ? die->temperatureReference : 0.0;
}

/*
 *	Mean and sd of an active die source (the threshold mixture Gaussianised).
 */
static inline void
uxHwSstaDieMoments(const UxHwSstaLowVoltage * lv, const UxHwSstaDie *  die, int index, double *  mean, double *  sd)
{
	if (index == kUxHwSstaDieThreshold)
	{
		*mean   = 0.0;
		*sd     = sqrt(uxHwSstaLowVoltageGlobalVariance(lv));
	}
	else if (index == kUxHwSstaDieDroop)
	{
		const double s2 = die->droopLogSigma * die->droopLogSigma;

		*mean   = die->droopMedian * exp(0.5 * s2);
		*sd     = *mean * sqrt(exp(s2) - 1.0);
	}
	else if (index == kUxHwSstaDieTemperature)
	{
		*mean   = 0.5 * (die->temperatureLow + die->temperatureHigh);
		*sd     = (die->temperatureHigh - die->temperatureLow) / sqrt(12.0);
	}
	else if (index == kUxHwSstaDieLength)
	{
		*mean   = 0.0;
		*sd     = die->lengthSigma;
	}
	else
	{
		*mean   = 0.0;
		*sd     = die->extraSigma;
	}
}

/*
 *	The value of die source `index` at normal coordinate z (component: 0 or 1, the mixture
 *	component of the threshold).
 */
static inline double
uxHwSstaDieValue(const UxHwSstaLowVoltage * lv, const UxHwSstaDie *  die, int index, double z, int component)
{
	if (index == kUxHwSstaDieThreshold)
	{
		return ((component == 0) ? -lv->mixtureDelta : lv->mixtureDelta) + lv->sigmaGlobal * z;
	}

	if (index == kUxHwSstaDieDroop)
	{
		return die->droopMedian * exp(die->droopLogSigma * z);
	}

	if (index == kUxHwSstaDieTemperature)
	{
		return die->temperatureLow + (die->temperatureHigh - die->temperatureLow) * uxHwSstaNormalCdf(z);
	}

	if (index == kUxHwSstaDieLength)
	{
		return die->lengthSigma * z;
	}

	return die->extraSigma * z;
}

/*
 *	The threshold shift of the die sources other than G: roll-off and temperature (V).
 *	value[] may hold UxHw values.
 */
static inline double
uxHwSstaDieThresholdOffset(const UxHwSstaDie * die, const double *  value, int active)
{
	double offset = 0.0;

	if (active > kUxHwSstaDieLength)
	{
		offset += die->thresholdRollOff * value[kUxHwSstaDieLength];
	}

	if (active > kUxHwSstaDieTemperature)
	{
		offset -= die->thresholdTemperatureCoefficient * (value[kUxHwSstaDieTemperature] - die->temperatureReference);
	}

	return offset;
}

/*
 *	Version 7 (extra-threshold=1): extra source k is a threshold shift (V) of the elements of group k,
 *	not a delay factor. The shift of element group `group`, 0 in the other cases.
 */
static inline double
uxHwSstaDieGroupShift(const UxHwSstaDie * die, const double *  value, int active, int group)
{
	if (!die->extraThreshold || (active <= kUxHwSstaDieFirstExtra) || (group < 0))
	{
		return 0.0;
	}

	return value[kUxHwSstaDieFirstExtra + group % (active - kUxHwSstaDieFirstExtra)];
}

/*
 *	Delay factor of an element: shift = G + S + l is its threshold shift from the threshold
 *	source, the field and its local term (UxHw values allowed); value[] holds the die sources.
 *	With active = 1 this is uxHwSstaLowVoltageDelayFactor(lv, shift).
 */
static inline double
uxHwSstaDieDelayFactor(const UxHwSstaLowVoltage * lv, const UxHwSstaDie *  die, const double *  value, int active, int group, double shift)
{
	const double    overdrive = lv->supplyVoltage - lv->thresholdVoltage;
	double          factor;

	if (active <= kUxHwSstaDieDroop)
	{
		return pow(overdrive / (overdrive - shift), lv->alpha);
	}

	{
		const double    supplyRatio = 1.0 - value[kUxHwSstaDieDroop];
		const double    supply      = lv->supplyVoltage * supplyRatio;
		const double    threshold   = shift + uxHwSstaDieThresholdOffset(die, value, active) + uxHwSstaDieGroupShift(die, value, active, group);

		factor = supplyRatio * pow(overdrive / (supply - lv->thresholdVoltage - threshold), lv->alpha);
	}

	if (active > kUxHwSstaDieTemperature)
	{
		const double ratio = (value[kUxHwSstaDieTemperature] + kUxHwSstaDieConstantCelsiusToKelvin)
		                     / (die->temperatureReference + kUxHwSstaDieConstantCelsiusToKelvin);

		factor = factor * pow(ratio, die->mobilityExponent);
	}

	if (active > kUxHwSstaDieLength)
	{
		factor = factor * (1.0 + value[kUxHwSstaDieLength]);
	}

	if ((active > kUxHwSstaDieFirstExtra) && (group >= 0) && !die->extraThreshold)
	{
		factor = factor * exp(value[kUxHwSstaDieFirstExtra + group % (active - kUxHwSstaDieFirstExtra)]);
	}

	return factor;
}

/*
 *	dF/ds of uxHwSstaDieDelayFactor (plain doubles): alpha F / (Vs - Vth0 - threshold).
 */
static inline double
uxHwSstaDieDelaySlope(const UxHwSstaLowVoltage * lv, const UxHwSstaDie *  die, const double *  value, int active, int group, double shift)
{
	const double    supply      = (active > kUxHwSstaDieDroop) ? lv->supplyVoltage * (1.0 - value[kUxHwSstaDieDroop]) : lv->supplyVoltage;
	const double    threshold   = shift + ((active > kUxHwSstaDieDroop) ? uxHwSstaDieThresholdOffset(die, value, active) + uxHwSstaDieGroupShift(
											   die, value,
											   active, group
	                                       ) : 0.0);

	return lv->alpha * uxHwSstaDieDelayFactor(lv, die, value, active, group, shift) / (supply - lv->thresholdVoltage - threshold);
}

/*
 *	Leakage factor of an element (relative to nominal); with active <= 2 this is
 *	uxHwSstaLowVoltageLeakageFactor(lv, shift).
 */
static inline double
uxHwSstaDieLeakageFactor(const UxHwSstaLowVoltage * lv, const UxHwSstaDie *  die, const double *  value, int active, double shift)
{
	if (active <= kUxHwSstaDieTemperature)
	{
		return exp(-shift / (lv->slopeFactor * lv->thermalVoltage));
	}

	{
		const double ratio = (value[kUxHwSstaDieTemperature] + kUxHwSstaDieConstantCelsiusToKelvin)
		                     / (die->temperatureReference + kUxHwSstaDieConstantCelsiusToKelvin);
		const double    thermal     = lv->slopeFactor * lv->thermalVoltage * ratio;
		const double    threshold   = shift + uxHwSstaDieThresholdOffset(die, value, active);

		return pow(ratio, 2.0 - die->mobilityExponent)
		       * exp(-(threshold + lv->thresholdVoltage) / thermal + lv->thresholdVoltage / (lv->slopeFactor * lv->thermalVoltage));
	}
}

/*
 *	The local leakage scale at the die sources: n vT(T) (V).
 */
static inline double
uxHwSstaDieLeakageScale(const UxHwSstaLowVoltage * lv, const UxHwSstaDie *  die, const double *  value, int active)
{
	if (active <= kUxHwSstaDieTemperature)
	{
		return lv->slopeFactor * lv->thermalVoltage;
	}

	return lv->slopeFactor * lv->thermalVoltage * (value[kUxHwSstaDieTemperature] + kUxHwSstaDieConstantCelsiusToKelvin)
	       / (die->temperatureReference + kUxHwSstaDieConstantCelsiusToKelvin);
}

 #if defined(__cplusplus) || !defined(ENABLE_UNCERTAIN_TYPE_MODIFIER)
/*
 *	Uncertain-typed versions of the low-voltage physics above, for the values that carry a
 *	distribution (UxHw values of the die sources and the shifts). The plain versions above serve the
 *	record walks, which run on plain doubles.
 */
/*
 *	pow() of an uncertain base is ambiguous in C++ (the overload set has no exact match), but an
 *	uncertain exponent selects the right one.
 */
static inline uncertain double
uxHwSstaPowUncertain(uncertain double base, double exponent)
{
	const uncertain double exponentValue = exponent;

	return uxHwSstaPowBothUncertain(base, exponentValue);
}

static inline uncertain double
uxHwSstaLowVoltageDelayFactorUncertain(const UxHwSstaLowVoltage * lv, uncertain double thresholdShift)
{
	const double overdrive = lv->supplyVoltage - lv->thresholdVoltage;

	return uxHwSstaPowUncertain(overdrive / (overdrive - thresholdShift), lv->alpha);
}

static inline uncertain double
uxHwSstaLowVoltageLeakageFactorUncertain(const UxHwSstaLowVoltage * lv, uncertain double thresholdShift)
{
	return uxHwSstaExpUncertain(-thresholdShift / (lv->slopeFactor * lv->thermalVoltage));
}

static inline uncertain double
uxHwSstaDieThresholdOffsetUncertain(const UxHwSstaDie * die, const uncertain double *  value, int active)
{
	uncertain double offset = 0.0;

	if (active > kUxHwSstaDieLength)
	{
		offset += die->thresholdRollOff * value[kUxHwSstaDieLength];
	}

	if (active > kUxHwSstaDieTemperature)
	{
		offset -= die->thresholdTemperatureCoefficient * (value[kUxHwSstaDieTemperature] - die->temperatureReference);
	}

	return offset;
}

static inline uncertain double
uxHwSstaDieGroupShiftUncertain(const UxHwSstaDie * die, const uncertain double *  value, int active, int group)
{
	if (!die->extraThreshold || (active <= kUxHwSstaDieFirstExtra) || (group < 0))
	{
		return 0.0;
	}

	return value[kUxHwSstaDieFirstExtra + group % (active - kUxHwSstaDieFirstExtra)];
}

static inline uncertain double
uxHwSstaDieDelayFactorUncertain(
	const UxHwSstaLowVoltage *  lv,
	const UxHwSstaDie *         die,
	const uncertain double *    value,
	int                         active,
	int                         group,
	uncertain double            shift)
{
	const double        overdrive = lv->supplyVoltage - lv->thresholdVoltage;
	uncertain double    factor;

	if (active <= kUxHwSstaDieDroop)
	{
		return uxHwSstaPowUncertain(overdrive / (overdrive - shift), lv->alpha);
	}

	{
		const uncertain double  supplyRatio = 1.0 - value[kUxHwSstaDieDroop];
		const uncertain double  supply      = lv->supplyVoltage * supplyRatio;
		const uncertain double  threshold   = shift + uxHwSstaDieThresholdOffsetUncertain(die, value, active) + uxHwSstaDieGroupShiftUncertain(
			die, value,
			active, group
		);

		factor = supplyRatio * uxHwSstaPowUncertain(overdrive / (supply - lv->thresholdVoltage - threshold), lv->alpha);
	}

	if (active > kUxHwSstaDieTemperature)
	{
		const uncertain double ratio = (value[kUxHwSstaDieTemperature] + kUxHwSstaDieConstantCelsiusToKelvin)
		                               / (die->temperatureReference + kUxHwSstaDieConstantCelsiusToKelvin);

		factor = factor * uxHwSstaPowUncertain(ratio, die->mobilityExponent);
	}

	if (active > kUxHwSstaDieLength)
	{
		factor = factor * (1.0 + value[kUxHwSstaDieLength]);
	}

	if ((active > kUxHwSstaDieFirstExtra) && (group >= 0) && !die->extraThreshold)
	{
		factor = factor * uxHwSstaExpUncertain(value[kUxHwSstaDieFirstExtra + group % (active - kUxHwSstaDieFirstExtra)]);
	}

	return factor;
}

static inline uncertain double
uxHwSstaDieLeakageFactorUncertain(const UxHwSstaLowVoltage * lv, const UxHwSstaDie *  die, const uncertain double *  value, int active, uncertain double shift)
{
	if (active <= kUxHwSstaDieTemperature)
	{
		return uxHwSstaExpUncertain(-shift / (lv->slopeFactor * lv->thermalVoltage));
	}

	{
		const uncertain double ratio = (value[kUxHwSstaDieTemperature] + kUxHwSstaDieConstantCelsiusToKelvin)
		                               / (die->temperatureReference + kUxHwSstaDieConstantCelsiusToKelvin);
		const uncertain double  thermal     = lv->slopeFactor * lv->thermalVoltage * ratio;
		const uncertain double  threshold   = shift + uxHwSstaDieThresholdOffsetUncertain(die, value, active);

		return uxHwSstaPowUncertain(ratio, 2.0 - die->mobilityExponent)
		       * uxHwSstaExpUncertain(-(threshold + lv->thresholdVoltage) / thermal + lv->thresholdVoltage / (lv->slopeFactor * lv->thermalVoltage));
	}
}

static inline uncertain double
uxHwSstaDieLeakageScaleUncertain(const UxHwSstaLowVoltage * lv, const UxHwSstaDie *  die, const uncertain double *  value, int active)
{
	if (active <= kUxHwSstaDieTemperature)
	{
		return lv->slopeFactor * lv->thermalVoltage;
	}

	return lv->slopeFactor * lv->thermalVoltage * (value[kUxHwSstaDieTemperature] + kUxHwSstaDieConstantCelsiusToKelvin)
	       / (die->temperatureReference + kUxHwSstaDieConstantCelsiusToKelvin);
}
 #endif

/*
 *	The spatial field on a grid x grid grid of cells over a width x height die (fractions of the
 *	larger dimension).
 */
typedef struct
{
	int         grid;
	int         cells;
	int         components;
	double      width;
	double      height;
	double *    eigenvalue;
	double *    loading;
} UxHwSstaField;

static inline void
uxHwSstaFieldFree(UxHwSstaField * field)
{
	free(field->eigenvalue);
	free(field->loading);
	field->eigenvalue   = NULL;
	field->loading      = NULL;
	field->cells        = 0;
	field->components   = 0;
}

/*
 *	Eigen-decomposition of the symmetric n x n matrix a (overwritten) by cyclic Jacobi
 *	rotations: eigenvalues in value[], eigenvectors in the columns of vector (row-major).
 */
static inline void
uxHwSstaJacobi(double * a, int n, double *  value, double *  vector)
{
	for (int ii = 0; ii < n; ii++)
	{
		for (int jj = 0; jj < n; jj++)
		{
			vector[ii * n + jj] = (ii == jj) ? 1.0 : 0.0;
		}
	}

	for (int sweep = 0; sweep < 100; sweep++)
	{
		double  offDiagonal = 0.0;
		double  diagonal    = 0.0;

		for (int ii = 0; ii < n; ii++)
		{
			diagonal += a[ii * n + ii] * a[ii * n + ii];

			for (int jj = ii + 1; jj < n; jj++)
			{
				offDiagonal += a[ii * n + jj] * a[ii * n + jj];
			}
		}

		if (offDiagonal <= 1e-30 * diagonal)
		{
			break;
		}

		for (int p = 0; p < n - 1; p++)
		{
			for (int q = p + 1; q < n; q++)
			{
				const double    apq = a[p * n + q];
				double          theta;
				double          t;
				double          c;
				double          s;

				if (fabs(apq) < 1e-300)
				{
					continue;
				}
				theta   = (a[q * n + q] - a[p * n + p]) / (2.0 * apq);
				t       = ((theta >= 0.0) ? 1.0 : -1.0) / (fabs(theta) + sqrt(theta * theta + 1.0));
				c       = 1.0 / sqrt(t * t + 1.0);
				s       = t * c;

				for (int k = 0; k < n; k++)
				{
					const double    akp = a[k * n + p];
					const double    akq = a[k * n + q];

					a[k * n + p]    = c * akp - s * akq;
					a[k * n + q]    = s * akp + c * akq;
				}

				for (int k = 0; k < n; k++)
				{
					const double    apk = a[p * n + k];
					const double    aqk = a[q * n + k];

					a[p * n + k]    = c * apk - s * aqk;
					a[q * n + k]    = s * apk + c * aqk;
				}

				for (int k = 0; k < n; k++)
				{
					const double    vkp = vector[k * n + p];
					const double    vkq = vector[k * n + q];

					vector[k * n + p]   = c * vkp - s * vkq;
					vector[k * n + q]   = s * vkp + c * vkq;
				}
			}
		}
	}

	for (int ii = 0; ii < n; ii++)
	{
		value[ii] = a[ii * n + ii];
	}
}

/*
 *	Build the field: covariance sigma^2 exp(-r / lambda) between cell centres, its principal
 *	components in decreasing order of eigenvalue, and the loadings L_ck = sqrt(lambda_k) phi_k(c).
 *	components = 0 keeps all. Returns 0, or -1 if out of memory.
 */
static inline int
uxHwSstaFieldBuild(UxHwSstaField * field, int grid, double width, double height, double sigma, double lambda, int components)
{
	const int   cells       = grid * grid;
	double *    covariance  = (double *) malloc((size_t) cells * cells * sizeof(double));
	double *    vector      = (double *) malloc((size_t) cells * cells * sizeof(double));
	double *    value       = (double *) malloc((size_t) cells * sizeof(double));
	int *       order       = (int *) malloc((size_t) cells * sizeof(int));

	field->grid         = grid;
	field->cells        = cells;
	field->width        = width;
	field->height       = height;
	field->eigenvalue   = (double *) malloc((size_t) cells * sizeof(double));
	field->loading      = (double *) malloc((size_t) cells * cells * sizeof(double));

	if ((covariance == NULL) || (vector == NULL) || (value == NULL) || (order == NULL) || (field->eigenvalue == NULL) || (field->loading == NULL))
	{
		free(covariance);
		free(vector);
		free(value);
		free(order);
		uxHwSstaFieldFree(field);

		return -1;
	}

	for (int a = 0; a < cells; a++)
	{
		const double    xa  = ((a % grid) + 0.5) * width / grid;
		const double    ya  = ((a / grid) + 0.5) * height / grid;

		for (int b = 0; b < cells; b++)
		{
			const double    xb          = ((b % grid) + 0.5) * width / grid;
			const double    yb          = ((b / grid) + 0.5) * height / grid;
			const double    distance    = sqrt((xa - xb) * (xa - xb) + (ya - yb) * (ya - yb));

			covariance[a * cells + b] = sigma * sigma * exp(-distance / lambda);
		}
	}

	uxHwSstaJacobi(covariance, cells, value, vector);

	for (int ii = 0; ii < cells; ii++)
	{
		order[ii] = ii;
	}

	for (int ii = 1; ii < cells; ii++)
	{
		const int   key = order[ii];
		int         jj  = ii - 1;

		while ((jj >= 0) && (value[order[jj]] < value[key]))
		{
			order[jj + 1] = order[jj];
			jj--;
		}
		order[jj + 1] = key;
	}

	for (int k = 0; k < cells; k++)
	{
		const double    eigenvalue  = fmax(0.0, value[order[k]]);
		double          sign        = 0.0;

		/*
		 *	Sign convention: the largest-magnitude entry of each eigenvector is positive.
		 */
		{
			double largest = 0.0;

			for (int c = 0; c < cells; c++)
			{
				if (fabs(vector[c * cells + order[k]]) > largest)
				{
					largest = fabs(vector[c * cells + order[k]]);
					sign    = (vector[c * cells + order[k]] >= 0.0) ? 1.0 : -1.0;
				}
			}
		}
		field->eigenvalue[k] = eigenvalue;

		for (int c = 0; c < cells; c++)
		{
			field->loading[c * cells + k] = sign * sqrt(eigenvalue) * vector[c * cells + order[k]];
		}
	}

	field->components = ((components > 0) && (components < cells)) ? components : cells;

	free(covariance);
	free(vector);
	free(value);
	free(order);

	return 0;
}

/*
 *	The cell of a point (x, y) in fractions of the larger die dimension.
 */
static inline int
uxHwSstaFieldCell(const UxHwSstaField * field, double x, double y)
{
	int column  = (int) floor(x / field->width * field->grid);
	int row     = (int) floor(y / field->height * field->grid);

	column  = (column < 0) ? 0 : ((column >= field->grid) ? field->grid - 1 : column);
	row     = (row < 0) ? 0 : ((row >= field->grid) ? field->grid - 1 : row);

	return row * field->grid + column;
}

/*
 *	The variance of cell c carried by the first `components` principal components.
 */
static inline double
uxHwSstaFieldRetainedVariance(const UxHwSstaField * field, int cell, int components)
{
	double variance = 0.0;

	for (int k = 0; k < components; k++)
	{
		variance += field->loading[cell * field->cells + k] * field->loading[cell * field->cells + k];
	}

	return variance;
}

/*
 *	A die node of the record walks: the die source values (fixed sources; the linearisation
 *	point of free ones), the sensitivity slot of each free source (-1 if fixed), and the field
 *	components that are linear sources (slots fieldSlot ... fieldSlot + fieldComponents - 1).
 */
typedef struct
{
	double  value[kUxHwSstaDieMaxSources];
	int     slot[kUxHwSstaDieMaxSources];
	int     fieldSlot;
	int     fieldComponents;
	int     isTaylor;
	int     fieldFixed;
	double  fieldUnit[kUxHwSstaFieldMaxGrid * kUxHwSstaFieldMaxGrid];
} UxHwSstaDieNode;

/*
 *	dF/dx_j of a die source by a central difference (step kUxHwSstaDieConstantDerivativeStep
 *	times the source's sd), at shift s; the threshold source analytically.
 */
static inline double
uxHwSstaDieDelayDerivative(
	const UxHwSstaLowVoltage *  lv,
	const UxHwSstaDie *         die,
	const UxHwSstaDieNode *     node,
	int                         active,
	int                         group,
	double                      shift,
	int                         index,
	double                      sd)
{
	double  value[kUxHwSstaDieMaxSources];
	double  step = kUxHwSstaDieConstantDerivativeStep * sd;
	double  high;
	double  low;

	if (index == kUxHwSstaDieThreshold)
	{
		return uxHwSstaDieDelaySlope(lv, die, node->value, active, group, shift);
	}

	if (!(step > 0.0))
	{
		return 0.0;
	}

	for (int ii = 0; ii < kUxHwSstaDieMaxSources; ii++)
	{
		value[ii] = node->value[ii];
	}

	value[index]    = node->value[index] + step;
	high            = uxHwSstaDieDelayFactor(lv, die, value, active, group, shift);
	value[index]    = node->value[index] - step;
	low             = uxHwSstaDieDelayFactor(lv, die, value, active, group, shift);

	return (high - low) / (2.0 * step);
}

/*
 *	Total Gauss-Hermite weight dropped by uxHwSstaDieElementRecord() because the overdrive was not
 *	positive (Version 7.1). The caller resets it per die node and prints it.
 */
static double gUxHwSstaDieDroppedWeight = 0.0;

/*
 *	The element record at a die node. loadingRow is the element's cell row of the field loadings
 *	(NULL without a field); fieldVariance the field's full variance at the cell (0 without one).
 */
static inline UxHwSstaCanonical
uxHwSstaDieElementRecord(
	const UxHwSstaLowVoltage *  lv,
	const UxHwSstaDie *         die,
	const UxHwSstaDieNode *     node,
	const double *              loadingRow,
	double                      fieldVariance,
	int                         group,
	double                      nominalDelay)
{
	UxHwSstaCanonical   record      = uxHwSstaCanonicalConstant(nominalDelay);
	const int           active      = uxHwSstaDieActive(die);
	double              retained    = 0.0;
	double              sourceSd[kUxHwSstaDieMaxSources];

	if (nominalDelay <= 0.0)
	{
		return record;
	}
	double          fixedShift  = 0.0;
	const double *  linearRow   = loadingRow;

	/*
	 *	Version 7: the first fieldFixed components are fixed at the node (fieldUnit); the linear ones
	 *	follow them, and the rest of the field's variance stays in the marginal.
	 */
	if ((loadingRow != NULL) && (node->fieldFixed > 0))
	{
		for (int k = 0; k < node->fieldFixed; k++)
		{
			fixedShift      += loadingRow[k] * node->fieldUnit[k];
			fieldVariance   -= loadingRow[k] * loadingRow[k];
		}

		fieldVariance   = fmax(0.0, fieldVariance);
		linearRow       = loadingRow + node->fieldFixed;
	}

	for (int k = 0; (linearRow != NULL) && (k < node->fieldComponents); k++)
	{
		retained += linearRow[k] * linearRow[k];
	}

	for (int jj = 0; jj < active; jj++)
	{
		double mean;

		uxHwSstaDieMoments(lv, die, jj, &mean, &sourceSd[jj]);
	}

	if (node->isTaylor)
	{
		const double    slope       = uxHwSstaDieDelaySlope(lv, die, node->value, active, group, node->value[kUxHwSstaDieThreshold] + fixedShift);
		const double    unretained  = fmax(0.0, lv->sigmaLocal * lv->sigmaLocal + fieldVariance - retained);

		record.mean = nominalDelay * uxHwSstaDieDelayFactor(lv, die, node->value, active, group, node->value[kUxHwSstaDieThreshold] + fixedShift);

		for (int jj = 0; jj < active; jj++)
		{
			if (node->slot[jj] >= 0)
			{
				record.sensitivity[node->slot[jj]] = nominalDelay * sourceSd[jj]
				                                     * uxHwSstaDieDelayDerivative(
					lv, die, node, active, group, node->value[kUxHwSstaDieThreshold] + fixedShift,
					jj, sourceSd[jj]
				                                     );
			}
		}

		for (int k = 0; (linearRow != NULL) && (k < node->fieldComponents); k++)
		{
			record.sensitivity[node->fieldSlot + k] = nominalDelay * slope * linearRow[k];
		}

		record.residual = nominalDelay * fabs(slope) * sqrt(unretained);

		return record;
	}

	{
		const double    spread  = sqrt(lv->sigmaLocal * lv->sigmaLocal + fieldVariance);
		double          mean    = 0.0;
		double          square  = 0.0;
		double          slope   = 0.0;
		double          derivative[kUxHwSstaDieMaxSources] = { 0.0 };

		double kept = 0.0;

		/*
		 *	Version 7.1: a quadrature node at which the element's overdrive is not positive (Vth at or
		 *	above the supply) has no finite delay. It is dropped and the other weights renormalised,
		 *	which conditions on the element switching; the dropped weight is counted in
		 *	gUxHwSstaDieDroppedWeight.
		 */
		for (int ii = 0; ii < kUxHwSstaLowVoltageNodes; ii++)
		{
			const double    shift       = node->value[kUxHwSstaDieThreshold] + fixedShift + spread * kUxHwSstaLowVoltageHermiteNode[ii];
			const double    weight      = kUxHwSstaLowVoltageHermiteWeight[ii];
			const double    factor      = uxHwSstaDieDelayFactor(lv, die, node->value, active, group, shift);
			double          nodeSlope   = 0.0;
			double          nodeDerivative[kUxHwSstaDieMaxSources] = { 0.0 };
			int             finite = isfinite(factor) && (factor > 0.0);

			if ((linearRow != NULL) && (node->fieldComponents > 0))
			{
				nodeSlope   = uxHwSstaDieDelaySlope(lv, die, node->value, active, group, shift);
				finite      = finite && isfinite(nodeSlope);
			}

			for (int jj = 0; jj < active; jj++)
			{
				if (node->slot[jj] >= 0)
				{
					nodeDerivative[jj]  = uxHwSstaDieDelayDerivative(lv, die, node, active, group, shift, jj, sourceSd[jj]);
					finite              = finite && isfinite(nodeDerivative[jj]);
				}
			}

			if (!finite)
			{
				gUxHwSstaDieDroppedWeight += weight;
				continue;
			}
			kept    += weight;
			mean    += weight * factor;
			square  += weight * factor * factor;
			slope   += weight * nodeSlope;

			for (int jj = 0; jj < active; jj++)
			{
				derivative[jj] += weight * nodeDerivative[jj];
			}
		}

		if (!(kept > 0.0))
		{
			kept = NAN;
		}
		mean    /= kept;
		square  /= kept;
		slope   /= kept;

		for (int jj = 0; jj < active; jj++)
		{
			derivative[jj] /= kept;
		}

		record.mean = nominalDelay * mean;

		for (int jj = 0; jj < active; jj++)
		{
			if (node->slot[jj] >= 0)
			{
				record.sensitivity[node->slot[jj]] = nominalDelay * derivative[jj] * sourceSd[jj];
			}
		}

		for (int k = 0; (linearRow != NULL) && (k < node->fieldComponents); k++)
		{
			record.sensitivity[node->fieldSlot + k] = nominalDelay * slope * linearRow[k];
		}

		record.residual = nominalDelay * sqrt(fmax(0.0, square - mean * mean - slope * slope * retained));
	}

	return record;
}

/*
 *	Probabilists' Gauss-Hermite nodes (n <= kUxHwSstaHermiteMaxNodes), ascending, by Newton's
 *	method on the physicists' Hermite polynomials (scaled by sqrt(2)).
 */
static inline void
uxHwSstaHermiteNodes(int n, double *  node)
{
	const double    pim4    = 0.7511255444649425;
	double          z       = 0.0;

	for (int ii = 0; ii < (n + 1) / 2; ii++)
	{
		double derivative = 1.0;

		if (ii == 0)
		{
			z = sqrt(2.0 * n + 1.0) - 1.85575 * pow(2.0 * n + 1.0, -0.16667);
		}
		else if (ii == 1)
		{
			z = z - 1.14 * pow((double) n, 0.426) / z;
		}
		else if (ii == 2)
		{
			z = 1.86 * z - 0.86 * node[0];
		}
		else if (ii == 3)
		{
			z = 1.91 * z - 0.91 * node[1];
		}
		else
		{
			z = 2.0 * z - node[ii - 2];
		}

		for (int iteration = 0; iteration < 100; iteration++)
		{
			double  p1  = pim4;
			double  p2  = 0.0;
			double  previous;

			for (int jj = 1; jj <= n; jj++)
			{
				const double p3 = p2;

				p2  = p1;
				p1  = z * sqrt(2.0 / jj) * p2 - sqrt((double) (jj - 1) / jj) * p3;
			}

			derivative  = sqrt(2.0 * n) * p2;
			previous    = z;
			z           = previous - p1 / derivative;

			if (fabs(z - previous) <= 1e-15)
			{
				break;
			}
		}

		node[ii]            = z;
		node[n - 1 - ii]    = -z;
	}

	for (int ii = 0; ii < n; ii++)
	{
		node[ii] = node[ii] * sqrt(2.0);
	}

	for (int ii = 0; ii < n / 2; ii++)
	{
		const double swap = node[ii];

		node[ii]            = node[n - 1 - ii];
		node[n - 1 - ii]    = swap;
	}

	if (n % 2 == 1)
	{
		node[n / 2] = 0.0;
	}
}

/*
 *	Gauss-Legendre nodes on [0, 1] (n <= kUxHwSstaHermiteMaxNodes), ascending, by Newton's method on
 *	the Legendre polynomials.
 */
static inline void
uxHwSstaLegendreNodes(int n, double *  node)
{
	for (int ii = 0; ii < n; ii++)
	{
		double z = cos(3.14159265358979323846 * (ii + 0.75) / (n + 0.5));

		for (int iteration = 0; iteration < 100; iteration++)
		{
			double  p1  = 1.0;
			double  p2  = 0.0;
			double  derivative;
			double  previous;

			for (int jj = 1; jj <= n; jj++)
			{
				const double p3 = p2;

				p2  = p1;
				p1  = ((2.0 * jj - 1.0) * z * p2 - (jj - 1.0) * p3) / jj;
			}

			derivative  = n * (z * p1 - p2) / (z * z - 1.0);
			previous    = z;
			z           = previous - p1 / derivative;

			if (fabs(z - previous) <= 1e-15)
			{
				break;
			}
		}

		node[n - 1 - ii] = 0.5 * (1.0 + z);
	}

	if (n % 2 == 1)
	{
		node[n / 2] = 0.5;
	}
}

/*
 *	One die point: the mixture component of the threshold (-1 for QMC points), the normal
 *	coordinate and the value of every active source.
 */
typedef struct
{
	int     component;
	double  unit[kUxHwSstaDieMaxSources];
	double  value[kUxHwSstaDieMaxSources];
} UxHwSstaDiePoint;

static inline int
uxHwSstaDieAddPoint(UxHwSstaDiePoint * points, int count, const UxHwSstaDiePoint *  point, int dimensions)
{
	for (int ii = 0; ii < count; ii++)
	{
		int same = (points[ii].component == point->component);

		for (int jj = 0; same && (jj < dimensions); jj++)
		{
			same = (fabs(points[ii].unit[jj] - point->unit[jj]) < 1e-12);
		}

		if (same)
		{
			return count;
		}
	}

	if (count >= kUxHwSstaDieMaxPoints)
	{
		return count;
	}
	points[count] = *point;

	return count + 1;
}

/*
 *	The tensor product of 1-D Gauss-Hermite rules with sizes[j] nodes in dimension j, for both
 *	mixture components, appended to points.
 */
static inline int
uxHwSstaDieTensor(const UxHwSstaLowVoltage * lv, const UxHwSstaDie *  die, const int *  sizes, int dimensions, UxHwSstaDiePoint *  points, int count)
{
	double  nodes[kUxHwSstaDieMaxSources][kUxHwSstaHermiteMaxNodes];
	int     index[kUxHwSstaDieMaxSources] = { 0 };
	int     total = 1;

	for (int jj = 0; jj < dimensions; jj++)
	{
		if ((jj == kUxHwSstaDieTemperature) && (die->variation != kUxHwSstaVariationSpatial))
		{
			uxHwSstaLegendreNodes(sizes[jj], nodes[jj]);
		}
		else
		{
			uxHwSstaHermiteNodes(sizes[jj], nodes[jj]);
		}
		total *= sizes[jj];
	}

	for (int component = 0; component < 2; component++)
	{
		for (int t = 0; t < total; t++)
		{
			UxHwSstaDiePoint    point;
			int                 rest = t;

			point.component = component;

			for (int jj = 0; jj < kUxHwSstaDieMaxSources; jj++)
			{
				point.unit[jj]  = 0.0;
				point.value[jj] = uxHwSstaDieNominal(die, jj);
			}

			for (int jj = dimensions - 1; jj >= 0; jj--)
			{
				index[jj]   = rest % sizes[jj];
				rest        = rest / sizes[jj];
			}

			for (int jj = 0; jj < dimensions; jj++)
			{
				point.unit[jj] = nodes[jj][index[jj]];

				if ((die->variation == kUxHwSstaVariationSpatial) && (jj > 0))
				{
					point.value[jj] = point.unit[jj];
				}
				else
				{
					point.value[jj] = (jj == kUxHwSstaDieTemperature)
					            ? die->temperatureLow + (die->temperatureHigh - die->temperatureLow) * point.unit[jj]
					            : uxHwSstaDieValue(lv, die, jj, point.unit[jj], component);
				}
			}

			count = uxHwSstaDieAddPoint(points, count, &point, dimensions);
		}
	}

	return count;
}

static inline int
uxHwSstaDieSmolyakRecurse(
	const UxHwSstaLowVoltage *  lv,
	const UxHwSstaDie *         die,
	int *                       levels,
	int                         position,
	int                         dimensions,
	int                         low,
	int                         high,
	int                         sum,
	UxHwSstaDiePoint *          points,
	int                         count)
{
	if (position == dimensions)
	{
		int sizes[kUxHwSstaDieMaxSources];

		if ((sum < low) || (sum > high))
		{
			return count;
		}

		for (int jj = 0; jj < dimensions; jj++)
		{
			sizes[jj] = 2 * levels[jj] - 1;
		}

		return uxHwSstaDieTensor(lv, die, sizes, dimensions, points, count);
	}

	for (int level = 1; sum + level + (dimensions - position - 1) <= high; level++)
	{
		levels[position]    = level;
		count               = uxHwSstaDieSmolyakRecurse(lv, die, levels, position + 1, dimensions, low, high, sum + level, points, count);
	}

	return count;
}

static inline double
uxHwSstaRadicalInverse(unsigned long index, unsigned base)
{
	double  inverse = 1.0 / base;
	double  factor  = inverse;
	double  result  = 0.0;

	while (index > 0)
	{
		result  += (double) (index % base) * factor;
		index   /= base;
		factor  *= inverse;
	}

	return result;
}

/*
 *	The die points of a node specification; *conditioned is the number of leading die sources
 *	the points fix (the others stay free). Returns the count (points is malloc'ed), or -1.
 */
static inline int
uxHwSstaDiePoints(const UxHwSstaLowVoltage * lv, const UxHwSstaDie *  die, const char *  specification, int *  conditioned, UxHwSstaDiePoint * *  pointsOut)
{
	static const unsigned   primes[kUxHwSstaDieMaxSources] = { 2, 3, 5, 7, 11, 13, 17, 19, 23, 29, 31, 37, 41, 43, 47, 53 };
	const int               active  = uxHwSstaDieActive(die);
	UxHwSstaDiePoint *      points  = (UxHwSstaDiePoint *) malloc((size_t) kUxHwSstaDieMaxPoints * sizeof(UxHwSstaDiePoint));
	char *                  end     = NULL;
	int                     count   = 0;
	int                     sizes[kUxHwSstaDieMaxSources];

	*pointsOut = points;

	if (points == NULL)
	{
		return -1;
	}

	if ((strncmp(specification, "tensor:", 7) == 0) || (strncmp(specification, "hybrid:", 7) == 0) || (strncmp(specification, "global:", 7) == 0))
	{
		const long  k           = strtol(specification + 7, &end, 10);
		long        total       = 2;
		long        components  = 0;

		if (*end == ':')
		{
			components = strtol(end + 1, &end, 10);
		}

		if ((k < 1) || (k > kUxHwSstaHermiteMaxNodes) || (*end != '\0') || (components < 0) || (components >= kUxHwSstaDieMaxSources))
		{
			return -1;
		}
		*conditioned = (specification[0] == 't') ? active : ((specification[0] == 'h') ? ((active < 2) ? active : 2) : 1);

		if (die->variation == kUxHwSstaVariationSpatial)
		{
			*conditioned = 1 + (int) components;
		}

		for (int jj = 0; jj < *conditioned; jj++)
		{
			sizes[jj]   = (int) k;
			total       *= k;
		}

		if (total > kUxHwSstaDieMaxPoints)
		{
			return -1;
		}
		count = uxHwSstaDieTensor(lv, die, sizes, *conditioned, points, 0);
	}
	else if (strncmp(specification, "smolyak:", 8) == 0)
	{
		const long  level = strtol(specification + 8, &end, 10);
		int         levels[kUxHwSstaDieMaxSources];
		long        components = 0;

		if (*end == ':')
		{
			components = strtol(end + 1, &end, 10);
		}

		if ((level < 1) || (2 * level - 1 > kUxHwSstaHermiteMaxNodes) || (*end != '\0') || (components < 0) || (components >= kUxHwSstaDieMaxSources))
		{
			return -1;
		}
		*conditioned = (die->variation == kUxHwSstaVariationSpatial) ? 1 + (int) components : active;
		{
			const int   dimensions  = *conditioned;
			const int   q           = dimensions + (int) level - 1;
			const int   low         = (q - dimensions + 1 > dimensions) ? q - dimensions + 1 : dimensions;

			count = uxHwSstaDieSmolyakRecurse(lv, die, levels, 0, dimensions, low, q, 0, points, 0);
		}
	}
	else if (strncmp(specification, "qmc:", 4) == 0)
	{
		const long      n       = strtol(specification + 4, &end, 10);
		unsigned long   seed    = 1;
		double          shift[kUxHwSstaDieMaxSources];

		if ((n < 1) || (n > kUxHwSstaDieMaxPoints))
		{
			return -1;
		}

		if (*end == ':')
		{
			seed = strtoul(end + 1, &end, 10);
		}

		if (*end != '\0')
		{
			return -1;
		}
		*conditioned = active;

		for (int jj = 0; jj < kUxHwSstaDieMaxSources; jj++)
		{
			seed        = seed * 6364136223846793005UL + 1442695040888963407UL;
			shift[jj]   = (double) (seed >> 11) / 9007199254740992.0;
		}

		for (long ii = 0; ii < n; ii++)
		{
			UxHwSstaDiePoint point;

			point.component = -1;

			for (int jj = 0; jj < kUxHwSstaDieMaxSources; jj++)
			{
				point.unit[jj]  = 0.0;
				point.value[jj] = uxHwSstaDieNominal(die, jj);
			}

			for (int jj = 0; jj < active; jj++)
			{
				double u = uxHwSstaRadicalInverse((unsigned long) ii + 1, primes[jj]) + shift[jj];

				u               = u - floor(u);
				u               = fmin(fmax(u, 1e-15), 1.0 - 1e-15);
				point.unit[jj]  = u;
				point.value[jj] = (jj == kUxHwSstaDieThreshold)
				            ? uxHwSstaLowVoltageGlobalQuantile(lv, u)
				            : uxHwSstaDieValue(lv, die, jj, uxHwSstaInverseNormal(u), 0);
			}

			points[count++] = point;
		}
	}
	else
	{
		return -1;
	}

	return count;
}

#endif /* UXHW_SSTA_MAX_H */
