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
 *	Native unit test of uxhw-modifications/uxhw-sstaMax.h.
 *
 *	1. Clark's moments against closed forms: max of two independent N(0, 1) has mean
 *	   1/sqrt(pi) and variance 1 - 1/pi.
 *	2. Clark's moments against a native Monte Carlo of max(A, B) for correlated
 *	   Gaussians (kTestConstantSamples samples per case, own RNG, fixed seed).
 *	3. The degenerate case (theta = 0) returns the input with the larger mean.
 *	4. Version 2 records: the record max has Clark's mean and variance, and its sensitivity
 *	   to a shared source equals the Monte Carlo Cov(max(A, B), X), which for jointly
 *	   Gaussian inputs is exactly T Cov(A, X) + (1 - T) Cov(B, X). Record sums add.
 *	5. Linked against the UxHw compatibility library (samples, NthMoment(x, 2) = 0),
 *	   every form returns the max of the two samples, so the native Monte Carlo build
 *	   computes the exact max.
 *	6. Version 3 (lognormal sources): the lognormal element record's sensitivity equals the
 *	   Monte Carlo Cov(d, G); the mixture record has the mixture's mean and variance; and the
 *	   lognormal final step, sampled through the compatibility library, has the record's mean
 *	   and variance and the covariance a with the source.
 *	7. Version 4 (sparse records): two sums that share an element have the element's local
 *	   variance in their covariance (the Version 2 record drops it); the sparse max of the two
 *	   has the Monte Carlo mean and variance of the exact max, and its covariance with a third
 *	   sum that shares the element equals the Monte Carlo covariance; the joint final step,
 *	   sampled through the compatibility library, has the two records' covariance.
 *
 *	8. Version 5 (low-voltage physics): the alpha-power and leakage factors, the slope, the
 *	   global mixture points and quantile, the conditional moments over the local source against a Monte
 *	   Carlo, the linearised and conditional element records, and the Vth < Vdd check.
 *
 *	make test-ssta-max
 */
#include <math.h>
#include <stdint.h>
#include <stdio.h>
#include <stdlib.h>
#include <uxhw.h>
#include "uxhw-sstaMax.h"

typedef enum
{
	kTestConstantSamples    = 2000000,
	kTestConstantDraws      = 100000,
} TestConstant;

static const double kTestConstantPi = 3.14159265358979323846;
static const double kTestConstantClosedFormTolerance    = 1e-12;
static const double kTestConstantStandardErrors         = 5.0;

typedef struct
{
	double  meanA;
	double  sigmaA;
	double  meanB;
	double  sigmaB;
	double  correlation;
} TestCase;

static uint64_t gTestState = 0x9E3779B97F4A7C15ULL;

static double
testUniform(void)
{
	gTestState  ^= gTestState << 13;
	gTestState  ^= gTestState >> 7;
	gTestState  ^= gTestState << 17;

	return ((double) (gTestState >> 11) + 0.5) / 9007199254740992.0;
}

static double
testNormal(void)
{
	const double    u1  = testUniform();
	const double    u2  = testUniform();

	return sqrt(-2.0 * log(u1)) * cos(2.0 * kTestConstantPi * u2);
}

static int
testCheck(const char * name, double value, double expected, double tolerance)
{
	const int pass = fabs(value - expected) <= tolerance;

	printf("%-4s %-46s got % .6f expected % .6f (tolerance %.2g)\n", pass ? "ok" : "FAIL", name, value, expected, tolerance);

	return pass ? 0 : 1;
}

static int
testMonteCarlo(const TestCase * testCase)
{
	const double                covariance      = testCase->correlation * testCase->sigmaA * testCase->sigmaB;
	const double                thetaSquared    = testCase->sigmaA * testCase->sigmaA + testCase->sigmaB * testCase->sigmaB - 2.0 * covariance;
	const double                residual        = sqrt(1.0 - testCase->correlation * testCase->correlation);
	const UxHwSstaMaxMoments    moments         = uxHwSstaMaxClarkMoments(
		testCase->meanA,
		testCase->sigmaA * testCase->sigmaA,
		testCase->meanB,
		testCase->sigmaB * testCase->sigmaB,
		thetaSquared
	);
	double  sum         = 0.0;
	double  sumSquares  = 0.0;
	double  sumCubes    = 0.0;
	double  sumFourths  = 0.0;
	char    name[128];
	int     failures = 0;

	for (int ii = 0; ii < kTestConstantSamples; ii++)
	{
		const double    z1      = testNormal();
		const double    z2      = testNormal();
		const double    a       = testCase->meanA + testCase->sigmaA * z1;
		const double    b       = testCase->meanB + testCase->sigmaB * (testCase->correlation * z1 + residual * z2);
		const double    maximum = fmax(a, b) - moments.mean;

		sum         += maximum;
		sumSquares  += maximum * maximum;
		sumCubes    += maximum * maximum * maximum;
		sumFourths  += maximum * maximum * maximum * maximum;
	}

	{
		const double    count           = (double) kTestConstantSamples;
		const double    meanOffset      = sum / count;
		const double    variance        = sumSquares / count - meanOffset * meanOffset;
		const double    centralFourth   = sumFourths / count - 4.0 * meanOffset * sumCubes / count
		                                  + 6.0 * meanOffset * meanOffset * sumSquares / count - 3.0 * pow(meanOffset, 4.0);
		const double    meanError       = sqrt(variance / count);
		const double    varianceError   = sqrt((centralFourth - variance * variance) / count);

		snprintf(
			name, sizeof(name), "MC mean, mu %g/%g sigma %g/%g rho %g", testCase->meanA, testCase->meanB,
			testCase->sigmaA, testCase->sigmaB, testCase->correlation
		);
		failures += testCheck(name, moments.mean + meanOffset, moments.mean, kTestConstantStandardErrors * meanError);
		snprintf(
			name, sizeof(name), "MC variance, mu %g/%g sigma %g/%g rho %g", testCase->meanA, testCase->meanB,
			testCase->sigmaA, testCase->sigmaB, testCase->correlation
		);
		failures += testCheck(name, variance, moments.variance, kTestConstantStandardErrors * varianceError);
	}

	return failures;
}

static int
testRecords(void)
{
	UxHwSstaCanonical   recordA = uxHwSstaCanonicalConstant(10.0);
	UxHwSstaCanonical   recordB = uxHwSstaCanonicalConstant(9.6);
	UxHwSstaMaxMoments  moments;
	UxHwSstaCanonical   maximum;
	double              sum         = 0.0;
	double              sumX        = 0.0;
	double              sumXMax     = 0.0;
	int                 failures    = 0;

	recordA.sensitivity[0]  = 0.7;
	recordA.residual        = 0.5;
	recordB.sensitivity[0]  = 0.4;
	recordB.residual        = 0.9;
	maximum                 = uxHwSstaCanonicalMax(&recordA, &recordB, 1, &moments);

	failures    += testCheck("record max: variance is Clark's", uxHwSstaCanonicalVariance(&maximum, 1), moments.variance, 1e-12);
	failures    += testCheck("record max: mean is Clark's", maximum.mean, moments.mean, 0.0);
	failures    += testCheck(
		"record max: theta^2 from records",
		uxHwSstaCanonicalVariance(&recordA, 1) + uxHwSstaCanonicalVariance(&recordB, 1) - 2.0 * 0.7 * 0.4,
		0.74 + 0.97 - 0.56, 1e-12
	);

	for (int ii = 0; ii < kTestConstantSamples; ii++)
	{
		const double    x   = testNormal();
		const double    a   = recordA.mean + recordA.sensitivity[0] * x + recordA.residual * testNormal();
		const double    b   = recordB.mean + recordB.sensitivity[0] * x + recordB.residual * testNormal();
		const double    m   = fmax(a, b);

		sum     += m;
		sumX    += x;
		sumXMax += x * m;
	}

	{
		const double    count       = (double) kTestConstantSamples;
		const double    covariance  = sumXMax / count - (sum / count) * (sumX / count);

		failures += testCheck(
			"record max: sensitivity = MC Cov(max, X)", maximum.sensitivity[0], covariance,
			kTestConstantStandardErrors * sqrt(moments.variance / count)
		);
	}

	{
		const UxHwSstaCanonical total = uxHwSstaCanonicalAdd(&recordA, &recordB, 1);

		failures    += testCheck("record sum: mean", total.mean, 19.6, 1e-12);
		failures    += testCheck("record sum: sensitivity", total.sensitivity[0], 1.1, 1e-12);
		failures    += testCheck("record sum: residual in quadrature", total.residual, sqrt(0.25 + 0.81), 1e-12);
	}

	return failures;
}

static int
testLognormalVersion3(void)
{
	const double            mean        = 2.0;
	const double            sigma       = 0.5;
	const double            rho         = 0.8;
	const double            logSigma    = sqrt(log(1.0 + (sigma * sigma) / (mean * mean)));
	const double            logMean     = log(mean) - 0.5 * logSigma * logSigma;
	const UxHwSstaCanonical element     = uxHwSstaCanonicalElement(mean, sigma, rho, kUxHwSstaSourceModelLognormal);
	const UxHwSstaCanonical gaussian    = uxHwSstaCanonicalElement(mean, sigma, rho, kUxHwSstaSourceModelGaussian);
	UxHwSstaCanonical       final       = uxHwSstaCanonicalConstant(40.0);
	double                  sumD        = 0.0;
	double                  sumG        = 0.0;
	double                  sumDG       = 0.0;
	int                     failures    = 0;

	failures    += testCheck("v3 gaussian element: sensitivity rho sigma", gaussian.sensitivity[0], rho * sigma, 1e-12);
	failures    += testCheck("v3 lognormal element: variance sigma^2", uxHwSstaCanonicalVariance(&element, 1), sigma * sigma, 1e-12);

	for (int ii = 0; ii < kTestConstantSamples; ii++)
	{
		const double    g   = testNormal();
		const double    d   = exp(logMean + logSigma * (rho * g + sqrt(1.0 - rho * rho) * testNormal()));

		sumD    += d;
		sumG    += g;
		sumDG   += d * g;
	}

	{
		const double count = (double) kTestConstantSamples;

		failures += testCheck(
			"v3 lognormal element: sensitivity = MC Cov(d, G)", element.sensitivity[0],
			sumDG / count - (sumD / count) * (sumG / count), kTestConstantStandardErrors * sigma / sqrt(count)
		);
	}

	{
		const UxHwSstaCanonical rise    = uxHwSstaCanonicalElement(1.0, 0.1, rho, kUxHwSstaSourceModelLognormal);
		const UxHwSstaCanonical fall    = uxHwSstaCanonicalElement(1.4, 0.2, rho, kUxHwSstaSourceModelLognormal);
		const UxHwSstaCanonical mixture = uxHwSstaCanonicalMixture(&rise, &fall, 0.5, 1);

		failures    += testCheck("v3 mixture: mean", mixture.mean, 1.2, 1e-12);
		failures    += testCheck("v3 mixture: variance", uxHwSstaCanonicalVariance(&mixture, 1), 0.5 * (0.01 + 0.04) + 0.25 * 0.16, 1e-12);
		failures    += testCheck("v3 mixture: sensitivity", mixture.sensitivity[0], 0.5 * (rise.sensitivity[0] + fall.sensitivity[0]), 1e-12);
	}

	final.sensitivity[0]    = 6.0;
	final.residual          = 0.5;

	{
		const double    variance    = uxHwSstaCanonicalVariance(&final, 1);
		double          sum         = 0.0;
		double          sumSquares  = 0.0;
		double          sumX        = 0.0;
		double          sumXD       = 0.0;

		for (int ii = 0; ii < kTestConstantDraws; ii++)
		{
			const double    x   = UxHwDoubleGaussDist(0.0, 1.0);
			const double    d   = uxHwSstaCanonicalToLognormalDistribution(&final, 1, &x);

			sum         += d;
			sumSquares  += d * d;
			sumX        += x;
			sumXD       += x * d;
		}

		{
			const double    count           = (double) kTestConstantDraws;
			const double    sampleMean      = sum / count;
			const double    sampleVariance  = sumSquares / count - sampleMean * sampleMean;

			failures += testCheck(
				"v3 lognormal step (compat): mean = d0", sampleMean, final.mean,
				kTestConstantStandardErrors * sqrt(variance / count)
			);
			failures    += testCheck("v3 lognormal step (compat): variance", sampleVariance, variance, 0.03 * variance);
			failures    += testCheck(
				"v3 lognormal step (compat): Cov(D, X) = a", sumXD / count - sampleMean * sumX / count,
				final.sensitivity[0], 0.03 * final.sensitivity[0]
			);
		}
	}

	return failures;
}

static int
testSparseVersion4(void)
{
	const double            rho         = 0.5;
	const UxHwSstaCanonical x1          = uxHwSstaCanonicalElement(10.0, 1.0, rho, kUxHwSstaSourceModelGaussian);
	const UxHwSstaCanonical x2          = uxHwSstaCanonicalElement(5.0, 0.8, rho, kUxHwSstaSourceModelGaussian);
	const UxHwSstaCanonical x3          = uxHwSstaCanonicalElement(5.2, 0.6, rho, kUxHwSstaSourceModelGaussian);
	const UxHwSstaCanonical x4          = uxHwSstaCanonicalElement(3.0, 0.5, rho, kUxHwSstaSourceModelGaussian);
	const UxHwSstaSparse    zero        = uxHwSstaSparseConstant(0.0);
	UxHwSstaSparse          s1          = uxHwSstaSparseConstant(0.0);
	UxHwSstaSparse          a           = uxHwSstaSparseConstant(0.0);
	UxHwSstaSparse          b           = uxHwSstaSparseConstant(0.0);
	UxHwSstaSparse          d           = uxHwSstaSparseConstant(0.0);
	UxHwSstaSparse          c           = uxHwSstaSparseConstant(0.0);
	int                     nextLocal   = 4;
	int                     failures    = 0;

	/*
	 *	A = X1 + X2, B = X1 + X3, D = X1 + X4, C = max(A, B), with local sources 0..3.
	 */
	failures    += (uxHwSstaSparseAddElement(&s1, &zero, &x1, 0, 1) != 0);
	failures    += (uxHwSstaSparseAddElement(&a, &s1, &x2, 1, 1) != 0);
	failures    += (uxHwSstaSparseAddElement(&b, &s1, &x3, 2, 1) != 0);
	failures    += (uxHwSstaSparseAddElement(&d, &s1, &x4, 3, 1) != 0);
	failures    += (uxHwSstaSparseMax(&c, &a, &b, 1, &nextLocal) != 0);

	{
		const UxHwSstaCanonical r12     = uxHwSstaCanonicalAdd(&x1, &x2, 1);
		const UxHwSstaCanonical r13     = uxHwSstaCanonicalAdd(&x1, &x3, 1);
		const double            exact   = 1.0 + rho * rho * (0.8 * 0.6 + 1.0 * 0.6 + 1.0 * 0.8);

		failures    += testCheck("v4 sums sharing X1: sparse Cov(A, B)", uxHwSstaSparseCovariance(&a, &b, 1), exact, 1e-12);
		failures    += testCheck(
			"v4 sums sharing X1: Version 2 Cov(A, B) lacks r1^2", uxHwSstaCanonicalCovariance(&r12, &r13, 1),
			uxHwSstaSparseCovariance(&a, &b, 1) - x1.residual * x1.residual, 1e-12
		);
		failures += testCheck("v4 sparse variance = element variances", uxHwSstaSparseVariance(&a, 1), 1.0 + 0.64 + 2.0 * rho * rho * 0.8, 1e-12);
	}

	{
		double  sumC    = 0.0;
		double  sumCC   = 0.0;
		double  sumD    = 0.0;
		double  sumCD   = 0.0;

		for (int ii = 0; ii < kTestConstantSamples; ii++)
		{
			const double    g   = testNormal();
			const double    e1  = x1.mean + x1.sensitivity[0] * g + x1.residual * testNormal();
			const double    e2  = x2.mean + x2.sensitivity[0] * g + x2.residual * testNormal();
			const double    e3  = x3.mean + x3.sensitivity[0] * g + x3.residual * testNormal();
			const double    e4  = x4.mean + x4.sensitivity[0] * g + x4.residual * testNormal();
			const double    cc  = fmax(e1 + e2, e1 + e3);
			const double    dd  = e1 + e4;

			sumC    += cc;
			sumCC   += cc * cc;
			sumD    += dd;
			sumCD   += cc * dd;
		}

		{
			const double    count       = (double) kTestConstantSamples;
			const double    meanC       = sumC / count;
			const double    varianceC   = sumCC / count - meanC * meanC;
			const double    covariance  = sumCD / count - meanC * sumD / count;

			failures    += testCheck("v4 sparse max: mean = MC", c.mean, meanC, kTestConstantStandardErrors * sqrt(varianceC / count));
			failures    += testCheck(
				"v4 sparse max: variance = MC", uxHwSstaSparseVariance(&c, 1), varianceC,
				kTestConstantStandardErrors * varianceC * sqrt(2.0 / count)
			);
			failures += testCheck(
				"v4 sparse max: Cov(C, D) = MC", uxHwSstaSparseCovariance(&c, &d, 1), covariance,
				kTestConstantStandardErrors * 2.0 / sqrt(count)
			);
		}
	}

	{
		const double    covariance  = uxHwSstaSparseCovariance(&c, &d, 1);
		double          sumP        = 0.0;
		double          sumQ        = 0.0;
		double          sumPQ       = 0.0;

		for (int ii = 0; ii < kTestConstantDraws; ii++)
		{
			const double    g = UxHwDoubleGaussDist(0.0, 1.0);
			double          p;
			double          q;

			uxHwSstaSparsePairToDistributions(&c, &d, 1, 0, &g, &p, &q);
			sumP    += p;
			sumQ    += q;
			sumPQ   += p * q;
		}

		failures += testCheck(
			"v4 joint step (compat): Cov(D1, D2)", sumPQ / kTestConstantDraws - (sumP / kTestConstantDraws) * (sumQ / kTestConstantDraws),
			covariance, 0.03 * covariance
		);
	}

	uxHwSstaSparseFree(&s1);
	uxHwSstaSparseFree(&a);
	uxHwSstaSparseFree(&b);
	uxHwSstaSparseFree(&c);
	uxHwSstaSparseFree(&d);

	return failures;
}

/*
 *	Version 5 (low-voltage physics): the alpha-power factor and the leakage factor are 1 at the
 *	nominal threshold, the slope equals a central difference, the global points have the
 *	mixture's mean and variance, the conditional moments equal a Monte Carlo over the local
 *	source, the linearised record has the slope's sensitivity and residual, and the check
 *	refuses a supply at which Vth can reach Vdd.
 */
static int
testLowVoltageVersion5(void)
{
	int                 failures    = 0;
	UxHwSstaLowVoltage  lv          = uxHwSstaLowVoltageDefaults();

	enum { kHalf = 1024 };
	static double               points[2 * kHalf];
	UxHwSstaLowVoltageMoments   moments;
	const double                globalShift = 0.03;
	const double                step        = 1e-6;

	lv.supplyVoltage    = 0.6;
	failures            += testCheck("V5: F(0) = 1", uxHwSstaLowVoltageDelayFactor(&lv, 0.0), 1.0, 1e-15);
	failures            += testCheck("V5: leakage factor(0) = 1", uxHwSstaLowVoltageLeakageFactor(&lv, 0.0), 1.0, 1e-15);
	failures            += testCheck(
		"V5: F'(0) against a central difference",
		uxHwSstaLowVoltageSlope(&lv),
		(uxHwSstaLowVoltageDelayFactor(&lv, step) - uxHwSstaLowVoltageDelayFactor(&lv, -step)) / (2.0 * step), 1e-6
	);
	failures    += testCheck("V5: inverse normal at 0.975", uxHwSstaInverseNormal(0.975), 1.959963984540054, 1e-12);
	failures    += testCheck("V5: defaults pass the check", uxHwSstaLowVoltageCheck(&lv), 0.0, 0.0);

	{
		UxHwSstaLowVoltage low = lv;

		low.supplyVoltage   = 0.45;
		failures            += testCheck("V5: Vdd 0.45 V is refused", uxHwSstaLowVoltageCheck(&low), -1.0, 0.0);
	}

	uxHwSstaLowVoltageGlobalPoints(&lv, points, kHalf);
	{
		double  sum     = 0.0;
		double  square  = 0.0;

		for (int ii = 0; ii < 2 * kHalf; ii++)
		{
			sum     += points[ii];
			square  += points[ii] * points[ii];
		}

		failures    += testCheck("V5: global points: mean", sum / (2 * kHalf), 0.0, 1e-12);
		failures    += testCheck(
			"V5: global points: variance / mixture variance",
			square / (2 * kHalf) / uxHwSstaLowVoltageGlobalVariance(&lv), 1.0, 2e-3
		);
	}

	{
		const double    median      = uxHwSstaLowVoltageGlobalQuantile(&lv, 0.5);
		const double    upper       = uxHwSstaLowVoltageGlobalQuantile(&lv, 0.9);
		const double    scale       = lv.sigmaGlobal * sqrt(2.0);
		const double    cumulative  = 0.25 * erfc(-(upper + lv.mixtureDelta) / scale) + 0.25 * erfc(-(upper - lv.mixtureDelta) / scale);
		double          sum         = 0.0;
		double          square      = 0.0;

		failures    += testCheck("V5: global quantile at 0.5 (symmetric mixture)", median, 0.0, 1e-12);
		failures    += testCheck("V5: mixture cdf of the 0.9 quantile", cumulative, 0.9, 1e-12);

		for (int ii = 0; ii < kTestConstantDraws; ii++)
		{
			const double g = uxHwSstaLowVoltageGlobalQuantile(&lv, testUniform());

			sum     += g;
			square  += g * g;
		}

		failures += testCheck(
			"V5: inverse-transform samples: variance / mixture variance",
			(square / kTestConstantDraws - (sum / kTestConstantDraws) * (sum / kTestConstantDraws)) / uxHwSstaLowVoltageGlobalVariance(&lv), 1.0, 0.02
		);
	}

	if (uxHwSstaLowVoltageConditional(&lv, globalShift, &moments) != 0)
	{
		return failures + testCheck("V5: conditional moments computed", 1.0, 0.0, 0.0);
	}
	{
		double  delay       = 0.0;
		double  delaySquare = 0.0;
		double  leakage     = 0.0;
		double  product     = 0.0;

		for (int ii = 0; ii < kTestConstantSamples; ii++)
		{
			const double    shift   = globalShift + lv.sigmaLocal * testNormal();
			const double    factor  = uxHwSstaLowVoltageDelayFactor(&lv, shift);
			const double    leak    = uxHwSstaLowVoltageLeakageFactor(&lv, shift);

			delay       += factor;
			delaySquare += factor * factor;
			leakage     += leak;
			product     += factor * leak;
		}

		delay       /= kTestConstantSamples;
		delaySquare /= kTestConstantSamples;
		leakage     /= kTestConstantSamples;
		product     /= kTestConstantSamples;

		{
			const double    variance        = delaySquare - delay * delay;
			const double    errorOfMean     = sqrt(moments.delayVariance / kTestConstantSamples);
			const double    errorOfLeakage  = sqrt(moments.leakageVariance / kTestConstantSamples);

			failures    += testCheck("V5: conditional delay mean (MC)", moments.delayMean, delay, kTestConstantStandardErrors * errorOfMean);
			failures    += testCheck("V5: conditional delay variance (MC, 1 %)", moments.delayVariance / variance, 1.0, 0.01);
			failures    += testCheck("V5: conditional leakage mean (MC)", moments.leakageMean, leakage, kTestConstantStandardErrors * errorOfLeakage);
			failures    += testCheck("V5: conditional covariance (MC, 2 %)", moments.covariance / (product - delay * leakage), 1.0, 0.02);
		}
	}

	{
		const UxHwSstaCanonical record      = uxHwSstaLowVoltageLinearElement(&lv, 2.0);
		const double            slope       = 2.0 * uxHwSstaLowVoltageSlope(&lv);
		const UxHwSstaCanonical conditional = uxHwSstaLowVoltageConditionalElement(&lv, 2.0, globalShift);

		failures    += testCheck("V5: linear record: mean", record.mean, 2.0, 0.0);
		failures    += testCheck("V5: linear record: sensitivity", record.sensitivity[0], slope * sqrt(uxHwSstaLowVoltageGlobalVariance(&lv)), 1e-15);
		failures    += testCheck("V5: linear record: residual", record.residual, slope * lv.sigmaLocal, 1e-15);
		failures    += testCheck("V5: conditional record: mean", conditional.mean, 2.0 * moments.delayMean, 1e-15);
		failures    += testCheck("V5: conditional record: residual", conditional.residual, 2.0 * sqrt(moments.delayVariance), 1e-15);
		failures    += testCheck("V5: conditional record: no global sensitivity", conditional.sensitivity[0], 0.0, 0.0);
	}

	return failures;
}


/*
 *	Version 6: with one active source the die factors equal Version 5's; the Taylor and the
 *	conditional element records at one active source equal Version 5's records; Gauss-Hermite
 *	and Gauss-Legendre nodes; the Smolyak point counts (1 + 2 d and 1 + 6 d + 2 d (d - 1) per component); the field's
 *	eigen-decomposition reproduces the covariance; a conditional record with field components has
 *	the Monte Carlo mean and variance; temperature inversion at 0.6 V.
 */
static int
testVersion6(void)
{
	int                 failures    = 0;
	UxHwSstaLowVoltage  lv          = uxHwSstaLowVoltageDefaults();
	UxHwSstaDie         die         = uxHwSstaDieDefaults();
	double              value[kUxHwSstaDieMaxSources] = { 0.0 };
	double              nodes[kUxHwSstaHermiteMaxNodes];
	UxHwSstaDieNode     node;

	lv.supplyVoltage                = 0.6;
	value[kUxHwSstaDieTemperature]  = die.temperatureReference;
	failures += testCheck(
		"V6: F, one source = V5", uxHwSstaDieDelayFactor(&lv, &die, value, 1, 0, 0.031),
		uxHwSstaLowVoltageDelayFactor(&lv, 0.031), 1e-15
	);
	failures += testCheck(
		"V6: F, four sources at nominal = V5", uxHwSstaDieDelayFactor(&lv, &die, value, 4, 0, 0.031),
		uxHwSstaLowVoltageDelayFactor(&lv, 0.031), 1e-12
	);
	failures += testCheck(
		"V6: leakage, four sources at nominal = V5", uxHwSstaDieLeakageFactor(&lv, &die, value, 4, 0.031),
		uxHwSstaLowVoltageLeakageFactor(&lv, 0.031), 1e-12
	);
	failures += testCheck(
		"V6: dF/ds against a central difference",
		uxHwSstaDieDelaySlope(&lv, &die, value, 4, 0, 0.01),
		(uxHwSstaDieDelayFactor(&lv, &die, value, 4, 0, 0.01 + 1e-6) - uxHwSstaDieDelayFactor(&lv, &die, value, 4, 0, 0.01 - 1e-6)) / 2e-6, 1e-6
	);

	uxHwSstaHermiteNodes(5, nodes);
	failures    += testCheck("V6: Gauss-Hermite 5: largest node", nodes[4], 2.8569700138728056, 1e-12);
	failures    += testCheck("V6: Gauss-Hermite 5: middle node", nodes[2], 0.0, 1e-15);
	uxHwSstaHermiteNodes(4, nodes);
	failures += testCheck("V6: Gauss-Hermite 4: smallest node", nodes[0], -2.3344142183389773, 1e-12);
	uxHwSstaLegendreNodes(3, nodes);
	failures    += testCheck("V6: Gauss-Legendre 3 on [0, 1]: smallest node", nodes[0], 0.5 - 0.5 * sqrt(0.6), 1e-14);
	failures    += testCheck("V6: Gauss-Legendre 3 on [0, 1]: middle node", nodes[1], 0.5, 1e-15);
	uxHwSstaLegendreNodes(4, nodes);
	failures += testCheck("V6: Gauss-Legendre 4 on [0, 1]: largest node", nodes[3], 0.5 + 0.5 * 0.86113631159405257522, 1e-14);

	die.variation = kUxHwSstaVariationLowVoltage;

	for (int jj = 0; jj < kUxHwSstaDieMaxSources; jj++)
	{
		node.value[jj]  = uxHwSstaDieNominal(&die, jj);
		node.slot[jj]   = -1;
	}

	node.fieldSlot          = -1;
	node.fieldComponents    = 0;
	node.isTaylor           = 1;
	node.slot[0]            = 0;
	{
		const UxHwSstaCanonical a   = uxHwSstaDieElementRecord(&lv, &die, &node, NULL, 0.0, 0, 2.0);
		const UxHwSstaCanonical b   = uxHwSstaLowVoltageLinearElement(&lv, 2.0);

		failures    += testCheck("V6: Taylor record, one source = V5: sensitivity", a.sensitivity[0], b.sensitivity[0], 1e-12);
		failures    += testCheck("V6: Taylor record, one source = V5: residual", a.residual, b.residual, 1e-12);
	}
	node.isTaylor   = 0;
	node.slot[0]    = -1;
	node.value[0]   = 0.03;
	{
		const UxHwSstaCanonical a   = uxHwSstaDieElementRecord(&lv, &die, &node, NULL, 0.0, 0, 2.0);
		const UxHwSstaCanonical b   = uxHwSstaLowVoltageConditionalElement(&lv, 2.0, 0.03);

		failures    += testCheck("V6: conditional record, one source = V5: mean", a.mean, b.mean, 1e-12);
		failures    += testCheck("V6: conditional record, one source = V5: residual", a.residual, b.residual, 1e-12);
	}

	die.variation = kUxHwSstaVariationMultiDie;

	for (int d = 1; d <= 8; d++)
	{
		UxHwSstaDiePoint *  points      = NULL;
		int                 conditioned = 0;
		int                 count;
		char                name[64];

		die.sources = d;
		count       = uxHwSstaDiePoints(&lv, &die, "smolyak:2", &conditioned, &points);
		snprintf(name, sizeof(name), "V6: smolyak:2 points, %d sources", d);
		failures += testCheck(name, count, 2 * (1 + 2 * d), 0.0);
		free(points);
		count = uxHwSstaDiePoints(&lv, &die, "smolyak:3", &conditioned, &points);
		snprintf(name, sizeof(name), "V6: smolyak:3 points, %d sources", d);
		failures += testCheck(name, count, (d == 1) ? 10 : 2 * (1 + 6 * d + 2 * d * (d - 1)), 0.0);
		free(points);
	}

	{
		UxHwSstaField   field;
		double          largest = 0.0;

		if (uxHwSstaFieldBuild(&field, 6, 1.0, 0.8, 0.012, 0.3, 0) != 0)
		{
			return failures + testCheck("V6: field built", 1.0, 0.0, 0.0);
		}

		for (int a = 0; a < field.cells; a++)
		{
			for (int b = 0; b < field.cells; b++)
			{
				const double    dx          = ((a % 6) - (b % 6)) * 1.0 / 6;
				const double    dy          = ((a / 6) - (b / 6)) * 0.8 / 6;
				double          covariance  = 0.0;

				for (int k = 0; k < field.cells; k++)
				{
					covariance += field.loading[a * field.cells + k] * field.loading[b * field.cells + k];
				}

				largest = fmax(largest, fabs(covariance - 0.012 * 0.012 * exp(-sqrt(dx * dx + dy * dy) / 0.3)));
			}
		}

		failures    += testCheck("V6: field: L L^T = covariance (largest error / sigma^2)", largest / (0.012 * 0.012), 0.0, 1e-10);
		failures    += testCheck("V6: field: eigenvalues decrease", field.eigenvalue[0] >= field.eigenvalue[1], 1.0, 0.0);

		/*
		 *	Conditional record with field components against a Monte Carlo over local and field.
		 */
		{
			const int           cell        = 7;
			const int           components  = 5;
			double              sum         = 0.0;
			double              square      = 0.0;
			UxHwSstaCanonical   record;
			double              recordVariance;

			die.variation           = kUxHwSstaVariationSpatial;
			node.value[0]           = 0.02;
			node.fieldSlot          = 0;
			node.fieldComponents    = components;
			record                  = uxHwSstaDieElementRecord(&lv, &die, &node, &field.loading[cell * field.cells], 0.012 * 0.012, 0, 1.0);

			for (int ii = 0; ii < kTestConstantSamples; ii++)
			{
				const double    shift   = 0.02 + 0.012 * testNormal() + lv.sigmaLocal * testNormal();
				const double    factor  = uxHwSstaDieDelayFactor(&lv, &die, value, 1, 0, shift);

				sum     += factor;
				square  += factor * factor;
			}

			recordVariance  = uxHwSstaCanonicalVariance(&record, components);
			failures        += testCheck("V6: field record mean vs Monte Carlo", record.mean, sum / kTestConstantSamples, 1e-3);
			failures        += testCheck(
				"V6: field record variance / Monte Carlo",
				recordVariance / (square / kTestConstantSamples - (sum / kTestConstantSamples) * (sum / kTestConstantSamples)), 1.0, 0.01
			);
		}
		uxHwSstaFieldFree(&field);
	}

	{
		double  cold[kUxHwSstaDieMaxSources]    = { 0.0 };
		double  hot[kUxHwSstaDieMaxSources]     = { 0.0 };

		cold[kUxHwSstaDieDroop]         = hot[kUxHwSstaDieDroop] = 0.02;
		cold[kUxHwSstaDieTemperature]   = 0.0;
		hot[kUxHwSstaDieTemperature]    = 100.0;
		printf(
			"info V6: F(0 C) / F(100 C) at 0.6 V, droop 2 %%: G = -0.0225: %.4f, G = 0: %.4f, G = +0.0225: %.4f, G = +0.05: %.4f\n",
			uxHwSstaDieDelayFactor(&lv, &die, cold, 3, 0, -0.0225) / uxHwSstaDieDelayFactor(&lv, &die, hot, 3, 0, -0.0225),
			uxHwSstaDieDelayFactor(&lv, &die, cold, 3, 0, 0.0) / uxHwSstaDieDelayFactor(&lv, &die, hot, 3, 0, 0.0),
			uxHwSstaDieDelayFactor(&lv, &die, cold, 3, 0, 0.0225) / uxHwSstaDieDelayFactor(&lv, &die, hot, 3, 0, 0.0225),
			uxHwSstaDieDelayFactor(&lv, &die, cold, 3, 0, 0.05) / uxHwSstaDieDelayFactor(&lv, &die, hot, 3, 0, 0.05)
		);
		failures += testCheck(
			"V6: 0.6 V, G = 0: hot is slower",
			uxHwSstaDieDelayFactor(&lv, &die, cold, 3, 0, 0.0) < uxHwSstaDieDelayFactor(&lv, &die, hot, 3, 0, 0.0), 1.0, 0.0
		);
		failures += testCheck(
			"V6: 0.6 V, G = +0.05: cold is slower (inversion)",
			uxHwSstaDieDelayFactor(&lv, &die, cold, 3, 0, 0.05) > uxHwSstaDieDelayFactor(&lv, &die, hot, 3, 0, 0.05), 1.0, 0.0
		);
	}

	return failures;
}

int
main(void)
{
	const TestCase  cases[] = {
		{ 0.0,  1.0, 0.0,  1.0, 0.0  },
		{ 10.0, 1.0, 10.0, 1.0, 0.5  },
		{ 10.0, 1.0, 9.5,  2.0, 0.8  },
		{ 48.0, 1.1, 47.2, 0.9, 0.95 },
		{ 5.0,  0.3, 5.4,  0.3, -0.4 },
		{ 1.0,  1.0, 4.0,  0.5, 0.3  },
	};
	int             failures = 0;

	{
		const UxHwSstaMaxMoments moments = uxHwSstaMaxClarkMoments(0.0, 1.0, 0.0, 1.0, 2.0);

		failures    += testCheck("closed form mean, iid N(0,1)", moments.mean, 1.0 / sqrt(kTestConstantPi), kTestConstantClosedFormTolerance);
		failures    += testCheck("closed form variance, iid N(0,1)", moments.variance, 1.0 - 1.0 / kTestConstantPi, kTestConstantClosedFormTolerance);
		failures    += testCheck("closed form tightness, iid N(0,1)", moments.tightness, 0.5, kTestConstantClosedFormTolerance);
	}

	{
		/*
		 *	mu 3 sigma 2 vs mu 1 sigma 1, rho 0: theta = sqrt(5), alpha = 2 / sqrt(5).
		 */
		const double                theta       = sqrt(5.0);
		const double                alpha       = 2.0 / theta;
		const double                tightness   = 0.5 * erfc(-alpha / sqrt(2.0));
		const double                density     = exp(-0.5 * alpha * alpha) / sqrt(2.0 * kTestConstantPi);
		const double                mean        = 3.0 * tightness + 1.0 * (1.0 - tightness) + theta * density;
		const double                second      = 13.0 * tightness + 2.0 * (1.0 - tightness) + 4.0 * theta * density;
		const UxHwSstaMaxMoments    moments     = uxHwSstaMaxClarkMoments(3.0, 4.0, 1.0, 1.0, 5.0);

		failures    += testCheck("closed form mean, N(3,2^2) vs N(1,1)", moments.mean, mean, kTestConstantClosedFormTolerance);
		failures    += testCheck("closed form variance, N(3,2^2) vs N(1,1)", moments.variance, second - mean * mean, kTestConstantClosedFormTolerance);
	}

	{
		const UxHwSstaMaxMoments degenerate = uxHwSstaMaxClarkMoments(2.0, 0.5, 1.0, 0.5, 0.0);

		failures    += testCheck("theta = 0: mean of the larger-mean input", degenerate.mean, 2.0, 0.0);
		failures    += testCheck("theta = 0: its variance", degenerate.variance, 0.5, 0.0);
		failures    += testCheck("theta = 0: degenerate flag", degenerate.isDegenerate, 1.0, 0.0);
	}

	for (size_t ii = 0; ii < sizeof(cases) / sizeof(cases[0]); ii++)
	{
		failures += testMonteCarlo(&cases[ii]);
	}

	failures    += testRecords();
	failures    += testLognormalVersion3();
	failures    += testSparseVersion4();
	failures    += testLowVoltageVersion5();
	failures    += testVersion6();

	{
		int mismatches = 0;

		for (int ii = 0; ii < kTestConstantDraws; ii++)
		{
			const double    a       = UxHwDoubleGaussDist(10.0, 1.0);
			const double    b       = UxHwDoubleGaussDist(10.2, 1.5);
			const double    exact   = fmax(a, b);

			mismatches  += (uxHwSstaMax(kUxHwSstaMaxFormParticle, a, b) != exact);
			mismatches  += (uxHwSstaMax(kUxHwSstaMaxFormClark, a, b) != exact);
			mismatches  += (uxHwSstaMax(kUxHwSstaMaxFormCanonical, a, b) != exact);
		}

		failures += testCheck("compat (samples): every form is the exact max", mismatches, 0.0, 0.0);
	}

	printf("%s: %d failure(s)\n", failures ? "FAILED" : "PASSED", failures);

	return failures ? EXIT_FAILURE : EXIT_SUCCESS;
}
