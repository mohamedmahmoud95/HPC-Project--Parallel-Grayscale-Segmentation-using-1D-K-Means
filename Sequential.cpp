#include "Sequential.h"
#include "KMeansCommon.h"
#include <cmath>
#include <algorithm>
#pragma unmanaged
using namespace std;
// Runs K-Means for ONE value of k and returns its number of iterations.
// sums/counts keep the totals of the last iteration.
int kmeansSequential(const int* input, int size, int k, int minValue, int maxValue,
	double* centroids, long long* sums, long long* counts)
{
	initCentroids(centroids, k, minValue, maxValue);

	int iterations = 0;

	// Repeat "assign + update" until the centroids stop moving
	while (iterations < MAX_ITERATIONS)
	{
		for (int c = 0; c < k; c++)
		{
			sums[c] = 0;
			counts[c] = 0;
		}

		assignPixels(input, 0, size, centroids, k, sums, counts);

		// Update: recompute the means
		double maxShift = updateCentroids(centroids, sums, counts, k);
		iterations++;

		if (maxShift < EPSILON)
			break;
	}
	return iterations;
}

bool sequential(const int* input, int* output, int size, int& k,
	double* centroids, int& iterations)
{
	// Step 1: find the intensity range
	int minValue = input[0];
	int maxValue = input[0];

	findRange(input, 0, size, minValue, maxValue);

	// Step 2: K-Means (fixed K, or automatic K)
	long long sums[MAX_K];
	long long counts[MAX_K];
	iterations = 0;

	if (k > 0)
	{
		iterations = kmeansSequential(input, size, k, minValue, maxValue, centroids, sums, counts);
	}
	else
	{
		long long total = 0, totalSquares = 0;
		sumPixels(input, 0, size, total, totalSquares);
		double errorOne = singleClusterError(total, totalSquares, size);

		int firstK, lastK;
		autoKRange(minValue, maxValue, firstK, lastK);

		double previousCentroids[MAX_K];
		double previousError = 0.0;
		int previousK = 0;

		for (int tryK = firstK; tryK <= lastK; tryK++)
		{
			iterations += kmeansSequential(input, size, tryK, minValue, maxValue, centroids, sums, counts);
			double error = clusterError(totalSquares, sums, counts, tryK);

			if (previousK > 0 && !extraClusterHelps(previousError, error, errorOne))
			{
				// The last cluster did not help: go back to the previous K
				k = previousK;
				copyCentroids(centroids, previousCentroids, previousK);
				break;
			}

			k = tryK;
			previousK = tryK;
			previousError = error;
			copyCentroids(previousCentroids, centroids, tryK);
		}
	}

	// Step 3: build the segmented image
	writeOutput(input, output, 0, size, centroids, k);

	return true;
}

int kmeansSequentialRGB(const int* input, int size, int k,
	const long long* binCounts, const long long* binSums,
	double* centroids, long long* sums, long long* counts)
{
	initCentroidsRGB(centroids, k, binCounts, binSums);

	int iterations = 0;

	while (iterations < MAX_ITERATIONS)
	{
		for (int c = 0; c < k; c++)
		{
			sums[c * CHANNELS] = 0;
			sums[c * CHANNELS + 1] = 0;
			sums[c * CHANNELS + 2] = 0;
			counts[c] = 0;
		}

		assignPixelsRGB(input, 0, size, centroids, k, sums, counts);

		double maxShift = updateCentroidsRGB(centroids, sums, counts, k);
		iterations++;

		if (maxShift < EPSILON)
			break;
	}
	return iterations;
}

bool sequentialRGB(const int* input, int* output, int size, int& k,
	double* centroids, int& iterations)
{
	// Step 1: color histogram (used for the fixed starting means)
	long long binCounts[HIST_BINS] = { 0 };
	long long binSums[HIST_BINS * CHANNELS] = { 0 };

	histogramRGB(input, 0, size, binCounts, binSums);

	// Step 2: K-Means (fixed K, or automatic K)
	long long sums[CHANNELS * MAX_K];
	long long counts[MAX_K];
	iterations = 0;

	if (k > 0)
	{
		iterations = kmeansSequentialRGB(input, size, k, binCounts, binSums,
			centroids, sums, counts);
	}
	else
	{
		int minRGB[3] = { (input[0] >> 16) & 255, (input[0] >> 8) & 255, input[0] & 255 };
		int maxRGB[3] = { minRGB[0], minRGB[1], minRGB[2] };
		findRangeRGB(input, 0, size, minRGB, maxRGB);

		long long total[3] = { 0, 0, 0 };
		long long totalSquares = 0;
		sumPixelsRGB(input, 0, size, total, totalSquares);
		double errorOne = singleClusterErrorRGB(total, totalSquares, size);

		int firstK, lastK;
		autoKRangeRGB(minRGB, maxRGB, firstK, lastK);

		double previousCentroids[CHANNELS * MAX_K];
		double previousError = 0.0;
		int previousK = 0;

		for (int tryK = firstK; tryK <= lastK; tryK++)
		{
			iterations += kmeansSequentialRGB(input, size, tryK, binCounts, binSums,
				centroids, sums, counts);
			double error = clusterErrorRGB(totalSquares, sums, counts, tryK);

			if (previousK > 0 && !extraClusterHelps(previousError, error, errorOne))
			{
				// The last cluster did not help: go back to the previous K
				k = previousK;
				copyCentroids(centroids, previousCentroids, previousK * CHANNELS);
				break;
			}

			k = tryK;
			previousK = tryK;
			previousError = error;
			copyCentroids(previousCentroids, centroids, tryK * CHANNELS);
		}
	}

	// Step 3: build the segmented image
	writeOutputRGB(input, output, 0, size, centroids, k);

	return true;
}

