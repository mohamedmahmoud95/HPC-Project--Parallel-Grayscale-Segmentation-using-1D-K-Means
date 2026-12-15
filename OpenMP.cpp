#include "KMeansOpenMP.h"
#include <omp.h>
#include "KMeansCommon.h"
#include <cmath>
#include <algorithm>
#pragma unmanaged
using namespace std;
// Runs K-Means for ONE value of k (the iterations depend on each other, so only
// the work inside one iteration is parallel). Returns the number of iterations.
int kmeansOpenMP(const int* input, int size, int blocks, int k, int minValue, int maxValue,
	double* centroids, long long* sums, long long* counts)
{
	initCentroids(centroids, k, minValue, maxValue);

	int iterations = 0;

	while (iterations < MAX_ITERATIONS)
	{
		for (int c = 0; c < k; c++)
		{
			sums[c] = 0;
			counts[c] = 0;
		}

		// Assignment (parallel)
#pragma omp parallel
		{
			// Private to each thread (declared inside the parallel region)
			long long localSums[MAX_K] = { 0 };
			long long localCounts[MAX_K] = { 0 };

#pragma omp for schedule(dynamic) nowait
			for (int b = 0; b < blocks; b++)
			{
				int begin = b * BLOCK_SIZE;
				assignPixels(input, begin, blockEnd(begin, size), centroids, k,
					localSums, localCounts);
			}

			// Merge this thread's results, one thread at a time
#pragma omp critical
			{
				for (int c = 0; c < k; c++)
				{
					sums[c] += localSums[c];
					counts[c] += localCounts[c];
				}
			}
		}   // implicit barrier: all threads finish before the update

		// Update: only k values, too small to be worth parallelizing
		double maxShift = updateCentroids(centroids, sums, counts, k);
		iterations++;

		if (maxShift < EPSILON)
			break;
	}
	return iterations;
}

bool openmp(const int* input, int* output, int size, int& k,
	double* centroids, int& iterations)
{
	int blocks = (size - 1) / BLOCK_SIZE + 1;

	// Step 1: find the intensity range in parallel
	int minValue = input[0];
	int maxValue = input[0];

#pragma omp parallel
	{
		int localMin = input[0];
		int localMax = input[0];

#pragma omp for schedule(dynamic) nowait
		for (int b = 0; b < blocks; b++)
		{
			int begin = b * BLOCK_SIZE;
			findRange(input, begin, blockEnd(begin, size), localMin, localMax);
		}

#pragma omp critical
		{
			if (localMin < minValue) minValue = localMin;
			if (localMax > maxValue) maxValue = localMax;
		}
	}

	// Step 2: K-Means (fixed K, or automatic K)
	long long sums[MAX_K];
	long long counts[MAX_K];
	iterations = 0;

	if (k > 0)
	{
		iterations = kmeansOpenMP(input, size, blocks, k, minValue, maxValue,
			centroids, sums, counts);
	}
	else
	{
		long long total = 0, totalSquares = 0;

#pragma omp parallel
		{
			long long localTotal = 0, localSquares = 0;

#pragma omp for schedule(dynamic) nowait
			for (int b = 0; b < blocks; b++)
			{
				int begin = b * BLOCK_SIZE;
				sumPixels(input, begin, blockEnd(begin, size), localTotal, localSquares);
			}

#pragma omp critical
			{
				total += localTotal;
				totalSquares += localSquares;
			}
		}

		double errorOne = singleClusterError(total, totalSquares, size);

		int firstK, lastK;
		autoKRange(minValue, maxValue, firstK, lastK);

		double previousCentroids[MAX_K];
		double previousError = 0.0;
		int previousK = 0;

		for (int tryK = firstK; tryK <= lastK; tryK++)
		{
			iterations += kmeansOpenMP(input, size, blocks, tryK, minValue, maxValue, centroids, sums, counts);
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

	// Step 3: build the output image (each thread writes different pixels)
#pragma omp parallel for schedule(dynamic)
	for (int b = 0; b < blocks; b++)
	{
		int begin = b * BLOCK_SIZE;
		writeOutput(input, output, begin, blockEnd(begin, size), centroids, k);
	}

	return true;
}

int kmeansOpenMPRGB(const int* input, int size, int blocks, int k,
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

#pragma omp parallel
		{
			// Private to each thread
			long long localSums[CHANNELS * MAX_K] = { 0 };
			long long localCounts[MAX_K] = { 0 };

#pragma omp for schedule(dynamic) nowait
			for (int b = 0; b < blocks; b++)
			{
				int begin = b * BLOCK_SIZE;
				assignPixelsRGB(input, begin, blockEnd(begin, size), centroids, k,
					localSums, localCounts);
			}

			// Merge this thread's results, one thread at a time
#pragma omp critical
			{
				for (int c = 0; c < k; c++)
				{
					sums[c * CHANNELS] += localSums[c * CHANNELS];
					sums[c * CHANNELS + 1] += localSums[c * CHANNELS + 1];
					sums[c * CHANNELS + 2] += localSums[c * CHANNELS + 2];
					counts[c] += localCounts[c];
				}
			}
		}   // implicit barrier

		double maxShift = updateCentroidsRGB(centroids, sums, counts, k);
		iterations++;

		if (maxShift < EPSILON)
			break;
	}
	return iterations;
}

bool openmpRGB(const int* input, int* output, int size, int& k,
	double* centroids, int& iterations)
{
	int blocks = (size - 1) / BLOCK_SIZE + 1;

	// Step 1: color histogram in parallel (each thread fills its own, then they are added)
	long long binCounts[HIST_BINS] = { 0 };
	long long binSums[HIST_BINS * CHANNELS] = { 0 };

#pragma omp parallel
	{
		long long localCounts[HIST_BINS] = { 0 };
		long long localSums[HIST_BINS * CHANNELS] = { 0 };

#pragma omp for schedule(dynamic) nowait
		for (int b = 0; b < blocks; b++)
		{
			int begin = b * BLOCK_SIZE;
			histogramRGB(input, begin, blockEnd(begin, size), localCounts, localSums);
		}

#pragma omp critical
		{
			for (int i = 0; i < HIST_BINS; i++)
				binCounts[i] += localCounts[i];

			for (int i = 0; i < HIST_BINS * CHANNELS; i++)
				binSums[i] += localSums[i];
		}
	}

	// Step 2: K-Means (fixed K, or automatic K)
	long long sums[CHANNELS * MAX_K];
	long long counts[MAX_K];
	iterations = 0;

	if (k > 0)
	{
		iterations = kmeansOpenMPRGB(input, size, blocks, k, binCounts, binSums,
			centroids, sums, counts);
	}
	else
	{
		// Range of each channel (to detect a single-color image)
		int minRGB[3] = { (input[0] >> 16) & 255, (input[0] >> 8) & 255, input[0] & 255 };
		int maxRGB[3] = { minRGB[0], minRGB[1], minRGB[2] };

		long long total[3] = { 0, 0, 0 };
		long long totalSquares = 0;

#pragma omp parallel
		{
			int localMin[3] = { minRGB[0], minRGB[1], minRGB[2] };
			int localMax[3] = { maxRGB[0], maxRGB[1], maxRGB[2] };
			long long localTotal[3] = { 0, 0, 0 };
			long long localSquares = 0;

#pragma omp for schedule(dynamic) nowait
			for (int b = 0; b < blocks; b++)
			{
				int begin = b * BLOCK_SIZE;
				int end = blockEnd(begin, size);

				findRangeRGB(input, begin, end, localMin, localMax);
				sumPixelsRGB(input, begin, end, localTotal, localSquares);
			}

#pragma omp critical
			{
				for (int ch = 0; ch < CHANNELS; ch++)
				{
					if (localMin[ch] < minRGB[ch]) minRGB[ch] = localMin[ch];
					if (localMax[ch] > maxRGB[ch]) maxRGB[ch] = localMax[ch];
					total[ch] += localTotal[ch];
				}
				totalSquares += localSquares;
			}
		}

		double errorOne = singleClusterErrorRGB(total, totalSquares, size);

		int firstK, lastK;
		autoKRangeRGB(minRGB, maxRGB, firstK, lastK);

		double previousCentroids[CHANNELS * MAX_K];
		double previousError = 0.0;
		int previousK = 0;

		for (int tryK = firstK; tryK <= lastK; tryK++)
		{
			iterations += kmeansOpenMPRGB(input, size, blocks, tryK, binCounts, binSums,
				centroids, sums, counts);
			double error = clusterErrorRGB(totalSquares, sums, counts, tryK);

			if (previousK > 0 && !extraClusterHelps(previousError, error, errorOne))
			{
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

	// Step 3: build the output image
#pragma omp parallel for schedule(dynamic)
	for (int b = 0; b < blocks; b++)
	{
		int begin = b * BLOCK_SIZE;
		writeOutputRGB(input, output, begin, blockEnd(begin, size), centroids, k);
	}

	return true;
}

