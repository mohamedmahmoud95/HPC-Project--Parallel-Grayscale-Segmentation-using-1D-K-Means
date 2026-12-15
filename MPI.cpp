#include "KMeansMPI.h"
#include <mpi.h>
#include "KMeansCommon.h"
#include <cmath>
#include <algorithm>
#pragma unmanaged
using namespace std;
// Runs K-Means for ONE value of k on this process's pixels. Returns the iterations.
int kmeansMPI(const int* localInput, int localSize, int k, int minValue, int maxValue,
	double* centroids, long long* sums, long long* counts)
{
	long long localSums[MAX_K];
	long long localCounts[MAX_K];

	// Every process computes the same starting means
	initCentroids(centroids, k, minValue, maxValue);

	int iterations = 0;

	while (iterations < MAX_ITERATIONS)
	{
		for (int c = 0; c < k; c++)
		{
			localSums[c] = 0;
			localCounts[c] = 0;
		}

		assignPixels(localInput, 0, localSize, centroids, k, localSums, localCounts);

		// Add up the results of all processes. Everyone receives the totals, so
		// everyone computes the same means and makes the same stop decision.
		MPI_Allreduce(localSums, sums, k, MPI_LONG_LONG, MPI_SUM, MPI_COMM_WORLD);
		MPI_Allreduce(localCounts, counts, k, MPI_LONG_LONG, MPI_SUM, MPI_COMM_WORLD);

		double maxShift = updateCentroids(centroids, sums, counts, k);
		iterations++;

		if (maxShift < EPSILON)
			break;
	}
	return iterations;
}

bool mpi(const int* input, int* output, int size, int& k,
	double* centroids, int& iterations)
{
	int rank = 0, procs = 1;
	MPI_Comm_rank(MPI_COMM_WORLD, &rank);
	MPI_Comm_size(MPI_COMM_WORLD, &procs);

	// Start all processes together
	MPI_Barrier(MPI_COMM_WORLD);

	// Split the pixels as evenly as possible (the first "extra" processes get one more)
	int* partSizes = new int[procs];
	int* partStarts = new int[procs];
	int base = size / procs;
	int extra = size % procs;
	int offset = 0;

	for (int p = 0; p < procs; p++)
	{
		partSizes[p] = base + (p < extra ? 1 : 0);
		partStarts[p] = offset;
		offset += partSizes[p];
	}

	int localSize = partSizes[rank];
	int* localInput = new int[localSize + 1];     // +1 so it is never size 0
	int* localOutput = new int[localSize + 1];

	// Step 1: distribute the pixels
	MPI_Scatterv(const_cast<int*>(input), partSizes, partStarts, MPI_INT,
		localInput, localSize, MPI_INT, 0, MPI_COMM_WORLD);

	// Step 2: global intensity range (a process with no pixels sends neutral values)
	int localMin = 1 << 30;
	int localMax = -(1 << 30);
	findRange(localInput, 0, localSize, localMin, localMax);

	int minValue = 0, maxValue = 0;
	MPI_Allreduce(&localMin, &minValue, 1, MPI_INT, MPI_MIN, MPI_COMM_WORLD);
	MPI_Allreduce(&localMax, &maxValue, 1, MPI_INT, MPI_MAX, MPI_COMM_WORLD);

	// Step 3: K-Means (fixed K, or automatic K)
	long long sums[MAX_K];
	long long counts[MAX_K];
	iterations = 0;

	if (k > 0)
	{
		iterations = kmeansMPI(localInput, localSize, k, minValue, maxValue,
			centroids, sums, counts);
	}
	else
	{
		// Sum and sum of squares of ALL pixels: [0] = sum, [1] = sum of squares
		long long localTotals[2] = { 0, 0 };
		long long totals[2] = { 0, 0 };
		sumPixels(localInput, 0, localSize, localTotals[0], localTotals[1]);
		MPI_Allreduce(localTotals, totals, 2, MPI_LONG_LONG, MPI_SUM, MPI_COMM_WORLD);

		double errorOne = singleClusterError(totals[0], totals[1], size);

		int firstK, lastK;
		autoKRange(minValue, maxValue, firstK, lastK);

		double previousCentroids[MAX_K];
		double previousError = 0.0;
		int previousK = 0;

		for (int tryK = firstK; tryK <= lastK; tryK++)
		{
			iterations += kmeansMPI(localInput, localSize, tryK, minValue, maxValue, centroids, sums, counts);
			double error = clusterError(totals[1], sums, counts, tryK);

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

	// Step 4 and 5: build the output for our part, then collect all parts at the root
	writeOutput(localInput, localOutput, 0, localSize, centroids, k);

	MPI_Gatherv(localOutput, localSize, MPI_INT,
		output, partSizes, partStarts, MPI_INT, 0, MPI_COMM_WORLD);

	delete[] partSizes;
	delete[] partStarts;
	delete[] localInput;
	delete[] localOutput;

	return true;
}

int kmeansMPIRGB(const int* localInput, int localSize, int k,
	const long long* binCounts, const long long* binSums,
	double* centroids, long long* sums, long long* counts)
{
	long long localSums[CHANNELS * MAX_K];
	long long localCounts[MAX_K];

	// Every process computes the same starting means (same histogram, same code)
	initCentroidsRGB(centroids, k, binCounts, binSums);

	int iterations = 0;

	while (iterations < MAX_ITERATIONS)
	{
		for (int c = 0; c < k; c++)
		{
			localSums[c * CHANNELS] = 0;
			localSums[c * CHANNELS + 1] = 0;
			localSums[c * CHANNELS + 2] = 0;
			localCounts[c] = 0;
		}

		assignPixelsRGB(localInput, 0, localSize, centroids, k, localSums, localCounts);

		// Add up the results of all processes: everyone gets the same totals
		MPI_Allreduce(localSums, sums, k * CHANNELS, MPI_LONG_LONG, MPI_SUM, MPI_COMM_WORLD);
		MPI_Allreduce(localCounts, counts, k, MPI_LONG_LONG, MPI_SUM, MPI_COMM_WORLD);

		double maxShift = updateCentroidsRGB(centroids, sums, counts, k);
		iterations++;

		if (maxShift < EPSILON)
			break;
	}
	return iterations;
}

bool mpiRGB(const int* input, int* output, int size, int& k,
	double* centroids, int& iterations)
{
	int rank = 0, procs = 1;
	MPI_Comm_rank(MPI_COMM_WORLD, &rank);
	MPI_Comm_size(MPI_COMM_WORLD, &procs);

	// Start all processes together
	MPI_Barrier(MPI_COMM_WORLD);

	// Split the pixels as evenly as possible
	int* partSizes = new int[procs];
	int* partStarts = new int[procs];
	int base = size / procs;
	int extra = size % procs;
	int offset = 0;

	for (int p = 0; p < procs; p++)
	{
		partSizes[p] = base + (p < extra ? 1 : 0);
		partStarts[p] = offset;
		offset += partSizes[p];
	}

	int localSize = partSizes[rank];
	int* localInput = new int[localSize + 1];
	int* localOutput = new int[localSize + 1];

	// Step 1: distribute the pixels
	MPI_Scatterv(const_cast<int*>(input), partSizes, partStarts, MPI_INT,
		localInput, localSize, MPI_INT, 0, MPI_COMM_WORLD);

	// Step 2: color histogram of ALL pixels (every process gets the same one)
	long long localBinCounts[HIST_BINS] = { 0 };
	long long localBinSums[HIST_BINS * CHANNELS] = { 0 };
	long long binCounts[HIST_BINS];
	long long binSums[HIST_BINS * CHANNELS];

	histogramRGB(localInput, 0, localSize, localBinCounts, localBinSums);
	MPI_Allreduce(localBinCounts, binCounts, HIST_BINS, MPI_LONG_LONG, MPI_SUM, MPI_COMM_WORLD);
	MPI_Allreduce(localBinSums, binSums, HIST_BINS * CHANNELS, MPI_LONG_LONG, MPI_SUM, MPI_COMM_WORLD);

	// Step 3: K-Means (fixed K, or automatic K)
	long long sums[CHANNELS * MAX_K];
	long long counts[MAX_K];
	iterations = 0;

	if (k > 0)
	{
		iterations = kmeansMPIRGB(localInput, localSize, k, binCounts, binSums,
			centroids, sums, counts);
	}
	else
	{
		// Global range of each channel (a process with no pixels sends neutral values)
		int localMin[3] = { 1 << 30, 1 << 30, 1 << 30 };
		int localMax[3] = { -(1 << 30), -(1 << 30), -(1 << 30) };
		findRangeRGB(localInput, 0, localSize, localMin, localMax);

		int minRGB[3] = { 0, 0, 0 };
		int maxRGB[3] = { 0, 0, 0 };
		MPI_Allreduce(localMin, minRGB, CHANNELS, MPI_INT, MPI_MIN, MPI_COMM_WORLD);
		MPI_Allreduce(localMax, maxRGB, CHANNELS, MPI_INT, MPI_MAX, MPI_COMM_WORLD);

		// [0..2] = red/green/blue sums of ALL pixels, [3] = sum of squares
		long long localTotals[4] = { 0, 0, 0, 0 };
		long long totals[4] = { 0, 0, 0, 0 };
		sumPixelsRGB(localInput, 0, localSize, localTotals, localTotals[3]);
		MPI_Allreduce(localTotals, totals, 4, MPI_LONG_LONG, MPI_SUM, MPI_COMM_WORLD);

		double errorOne = singleClusterErrorRGB(totals, totals[3], size);

		int firstK, lastK;
		autoKRangeRGB(minRGB, maxRGB, firstK, lastK);

		double previousCentroids[CHANNELS * MAX_K];
		double previousError = 0.0;
		int previousK = 0;

		for (int tryK = firstK; tryK <= lastK; tryK++)
		{
			iterations += kmeansMPIRGB(localInput, localSize, tryK, binCounts, binSums,
				centroids, sums, counts);
			double error = clusterErrorRGB(totals[3], sums, counts, tryK);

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

	// Step 4 and 5: build the output for our part, then collect all parts at the root
	writeOutputRGB(localInput, localOutput, 0, localSize, centroids, k);

	MPI_Gatherv(localOutput, localSize, MPI_INT,
		output, partSizes, partStarts, MPI_INT, 0, MPI_COMM_WORLD);

	delete[] partSizes;
	delete[] partStarts;
	delete[] localInput;
	delete[] localOutput;

	return true;
}

