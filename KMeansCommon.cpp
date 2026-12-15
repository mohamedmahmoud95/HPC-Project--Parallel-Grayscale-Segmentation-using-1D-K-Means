#include "KMeansCommon.h"
#include <cmath>
#include <algorithm>
#pragma unmanaged
using namespace std;
// Spread the starting centroids evenly between the darkest and brightest pixel.
// No randomness, so every run starts the same way.
void initCentroids(double* centroids, int k, int minValue, int maxValue)
{
	double step = (maxValue - minValue) / (double)k;

	for (int c = 0; c < k; c++)
	{
		centroids[c] = minValue + (c + 0.5) * step;
	}
}

// Return the index of the centroid closest to this pixel.
// On a tie, the lower index wins.
int nearestCentroid(int pixel, const double* centroids, int k)
{
	int best = 0;
	double bestDistance = fabs(pixel - centroids[0]);

	for (int c = 1; c < k; c++)
	{
		double distance = fabs(pixel - centroids[c]);

		if (distance < bestDistance)
		{
			bestDistance = distance;
			best = c;
		}
	}
	return best;
}

// New centroid = mean of its pixels. Returns the largest movement.
double updateCentroids(double* centroids, const long long* sums, const long long* counts, int k)
{
	double maxShift = 0.0;

	for (int c = 0; c < k; c++)
	{
		// An empty cluster keeps its old centroid (avoids division by zero)
		if (counts[c] == 0)
			continue;

		double newCentroid = (double)sums[c] / counts[c];
		double shift = fabs(newCentroid - centroids[c]);

		if (shift > maxShift)
			maxShift = shift;

		centroids[c] = newCentroid;
	}
	return maxShift;
}

// ============================== Core pixel loops =================================
// Each function handles the pixels from index "begin" up to (not including) "end".
// Sequential calls them once for the whole image, and OpenMP calls them once per
// block. noinline makes both versions run the same compiled loops, so the
// comparison between them is fair.

__declspec(noinline) void findRange(const int* input, int begin, int end,
	int& minValue, int& maxValue)
{
	int low = minValue;
	int high = maxValue;

	for (int i = begin; i < end; i++)
	{
		if (input[i] < low) low = input[i];
		if (input[i] > high) high = input[i];
	}

	minValue = low;
	maxValue = high;
}

// Assignment: add each pixel to its nearest cluster
__declspec(noinline) void assignPixels(const int* input, int begin, int end,
	const double* centroids, int k, long long* sums, long long* counts)
{
	for (int i = begin; i < end; i++)
	{
		int cluster = nearestCentroid(input[i], centroids, k);
		sums[cluster] += input[i];
		counts[cluster]++;
	}
}

// Replace each pixel with the (rounded) mean of its cluster
__declspec(noinline) void writeOutput(const int* input, int* output, int begin, int end,
	const double* centroids, int k)
{
	for (int i = begin; i < end; i++)
	{
		int cluster = nearestCentroid(input[i], centroids, k);
		output[i] = (int)(centroids[cluster] + 0.5);
	}
}

// Add the sum and the sum of squares of the pixels from "begin" up to "end"
__declspec(noinline) void sumPixels(const int* input, int begin, int end,
	long long& sum, long long& sumSquares)
{
	long long s = 0;
	long long q = 0;

	for (int i = begin; i < end; i++)
	{
		s += input[i];
		q += (long long)input[i] * input[i];
	}

	sum += s;
	sumSquares += q;
}

// Error with ONE cluster (all pixels around their overall mean)
double singleClusterError(long long sum, long long sumSquares, int size)
{
	return sumSquares - (double)sum * sum / size;
}

// Error with k clusters, from the sums/counts of the last K-Means iteration:
// error = sum of x^2 - sum over clusters of (cluster sum)^2 / (cluster count)
double clusterError(long long sumSquares, const long long* sums, const long long* counts, int k)
{
	double explained = 0.0;

	for (int c = 0; c < k; c++)
	{
		if (counts[c] > 0)
			explained += (double)sums[c] * sums[c] / counts[c];
	}
	return sumSquares - explained;
}

// First and last K to try. A single-color image has only one possible cluster.
void autoKRange(int minValue, int maxValue, int& firstK, int& lastK)
{
	if (minValue == maxValue)
	{
		firstK = 1;
		lastK = 1;
	}
	else
	{
		firstK = 2;
		lastK = AUTO_MAX_K;
	}
}

// Does the last extra cluster reduce the error enough to keep it?
bool extraClusterHelps(double previousError, double error, double errorWithOneCluster)
{
	return previousError - error >= AUTO_MIN_IMPROVEMENT * errorWithOneCluster;
}

void copyCentroids(double* destination, const double* source, int k)
{
	for (int c = 0; c < k; c++)
		destination[c] = source[c];
}

// Visits the pixels from "begin" up to "end" and widens minRGB / maxRGB (3 values each)
__declspec(noinline) void findRangeRGB(const int* input, int begin, int end,
	int* minRGB, int* maxRGB)
{
	int lowR = minRGB[0], lowG = minRGB[1], lowB = minRGB[2];
	int highR = maxRGB[0], highG = maxRGB[1], highB = maxRGB[2];

	for (int i = begin; i < end; i++)
	{
		int r = (input[i] >> 16) & 255;
		int g = (input[i] >> 8) & 255;
		int b = input[i] & 255;

		if (r < lowR) lowR = r;
		if (g < lowG) lowG = g;
		if (b < lowB) lowB = b;
		if (r > highR) highR = r;
		if (g > highG) highG = g;
		if (b > highB) highB = b;
	}

	minRGB[0] = lowR; minRGB[1] = lowG; minRGB[2] = lowB;
	maxRGB[0] = highR; maxRGB[1] = highG; maxRGB[2] = highB;
}

// Add the pixels from "begin" up to "end" to the color histogram:
// counts[box] = number of pixels, sums[box * 3 + channel] = sum of that channel
__declspec(noinline) void histogramRGB(const int* input, int begin, int end,
	long long* counts, long long* sums)
{
	for (int i = begin; i < end; i++)
	{
		int r = (input[i] >> 16) & 255;
		int g = (input[i] >> 8) & 255;
		int b = input[i] & 255;
		int box = ((r >> 5) << 6) | ((g >> 5) << 3) | (b >> 5);

		counts[box]++;
		sums[box * CHANNELS] += r;
		sums[box * CHANNELS + 1] += g;
		sums[box * CHANNELS + 2] += b;
	}
}

// Choose the k fixed starting means from the color histogram (see the comment above)
void initCentroidsRGB(double* centroids, int k, const long long* binCounts, const long long* binSums)
{
	double mean[HIST_BINS * CHANNELS];
	double nearest[HIST_BINS];          // squared distance to the nearest chosen mean

	// Mean color of each box that has pixels
	int crowded = 0;
	for (int b = 0; b < HIST_BINS; b++)
	{
		for (int ch = 0; ch < CHANNELS; ch++)
			mean[b * CHANNELS + ch] = binCounts[b] > 0
			? (double)binSums[b * CHANNELS + ch] / binCounts[b] : 0.0;

		if (binCounts[b] > binCounts[crowded])
			crowded = b;
	}

	// First starting mean: the most crowded box
	int chosen = crowded;

	for (int c = 0; c < k; c++)
	{
		for (int ch = 0; ch < CHANNELS; ch++)
			centroids[c * CHANNELS + ch] = mean[chosen * CHANNELS + ch];

		// Update every box's distance to its nearest chosen mean, and look for the next one
		int next = -1;
		double bestScore = 0.0;

		for (int b = 0; b < HIST_BINS; b++)
		{
			if (binCounts[b] == 0)
				continue;

			double dr = mean[b * CHANNELS] - centroids[c * CHANNELS];
			double dg = mean[b * CHANNELS + 1] - centroids[c * CHANNELS + 1];
			double db = mean[b * CHANNELS + 2] - centroids[c * CHANNELS + 2];
			double distance = dr * dr + dg * dg + db * db;

			if (c == 0 || distance < nearest[b])
				nearest[b] = distance;

			double score = (double)binCounts[b] * nearest[b];
			if (score > bestScore)
			{
				bestScore = score;
				next = b;
			}
		}

		// If every color is already a starting mean, the extra ones repeat the first
		chosen = (next >= 0) ? next : crowded;
	}
}

// Index of the closest centroid (smallest squared 3D distance). On a tie, the lower index wins.
int nearestCentroidRGB(int pixel, const double* centroids, int k)
{
	double r = (pixel >> 16) & 255;
	double g = (pixel >> 8) & 255;
	double b = pixel & 255;

	int best = 0;
	double dr = r - centroids[0];
	double dg = g - centroids[1];
	double db = b - centroids[2];
	double bestDistance = dr * dr + dg * dg + db * db;

	for (int c = 1; c < k; c++)
	{
		dr = r - centroids[c * CHANNELS];
		dg = g - centroids[c * CHANNELS + 1];
		db = b - centroids[c * CHANNELS + 2];

		double distance = dr * dr + dg * dg + db * db;

		if (distance < bestDistance)
		{
			bestDistance = distance;
			best = c;
		}
	}
	return best;
}

// Assignment: add each pixel's red, green and blue to its nearest cluster
__declspec(noinline) void assignPixelsRGB(const int* input, int begin, int end,
	const double* centroids, int k, long long* sums, long long* counts)
{
	for (int i = begin; i < end; i++)
	{
		int cluster = nearestCentroidRGB(input[i], centroids, k);

		sums[cluster * CHANNELS] += (input[i] >> 16) & 255;
		sums[cluster * CHANNELS + 1] += (input[i] >> 8) & 255;
		sums[cluster * CHANNELS + 2] += input[i] & 255;
		counts[cluster]++;
	}
}

// Replace each pixel with the (rounded) mean color of its cluster
__declspec(noinline) void writeOutputRGB(const int* input, int* output, int begin, int end,
	const double* centroids, int k)
{
	for (int i = begin; i < end; i++)
	{
		int cluster = nearestCentroidRGB(input[i], centroids, k);

		int r = (int)(centroids[cluster * CHANNELS] + 0.5);
		int g = (int)(centroids[cluster * CHANNELS + 1] + 0.5);
		int b = (int)(centroids[cluster * CHANNELS + 2] + 0.5);

		output[i] = (r << 16) | (g << 8) | b;
	}
}

// New centroid = mean color of its pixels. Returns the largest change of any channel.
double updateCentroidsRGB(double* centroids, const long long* sums, const long long* counts, int k)
{
	double maxShift = 0.0;

	for (int c = 0; c < k; c++)
	{
		// An empty cluster keeps its old centroid
		if (counts[c] == 0)
			continue;

		for (int ch = 0; ch < CHANNELS; ch++)
		{
			double newValue = (double)sums[c * CHANNELS + ch] / counts[c];
			double shift = fabs(newValue - centroids[c * CHANNELS + ch]);

			if (shift > maxShift)
				maxShift = shift;

			centroids[c * CHANNELS + ch] = newValue;
		}
	}
	return maxShift;
}

// Add to total[0..2] the red/green/blue sums and to sumSquares the sum of r^2 + g^2 + b^2
__declspec(noinline) void sumPixelsRGB(const int* input, int begin, int end,
	long long* total, long long& sumSquares)
{
	long long sr = 0, sg = 0, sb = 0, q = 0;

	for (int i = begin; i < end; i++)
	{
		long long r = (input[i] >> 16) & 255;
		long long g = (input[i] >> 8) & 255;
		long long b = input[i] & 255;

		sr += r;
		sg += g;
		sb += b;
		q += r * r + g * g + b * b;
	}

	total[0] += sr;
	total[1] += sg;
	total[2] += sb;
	sumSquares += q;
}

// Error with ONE cluster (all pixels around the overall mean color)
double singleClusterErrorRGB(const long long* total, long long sumSquares, int size)
{
	double squaredTotals = (double)total[0] * total[0] + (double)total[1] * total[1]
		+ (double)total[2] * total[2];

	return sumSquares - squaredTotals / size;
}

// Error with k clusters, from the sums/counts of the last K-Means iteration
double clusterErrorRGB(long long sumSquares, const long long* sums, const long long* counts, int k)
{
	double explained = 0.0;

	for (int c = 0; c < k; c++)
	{
		if (counts[c] > 0)
		{
			double sr = (double)sums[c * CHANNELS];
			double sg = (double)sums[c * CHANNELS + 1];
			double sb = (double)sums[c * CHANNELS + 2];

			explained += (sr * sr + sg * sg + sb * sb) / counts[c];
		}
	}
	return sumSquares - explained;
}

// A single-color image has only one possible cluster
void autoKRangeRGB(const int* minRGB, const int* maxRGB, int& firstK, int& lastK)
{
	if (minRGB[0] == maxRGB[0] && minRGB[1] == maxRGB[1] && minRGB[2] == maxRGB[2])
	{
		firstK = 1;
		lastK = 1;
	}
	else
	{
		firstK = 2;
		lastK = AUTO_MAX_K;
	}
}

// Index just after the last pixel of the block that starts at "begin"
int blockEnd(int begin, int size)
{
	return (size - begin > BLOCK_SIZE) ? begin + BLOCK_SIZE : size;
}

