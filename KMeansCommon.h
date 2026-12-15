#pragma once
#pragma managed(push, off)
#include "Config.h"
void initCentroids(double* centroids, int k, int minValue, int maxValue);
int nearestCentroid(int pixel, const double* centroids, int k);
double updateCentroids(double* centroids, const long long* sums, const long long* counts, int k);
__declspec(noinline) void findRange(const int* input, int begin, int end,
	int& minValue, int& maxValue);
__declspec(noinline) void assignPixels(const int* input, int begin, int end,
	const double* centroids, int k, long long* sums, long long* counts);
__declspec(noinline) void writeOutput(const int* input, int* output, int begin, int end,
	const double* centroids, int k);
__declspec(noinline) void sumPixels(const int* input, int begin, int end,
	long long& sum, long long& sumSquares);
double singleClusterError(long long sum, long long sumSquares, int size);
double clusterError(long long sumSquares, const long long* sums, const long long* counts, int k);
void autoKRange(int minValue, int maxValue, int& firstK, int& lastK);
bool extraClusterHelps(double previousError, double error, double errorWithOneCluster);
void copyCentroids(double* destination, const double* source, int k);
__declspec(noinline) void findRangeRGB(const int* input, int begin, int end,
	int* minRGB, int* maxRGB);
__declspec(noinline) void histogramRGB(const int* input, int begin, int end,
	long long* counts, long long* sums);
void initCentroidsRGB(double* centroids, int k, const long long* binCounts, const long long* binSums);
int nearestCentroidRGB(int pixel, const double* centroids, int k);
__declspec(noinline) void assignPixelsRGB(const int* input, int begin, int end,
	const double* centroids, int k, long long* sums, long long* counts);
__declspec(noinline) void writeOutputRGB(const int* input, int* output, int begin, int end,
	const double* centroids, int k);
double updateCentroidsRGB(double* centroids, const long long* sums, const long long* counts, int k);
__declspec(noinline) void sumPixelsRGB(const int* input, int begin, int end,
	long long* total, long long& sumSquares);
double singleClusterErrorRGB(const long long* total, long long sumSquares, int size);
double clusterErrorRGB(long long sumSquares, const long long* sums, const long long* counts, int k);
void autoKRangeRGB(const int* minRGB, const int* maxRGB, int& firstK, int& lastK);
int blockEnd(int begin, int size);
#pragma managed(pop)
