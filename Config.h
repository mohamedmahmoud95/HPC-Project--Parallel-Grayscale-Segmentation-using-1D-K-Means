#pragma once
const int MAX_K = 256;              // grayscale has only 256 possible values
const int MAX_ITERATIONS = 100;
const double EPSILON = 0.0001;      // stop when no centroid moves more than this
const int AUTO_MAX_K = 8;
const double AUTO_MIN_IMPROVEMENT = 0.02;   // 2% of the single-cluster error
const int BLOCK_SIZE = 16384;       // pixels per block
const int CHANNELS = 3;
const int HIST_BINS = 512;          // 8 x 8 x 8 boxes: the top 3 bits of each channel
const int BENCHMARK_RUNS = 5;
