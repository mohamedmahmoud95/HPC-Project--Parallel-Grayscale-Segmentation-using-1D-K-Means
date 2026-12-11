#include <stdio.h>
#include <stdlib.h>
#include "utils.h"
#include <omp.h>

int main(int argc, char** argv)
{
    if (argc < 5) {
        printf("usage: %s <input image> <output.png> <K> <threads>\n", argv[0]);
        return 1;
    }

    const char* inputPath = argv[1];
    const char* outputPath = argv[2];
    int k = atoi(argv[3]);
    if (k < 1 || k > MAX_K) {
        printf("K must be between 1 and %d\n", MAX_K);
        return 1;
    }

    int threads = atoi(argv[4]);
    if (threads < 1) {
        printf("threads must be at least 1\n");
        return 1;
    }
    omp_set_num_threads(threads);

    int width, height;
    unsigned char* rgb = load_rgb(inputPath, &width, &height);
    if (rgb == NULL) {
        printf("could not read %s\n", inputPath);
        return 1;
    }
    long n = (long)width * height;

    unsigned char* gray = (unsigned char*)malloc(n);
    // calloc fills it with zeros, so every pixel starts in cluster 0
    unsigned char* label = (unsigned char*)calloc(n, 1);
    unsigned char* result = (unsigned char*)malloc(n);

    // only the computation is timed, not reading/writing the image
    double start = omp_get_wtime();
    int lo = 255, hi = 0;
    #pragma omp parallel for schedule(static) reduction(min : lo) reduction(max : hi)
    for (long i = 0; i < n; i++) {
        gray[i] = to_gray(rgb[3 * i], rgb[3 * i + 1], rgb[3 * i + 2]);
        if (gray[i] < lo) lo = gray[i];
        if (gray[i] > hi) hi = gray[i];
    }

    double centroid[MAX_K];
    long long sum[MAX_K];
    long count[MAX_K];

    init_centroids(centroid, k, lo, hi);

    int iterations = 0;
    while (iterations < MAX_ITERATIONS) {
        iterations++;

        for (int j = 0; j < k; j++) {
            sum[j] = 0;
            count[j] = 0;
        }
        long changed = 0;

        // assignment: every pixel goes to its closest centroid
        #pragma omp parallel
        {
            // each thread adds into its own arrays first, so threads never
            // write the shared sum/count at the same time
            long long localSum[MAX_K] = {0};
            long localCount[MAX_K] = {0};

            #pragma omp for schedule(static) reduction(+ : changed)
            for (long i = 0; i < n; i++) {
                int best = nearest_centroid(centroid, k, gray[i]);
                if (best != label[i]) {
                    label[i] = best;
                    changed++;
                }
                localSum[best] += gray[i];
                localCount[best]++;
            }

            // merge: only k additions per thread, one thread at a time
            #pragma omp critical
            {
                for (int j = 0; j < k; j++) {
                    sum[j] += localSum[j];
                    count[j] += localCount[j];
                }
            }
        }

        // update: each centroid becomes the mean of its pixels
        // (an empty cluster keeps its old centroid)
        for (int j = 0; j < k; j++)
            if (count[j] > 0)
                centroid[j] = (double)sum[j] / count[j];

        // no pixel moved -> centroids won't move either, so we're done
        if (changed == 0 && iterations > 1)
            break;
    }

    // replace every pixel with the mean of its cluster
    #pragma omp parallel for schedule(static)
    for (long i = 0; i < n; i++)
        result[i] = (unsigned char)(centroid[label[i]] + 0.5);

    double end = omp_get_wtime();
    double ms = (end - start) * 1000;

    printf("Image      : %s (%d x %d = %ld pixels)\n", inputPath, width, height, n);
    printf("Range      : darkest = %d, brightest = %d\n", lo, hi);
    printf("K          : %d\n", k);
    printf("Threads    : %d\n", threads);
    printf("Iterations : %d\n", iterations);
    printf("Centroids  :");

    for (int j = 0; j < k; j++)
        printf(" %.2f", centroid[j]);
    printf("\n");
    
    printf("Time       : %.3f ms\n", ms);


    if (!save_gray(outputPath, result, width, height))
        printf("could not write %s\n", outputPath);

    stbi_image_free(rgb);
    free(gray);
    free(label);
    free(result);

    return 0;
}
