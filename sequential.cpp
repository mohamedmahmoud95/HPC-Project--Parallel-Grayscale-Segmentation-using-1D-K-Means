#include <stdio.h>
#include <stdlib.h>
#include "utils.h"

int main(int argc, char** argv)
{
    if (argc < 4) {
        printf("usage: %s <input image> <output.png> <K>\n", argv[0]);
        return 1;
    }

    const char* inputPath = argv[1];
    const char* outputPath = argv[2];
    int k = atoi(argv[3]);
    if (k < 1 || k > MAX_K) {
        printf("K must be between 1 and %d\n", MAX_K);
        return 1;
    }
    int width, height;
    unsigned char* rgb = load_rgb(inputPath, &width, &height);
    if (rgb == NULL) {
        printf("could not read %s\n", inputPath);
        return 1;
    }
    long n = (long)width * height;

    unsigned char* gray = (unsigned char*)malloc(n);

    int lo = 255, hi = 0;
    for (long i = 0; i < n; i++) {
        gray[i] = to_gray(rgb[3 * i], rgb[3 * i + 1], rgb[3 * i + 2]);
        if (gray[i] < lo) lo = gray[i];
        if (gray[i] > hi) hi = gray[i];
    }

    printf("Image : %s (%d x %d = %ld pixels)\n", inputPath, width, height, n);

    printf("Range : darkest = %d, brightest = %d\n", lo, hi);

    double centroid[MAX_K];
    long long sum[MAX_K];
    long count[MAX_K];

    init_centroids(centroid, k, lo, hi);

    printf("Start:");
    for (int j = 0; j < k; j++)
        printf(" %.2f", centroid[j]);
    printf("\n");

    unsigned char* label = (unsigned char*)malloc(n);

    for (int j = 0; j < k; j++) {
        sum[j] = 0;
        count[j] = 0;
    }

    // assignment: every pixel goes to its closest centroid
    for (long i = 0; i < n; i++) {
        int best = nearest_centroid(centroid, k, gray[i]);
        label[i] = best;
        sum[best] += gray[i];
        count[best]++;
    }

    // update: each centroid becomes the mean of its pixels
    // (an empty cluster keeps its old centroid)
    for (int j = 0; j < k; j++)
        if (count[j] > 0)
            centroid[j] = (double)sum[j] / count[j];

    printf("After:");
    for (int j = 0; j < k; j++)
        printf(" %.2f", centroid[j]);
    printf("\n");

    long total = 0;
    printf("Count:");
    for (int j = 0; j < k; j++) {
        printf(" %ld", count[j]);
        total += count[j];
    }
    printf("  (total %ld, should be %ld)\n", total, n);

    if (!save_gray(outputPath, gray, width, height))
        printf("could not write %s\n", outputPath);

    stbi_image_free(rgb);
    free(gray);
    free(label);

    return 0;
}
