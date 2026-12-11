#include <stdio.h>
#include <stdlib.h>
#include "utils.h"

int main(int argc, char** argv)
{
    if (argc < 3) {
        printf("usage: %s <input image> <output.png>\n", argv[0]);
        return 1;
    }

    const char* inputPath = argv[1];
    const char* outputPath = argv[2];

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

    if (!save_gray(outputPath, gray, width, height))
        printf("could not write %s\n", outputPath);

    stbi_image_free(rgb);
    free(gray);

    return 0;
}