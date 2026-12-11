#ifndef UTILS_H
#define UTILS_H

#include <math.h>

#define STB_IMAGE_IMPLEMENTATION
#include "third_party/stb_image.h"
#define STB_IMAGE_WRITE_IMPLEMENTATION
#include "third_party/stb_image_write.h"

// Labels are stored in one byte, 
// and a grayscale image can't have more than 256 different values anyway.
#define MAX_K 256
#define MAX_ITERATIONS 100

// Reads jpg/png/bmp and always gives back 3 bytes per pixel (R, G, B).
unsigned char* load_rgb(const char* path, int* width, int* height)
{
    int channels;
    return stbi_load(path, width, height, &channels, 3);
}

int save_gray(const char* path, const unsigned char* img, int width, int height)
{
    return stbi_write_png(path, width, height, 1, img, width);
}


// Integer version of 0.299R + 0.587G + 0.114B 
// (standard weights for turning a colour pixel into a gray one)
// so every version gets exactly the same gray values.
inline unsigned char to_gray(unsigned char r, unsigned char g, unsigned char b)
{
    return (unsigned char)((299 * r + 587 * g + 114 * b + 500) / 1000);
}

// Spread the K starting centroids evenly between the darkest and the brightest pixel
// No randomness, so sequential, OpenMP and MPI all start from the same point and must end with the same image.
void init_centroids(double* centroid, int k, int lo, int hi)
{
    for (int j = 0; j < k; j++)
        centroid[j] = lo + (hi - lo) * (2.0 * j + 1) / (2.0 * k);
}

inline int nearest_centroid(const double* centroid, int k, int value)
{
    int best = 0;
    double bestDist = fabs(value - centroid[0]);
    for (int j = 1; j < k; j++) {
        double d = fabs(value - centroid[j]);
        if (d < bestDist) {
            bestDist = d;
            best = j;
        }
    }
    return best;
}

#endif
