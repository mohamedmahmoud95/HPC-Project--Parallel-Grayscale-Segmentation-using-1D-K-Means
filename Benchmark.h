#pragma once
typedef bool (__cdecl *SegmentationFunction)(const int*, int*, int, int&, double*, int&);
double measure(SegmentationFunction, const int*, int*, int, int, int&, int&, bool);
void waitQuietly();
