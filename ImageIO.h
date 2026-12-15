#pragma once
void createImage(int* image, int width, int height, System::String^ path);
void createImageRGB(const int* image, int width, int height, System::String^ path);

int* inputImage(int*, int*, System::String^);
int* inputImageRGB(int*, int*, System::String^);
