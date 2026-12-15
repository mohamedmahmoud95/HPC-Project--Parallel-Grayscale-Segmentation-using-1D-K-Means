#include <iostream>
#include <climits>
#include <memory>
#include <string>
#include <msclr/marshal_cppstd.h>
#using <System.dll>
#using <System.Drawing.dll>
using namespace std;
using namespace msclr::interop;
#include "ImageIO.h"
int* inputImage(int* w, int* h, System::String^ imagePath)
{
    System::Drawing::Bitmap BM(imagePath);
    const int width=BM.Width, height=BM.Height;
    if(width<=0 || height<=0 || width>INT_MAX/height)
        throw gcnew System::ArgumentException("Invalid image dimensions");
    std::unique_ptr<int[]> input(new int[width*height]);
    for(int y=0;y<height;++y) for(int x=0;x<width;++x) {
        System::Drawing::Color c=BM.GetPixel(x,y);
        input[y*width+x]=(c.R + c.G + c.B) / 3;
    }
    *w=width; *h=height;
    return input.release();
}


void createImage(int* image, int width, int height, System::String^ path)
{
	System::Drawing::Bitmap MyNewImage(width, height);

	for (int i = 0; i < MyNewImage.Height; i++)
	{
		for (int j = 0; j < MyNewImage.Width; j++)
		{
			//i * OriginalImageWidth + j
			if (image[i * width + j] < 0)
			{
				image[i * width + j] = 0;
			}
			if (image[i * width + j] > 255)
			{
				image[i * width + j] = 255;
			}
			System::Drawing::Color c = System::Drawing::Color::FromArgb(image[i * MyNewImage.Width + j], image[i * MyNewImage.Width + j], image[i * MyNewImage.Width + j]);
			MyNewImage.SetPixel(j, i, c);
		}
	}
	MyNewImage.Save(path, System::Drawing::Imaging::ImageFormat::Png);
	cout << "result Image Saved " << marshal_as<std::string>(path) << endl;
}

// ===================== Color (RGB) image helpers (bonus) =========================
// In RGB mode a pixel is stored in ONE int:  0x00RRGGBB
// (red in bits 16-23, green in bits 8-15, blue in bits 0-7)

int* inputImageRGB(int* w, int* h, System::String^ imagePath)
{
    System::Drawing::Bitmap BM(imagePath);
    const int width=BM.Width, height=BM.Height;
    if(width<=0 || height<=0 || width>INT_MAX/height)
        throw gcnew System::ArgumentException("Invalid image dimensions");
    std::unique_ptr<int[]> input(new int[width*height]);
    for(int y=0;y<height;++y) for(int x=0;x<width;++x) {
        System::Drawing::Color c=BM.GetPixel(x,y);
        input[y*width+x]=(c.R << 16) | (c.G << 8) | c.B;
    }
    *w=width; *h=height;
    return input.release();
}

void createImageRGB(const int* image, int width, int height, System::String^ path)
{
	System::Drawing::Bitmap MyNewImage(width, height);

	for (int i = 0; i < MyNewImage.Height; i++)
	{
		for (int j = 0; j < MyNewImage.Width; j++)
		{
			int pixel = image[i * width + j];

			System::Drawing::Color c = System::Drawing::Color::FromArgb(
				(pixel >> 16) & 255, (pixel >> 8) & 255, pixel & 255);
			MyNewImage.SetPixel(j, i, c);
		}
	}
	MyNewImage.Save(path, System::Drawing::Imaging::ImageFormat::Png);
	cout << "result Image Saved " << marshal_as<std::string>(path) << " (RGB)" << endl;
}
