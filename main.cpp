#include <iostream>
#include <cstdlib>
#include <vector>
#include <string>
#include <sstream>
#include <mpi.h>
#include <omp.h>
#include "Config.h"
#include "Sequential.h"
#include "KMeansOpenMP.h"
#include "KMeansMPI.h"
#include "ImageIO.h"
#include "Benchmark.h"
#using <System.dll>
using namespace System;
using namespace System::IO;
using namespace System::Globalization;
using namespace std;

// The launcher supplies settings; MPI ranks never prompt for input.
#pragma managed(push, off)
static int actualThreads() {
    int actual=1;
    #pragma omp parallel
    {
        #pragma omp single
        actual=omp_get_num_threads();
    }
    return actual;
}
#pragma managed(pop)
static vector<int> parse(const char* s) {
    vector<int> v; istringstream in(s); string token;
    while (getline(in,token,',')) v.push_back(stoi(token));
    return v;
}
static String^ number(double n) { return n.ToString("G17",CultureInfo::InvariantCulture); }
static String^ quote(String^ s) { return "\"" + s->Replace("\"","\"\"") + "\""; }
static void record(String^ csv, String^ image, int w,int h,bool rgb,int k,int used,
    String^ method,int workers,int iterations,double ms,int diff) {
    cli::array<String^>^ fields = gcnew cli::array<String^>{quote(image),w.ToString(),h.ToString(),
        Convert::ToString(w*h),rgb?gcnew String("RGB"):gcnew String("Grayscale"),k.ToString(),used.ToString(),method,
        workers.ToString(),iterations.ToString(),Convert::ToString(BENCHMARK_RUNS),number(ms),diff.ToString()};
    File::AppendAllText(csv,String::Join(",",fields)+Environment::NewLine);
    Console::WriteLine("{0}: {1:F3} ms, different pixels: {2}",method,ms,diff);
}
static void save(int* output,int w,int h,bool rgb,String^ path) {
    if(rgb) createImageRGB(output,w,h,path); else createImage(output,w,h,path);
}
static int differences(const vector<int>& a,const vector<int>& b) {
    int n=0; for(size_t i=0;i<a.size();++i) n+=a[i]!=b[i]; return n;
}
int main(int argc,char** argv) {
    MPI_Init(&argc,&argv);
    int rank,procs; MPI_Comm_rank(MPI_COMM_WORLD,&rank); MPI_Comm_size(MPI_COMM_WORLD,&procs);
    if(argc!=7) { if(!rank) cout<<"Start using run_experiments.py, not the executable directly.\n"; MPI_Finalize(); return 1; }
    String^ inputDir=gcnew String(argv[1]); String^ runDir=gcnew String(argv[2]);
    int color=atoi(argv[3]); vector<int> ks=parse(argv[4]), threads=parse(argv[5]); bool baseline=atoi(argv[6])!=0;
    String^ csv=Path::Combine(runDir,"part_"+procs.ToString()+".csv");
    cli::array<String^>^ files=nullptr; int count=0;
    try {
        if(!rank) {
            files=Directory::GetFiles(inputDir,"*",SearchOption::AllDirectories);
            Array::Sort<String^>(files,StringComparer::Ordinal);
            count=files->Length;
            File::WriteAllText(csv,"Image,Width,Height,Pixels,ColorMode,RequestedK,ActualK,Method,Workers,Iterations,Repetitions,MedianTimeMs,DifferentPixels\n");
            omp_set_dynamic(0);
        }
        MPI_Bcast(&count,1,MPI_INT,0,MPI_COMM_WORLD);
        for(int i=0;i<count;++i) for(int c=1;c<=2;++c) {
            if(color!=3 && color!=c) continue;
            bool rgb=c==2; int dims[2]={0,0}; int* raw=nullptr;
            String^ image=nullptr; String^ folder=nullptr;
            if(!rank) {
                image=files[i]; String^ ext=Path::GetExtension(image)->ToLowerInvariant();
                if(ext==".png"||ext==".jpg"||ext==".jpeg"||ext==".bmp"||ext==".tif"||ext==".tiff"||ext==".gif") {
                    try { raw=rgb?inputImageRGB(&dims[0],&dims[1],image):inputImage(&dims[0],&dims[1],image); }
                    catch(Exception^ e) { Console::WriteLine("Skipping {0}: {1}",image,e->Message); dims[0]=dims[1]=0; }
                }
            }
            MPI_Bcast(dims,2,MPI_INT,0,MPI_COMM_WORLD);
            if(!dims[0]||!dims[1]) { delete[] raw; continue; }
            int size=dims[0]*dims[1];
            SegmentationFunction seq=rgb?sequentialRGB:sequential, omp=rgb?openmpRGB:openmp, mp=rgb?mpiRGB:mpi;
            vector<int> reference(rank==0?size:0), output(rank==0?size:0);
            for(int k:ks) {
                int used=k,iterations=0;
                if(!rank) {
                    folder=Path::Combine(runDir,String::Format("{0:D4}_{1}",i+1,Path::GetFileName(image)),String::Concat(rgb?gcnew String("RGB_"):gcnew String("Gray_"), k==0?gcnew String("Auto"):String::Concat("K",k.ToString())));
                    Directory::CreateDirectory(folder);
                    Console::WriteLine("\n{0} | {1} | K={2}",image,rgb?gcnew String("RGB"):gcnew String("Gray"),k);
                    if(baseline) {
                        double ms=measure(seq,raw,reference.data(),size,k,used,iterations,false);
                        record(csv,image,dims[0],dims[1],rgb,k,used,"Sequential",1,iterations,ms,0);
                        save(reference.data(),dims[0],dims[1],rgb,Path::Combine(folder,"Sequential.png"));
                        for(int t:threads) {
                            omp_set_num_threads(t);
                            int actual=actualThreads();
                            ms=measure(omp,raw,output.data(),size,k,used,iterations,false);
                            record(csv,image,dims[0],dims[1],rgb,k,used,"OpenMP",actual,iterations,ms,differences(reference,output));
                            save(output.data(),dims[0],dims[1],rgb,Path::Combine(folder,"OpenMP_"+t.ToString()+".png"));
                        }
                    } else {
                        // Untimed reference only, for correctness; baseline is measured once.
                        vector<double> centers(CHANNELS*MAX_K); seq(raw,reference.data(),size,used,centers.data(),iterations);
                    }
                }
                waitQuietly();
                double ms=measure(mp,raw,rank==0?output.data():nullptr,size,k,used,iterations,true);
                if(!rank) {
                    record(csv,image,dims[0],dims[1],rgb,k,used,"MPI",procs,iterations,ms,differences(reference,output));
                    save(output.data(),dims[0],dims[1],rgb,Path::Combine(folder,"MPI_"+procs.ToString()+".png"));
                }
                waitQuietly();
            }
            delete[] raw;
        }
    } catch(Exception^ e) { Console::Error->WriteLine(e->ToString()); MPI_Abort(MPI_COMM_WORLD,1); return 1; }
      catch(const std::exception& e) { cerr<<e.what()<<endl; MPI_Abort(MPI_COMM_WORLD,1); return 1; }
    MPI_Finalize(); return 0;
}
