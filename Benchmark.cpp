#include <algorithm>
#include <vector>
#include <mpi.h>
#include "Config.h"
#include "Benchmark.h"
void waitQuietly() {
    MPI_Request request; MPI_Ibarrier(MPI_COMM_WORLD, &request);
    int done=0;
    while (!done) { MPI_Test(&request,&done,MPI_STATUS_IGNORE); if (!done) System::Threading::Thread::Sleep(1); }
    MPI_Barrier(MPI_COMM_WORLD);
}
double measure(SegmentationFunction fn, const int* input, int* output, int size,
               int k, int& used, int& iterations, bool distributed) {
    std::vector<double> centers(CHANNELS*MAX_K), times;
    for (int r=-1; r<BENCHMARK_RUNS; ++r) {
        used=k;
        if (distributed) MPI_Barrier(MPI_COMM_WORLD);
        double start=MPI_Wtime();
        fn(input,output,size,used,centers.data(),iterations);
        double ms=(MPI_Wtime()-start)*1000.0;
        if (distributed) { double maximum=0; MPI_Allreduce(&ms,&maximum,1,MPI_DOUBLE,MPI_MAX,MPI_COMM_WORLD); ms=maximum; }
        if (r>=0) times.push_back(ms);
    }
    std::sort(times.begin(),times.end());
    return times[times.size()/2];
}
