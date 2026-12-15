PARALLEL K-MEANS SEGMENTATION
1. Open HPC_ProjectTemplate.sln in Visual Studio 2022 with C++/CLI and MS-MPI SDK installed. Keep /clr, /openmp, MS-MPI headers and msmpi.lib, and System.Drawing reference. Disable precompiled headers if necessary.
2. Build Release x64. Install Python 3 and MS-MPI runtime (mpiexec on PATH).
3. Open a terminal in this folder and run: python run_experiments.py
4. The launcher automatically detects the Release x64 executable. Enter the input folder (default Data/Input beside the script), color, K values (0 means auto), thread counts and process counts. Every run saves images and benchmarks all three methods. No execution mode menu.
5. Data/Output/results.csv accumulates results. Close Excel before running. Rename an old results.csv with a different schema before starting. Run-specific folders preserve images. Temporary part CSVs remain if a launch fails.
Timing: one warm-up and five timed repetitions, median, image I/O excluded, MPI max rank elapsed time including algorithm communication. Sequential and OpenMP measured only in the first launch; subsequent MPI launches recompute an untimed sequential reference for correctness. Idle ranks wait quietly. Use process count 1 first for least baseline interference. All processes run locally; this is not a multi-machine launcher.
Original K-means kernels retained. Image input dimensions checked. Existing stack usage and OpenMP static analysis warnings may remain. Windows C++/CLI and MS-MPI build/run not verified here. Python launcher syntax checked.

Results/ contains archived CSV files from the supplied project, including a partial Run 2 CSV. New runs write to Data/Output.
