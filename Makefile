# macOS (Apple clang + Homebrew libomp)
# on Linux/Windows with g++: CXX = g++, OMP_FLAGS = -fopenmp, OMP_LIBS = -fopenmp
CXX = clang++
CXXFLAGS = -O2 -Wall
OMP_FLAGS = -Xpreprocessor -fopenmp -I/opt/homebrew/opt/libomp/include
OMP_LIBS = -L/opt/homebrew/opt/libomp/lib -lomp

all: sequential openmp

sequential: sequential.cpp utils.h
	$(CXX) $(CXXFLAGS) sequential.cpp -o sequential

openmp: openmp.cpp utils.h
	$(CXX) $(CXXFLAGS) $(OMP_FLAGS) openmp.cpp -o openmp $(OMP_LIBS)

clean:
	rm -f sequential openmp