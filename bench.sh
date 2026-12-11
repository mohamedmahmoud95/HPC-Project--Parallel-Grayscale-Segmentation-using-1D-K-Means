#!/bin/bash
# usage: ./bench.sh [K] [images...]
# prints a CSV table: image, version, threads, time_ms, speedup, efficiency
# every time is the average of 3 runs, after 1 warm-up run that is ignored

K=${1:-3}
shift
IMAGES=${@:-images/sunflower_512.jpg images/sunflower.jpg images/mushroom.jpg images/sunflower_4096.jpg}
THREADS="1 2 4 8"
RUNS=3

# runs the command RUNS times and prints the average time in ms
avg_time() {
    "$@" > /dev/null
    total=0
    for r in $(seq $RUNS); do
        t=$("$@" | grep "Time" | awk '{print $3}')
        total=$(echo "$total + $t" | bc -l)
    done
    printf "%.3f" $(echo "$total / $RUNS" | bc -l)
}

echo "image,version,threads,time_ms,speedup,efficiency"
for img in $IMAGES; do
    name=$(basename "$img" | cut -d. -f1)
    seq_time=$(avg_time ./sequential "$img" outputs/${name}_seq.png $K)
    echo "$name,sequential,1,$seq_time,1.00,1.00"

    for t in $THREADS; do
        omp_time=$(avg_time ./openmp "$img" outputs/${name}_omp.png $K $t)
        speedup=$(echo "$seq_time / $omp_time" | bc -l)
        efficiency=$(echo "$speedup / $t" | bc -l)
        printf "%s,openmp,%d,%s,%.2f,%.2f\n" "$name" $t $omp_time $speedup $efficiency
    done

    if ! cmp -s outputs/${name}_seq.png outputs/${name}_omp.png; then
        echo "WARNING: $name sequential and openmp outputs are different"
    fi
done