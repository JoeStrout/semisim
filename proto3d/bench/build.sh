#!/bin/bash
# Build the solver benchmark (macOS: needs Accelerate's sparse LU, macOS 15.5+).
cd "$(dirname "$0")"
clang++ -O3 -std=c++17 -mcpu=native -Wno-unguarded-availability-new -I../../plugins/semisim bench.cpp -framework Accelerate -o bench
