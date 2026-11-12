#!/usr/bin/env bash
set -euo pipefail
cd "$(dirname "$0")"
CXX_BIN=${CXX:-g++}
"$CXX_BIN" -O3 -march=native -DNDEBUG -std=c++17 -fopenmp -static-libstdc++ -static-libgcc -s treebuild.cpp -o treebuild
