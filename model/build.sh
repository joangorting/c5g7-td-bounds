set -eu
clang++ -O3 -std=c++17 -ffp-contract=off -mcpu=native -fblocks -dynamiclib sweep.cpp -o sweep.dylib
clang++ -std=c++17 -O3 -fblocks -ffp-model=strict -ffp-contract=off check.cpp -o check
