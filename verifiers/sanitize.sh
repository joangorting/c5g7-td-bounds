set -eu
clang++ -std=c++17 -O1 -fblocks -ffp-model=strict -ffp-contract=off -fsanitize=address,undefined -fno-sanitize-recover=all -fno-omit-frame-pointer check.cpp -o sanitized
