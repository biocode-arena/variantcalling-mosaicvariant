#!/usr/bin/env bash
set -euo pipefail
cd "$(dirname "$0")"
g++ -O3 -std=c++17 -DNDEBUG -static-libstdc++ -static-libgcc caller.cpp -o caller
g++ -O3 -std=c++17 -DNDEBUG -static-libstdc++ -static-libgcc realign.cpp -o realign
