#!/bin/sh
# Build Spindle.  The benchmark runs this once in a fresh copy of this
# directory; the binary is written next to the sources as bin/spindle.
set -e
here=$(cd "$(dirname "$0")" && pwd)
mkdir -p "$here/bin"
CXX=${CXX:-g++}
$CXX -std=c++17 -O3 -pthread -fno-math-errno -o "$here/bin/spindle" "$here/src/spindle.cpp"
