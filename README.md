```markdown
# MARS: Multi YinSet Simulation in 2D Space
<!-- [![Build Status](https://img.shields.io/badge/build-passing-brightgreen)]()
[![License](https://img.shields.io/badge/license-MIT-blue)]() -->
Front Tracking method for multi phases Interface Tracking problems in 2D space.

## About this branch

`thesis-fixes` contains corrections made after `master` (`27b5b77`), mainly to point location,
curve intersection, cut cells and the integration of areas, with regression tests in
`test/TestDegenerateGeometry.cpp`.

The error tables of the doctoral thesis were computed with the numerics of `master`. Use `master` to reproduce
them digit by digit. With this branch, 48 rows of these tables differ, because areas are now
integrated relative to the start of each curve, which removes rounding errors. Most rows change by
less than 5%; on the finest grid (N = 128) some errors become 7% to 48% smaller, for example
`Graph41VortexT4Order8`: 7.40e-14 before, 3.83e-14 now. The orders of convergence remain close
to 4, 6 and 8.

## 🚀 System Requirements

### Essential Environment
- Ubuntu 22.04 LTS (other Linux distributions may require dependency adjustments)
- C++20 compatible compilers:
  - GCC, G++ 11+

### Dependency Installation
```bash
# Base build tools
sudo apt update
sudo apt install -y \
    cmake ninja-build pkg-config \
    git curl autoconf libtool g++ \
    liblapacke-dev libomp-dev parallel
```

## 🛠️ Build Guide

### 1. Environment Initialization
```bash
source init.sh  # Sets environment variables and paths
```

### 2. Configuration & Compilation
```bash
# Select compiler (gcc/clang)
source releaseconfigure.sh gcc  # or clang

# Parallel compilation
source compile.sh
```

## 🧪 Test Verification
```bash
# Run full test suite
source parallelTest.sh
```