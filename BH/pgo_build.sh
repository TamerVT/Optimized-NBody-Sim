#!/bin/bash

set -e

# Configuration
BUILD_DIR="build_pgo"
PGO_PROFILE_DIR="$BUILD_DIR/pgo_profiles"
PGO_USE_DIR="build_pgo_use"
NUM_CORES=$(nproc 2>/dev/null || sysctl -n hw.ncpu 2>/dev/null || echo "4")

# Colors for output
GREEN='\033[0;32m'
YELLOW='\033[1;33m'
BLUE='\033[0;34m'
NC='\033[0m' # No Color

echo_info() {
    echo -e "${BLUE}[INFO]${NC} $1"
}

echo_success() {
    echo -e "${GREEN}[SUCCESS]${NC} $1"
}

echo_warning() {
    echo -e "${YELLOW}[WARNING]${NC} $1"
}

# Check if we're using Clang
check_compiler() {
    if ! command -v clang &> /dev/null || ! command -v llvm-profdata &> /dev/null; then
        echo "Error: Clang and llvm-profdata are required for PGO"
        exit 1
    fi
    echo_success "Clang and LLVM tools found"
}

# Clean and build instrumented binary
build_instrumented() {
    echo_info "Building instrumented MAX binary for profile generation..."

    rm -rf "$BUILD_DIR"
    mkdir -p "$BUILD_DIR"
    mkdir -p "$PGO_PROFILE_DIR"

    cd "$BUILD_DIR"

    cmake .. \
        -DCMAKE_BUILD_TYPE=Release \
        -DENABLE_PGO_GENERATE=ON \
        -DENABLE_FLOP_COUNTER=OFF \
        -DENABLE_MICRO_PERFORMANCE_METRICS=OFF \
        -DCMAKE_C_COMPILER=clang \
        -DCMAKE_CXX_COMPILER=clang++

    make -j${NUM_CORES} PolarBarnesHut_max_pgo_gen
    cd ..
    echo_success "Instrumented binary built: PolarBarnesHut_max_pgo_gen"
}

# Run workloads to generate profile data
generate_profiles() {
    echo_info "Running representative workloads to generate profile data..."

    export LLVM_PROFILE_FILE="../$PGO_PROFILE_DIR/profile_%p_%m.profraw"
    cd "$BUILD_DIR"

    # Run various workload sizes and algorithms
    echo_info "  Running small simulation (n=10,000)..."
    ./PolarBarnesHut_max_pgo_gen -n 10000 -r -i v8 >/dev/null 2>&1 || echo_warning "Small simulation failed"

    echo_info "  Running medium simulation (n=100,000)..."
    # ./PolarBarnesHut_max_pgo_gen -n 100000 -r -i v8 >/dev/null 2>&1 || echo_warning "Medium simulation failed"

    echo_info "  Running large simulation (n=1,000,000)..."
    # ./PolarBarnesHut_max_pgo_gen -n 1000000 -r -i v8 >/dev/null 2>&1 || echo_warning "Large simulation failed"

    cd ..

    # Check profile data
    profile_count=$(find "$PGO_PROFILE_DIR" -name "*.profraw" 2>/dev/null | wc -l)
    if [ "$profile_count" -eq 0 ]; then
        echo "Error: No profile data generated!"
        exit 1
    fi

    echo_success "Generated $profile_count profile files"
}

# Merge profile data
merge_profiles() {
    echo_info "Merging profile data..."

    cd "$BUILD_DIR"
    llvm-profdata merge -output="../$PGO_PROFILE_DIR/merged.profdata" "../$PGO_PROFILE_DIR"/*.profraw

    if [ ! -f "../$PGO_PROFILE_DIR/merged.profdata" ]; then
        echo "Error: Failed to merge profile data"
        exit 1
    fi

    echo_success "Profile data merged: $PGO_PROFILE_DIR/merged.profdata"
    echo_info "Profile is ready for PGO compilation"
    cd ..
}

# Build PGO-optimized binary using existing profile data
build_optimized() {
    if [ ! -f "$PGO_PROFILE_DIR/merged.profdata" ]; then
        echo "Error: No merged profile data found at $PGO_PROFILE_DIR/merged.profdata"
        echo "Run './pgo_build.sh' first to generate profile data"
        exit 1
    fi

    echo_info "Building PGO-optimized binary using existing profile data..."

    rm -rf "$PGO_USE_DIR"
    mkdir -p "$PGO_USE_DIR"
    cd "$PGO_USE_DIR"

    PROFILE_PATH="$(realpath ../$PGO_PROFILE_DIR/merged.profdata)"

    cmake .. \
        -DCMAKE_BUILD_TYPE=Release \
        -DENABLE_PGO_USE=ON \
        -DPGO_PROFILE_PATH="$PROFILE_PATH" \
        -DENABLE_FLOP_COUNTER=OFF \
        -DENABLE_MICRO_PERFORMANCE_METRICS=OFF \
        -DCMAKE_C_COMPILER=clang \
        -DCMAKE_CXX_COMPILER=clang++

    make -j${NUM_CORES} PolarBarnesHut_max_pgo
    cd ..
    echo_success "PGO-optimized binary built: $PGO_USE_DIR/PolarBarnesHut_max_pgo"
}

# Main execution
main() {
    echo_info "=== PGO Profile Generation for Barnes-Hut MAX ==="

    check_compiler
    build_instrumented
    generate_profiles
    merge_profiles

    echo_success "=== PGO Profile Generation Complete ==="
    echo_info ""
    echo_info "Generated profile data: $PGO_PROFILE_DIR/merged.profdata"
    echo_info ""
    echo_info "To build PGO-optimized binary using CMake:"
    echo_info "  ./pgo_build.sh build"
    echo_info ""
    echo_info "Or manually with clang++:"
    echo_info "  clang++ -O3 -march=native -fprofile-instr-use=$PWD/$PGO_PROFILE_DIR/merged.profdata ..."
}

case "${1:-}" in
    "clean")
        echo_info "Cleaning PGO build directories..."
        rm -rf "$BUILD_DIR" "$PGO_USE_DIR"
        echo_success "Cleaned"
        ;;
    "build")
        echo_info "Building PGO-optimized binary..."
        check_compiler
        build_optimized
        echo_success "=== PGO Build Complete ==="
        echo_info "PGO-optimized binary: $PGO_USE_DIR/PolarBarnesHut_max_pgo"
        ;;
    "help"|"-h"|"--help")
        echo "Usage: $0 [build|clean|help]"
        echo ""
        echo "  (no args) - Generate PGO profile data"
        echo "  build     - Build PGO-optimized binary (requires existing profile)"
        echo "  clean     - Clean build directories"
        echo "  help      - Show this help"
        ;;
    "")
        main
        ;;
    *)
        echo "Unknown command: $1"
        echo "Run '$0 help' for usage"
        exit 1
        ;;
esac
