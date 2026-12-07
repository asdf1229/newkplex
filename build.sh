#!/bin/sh
set -eu

# Resolve the source directory relative to this script.
project_dir=$(CDPATH= cd -- "$(dirname -- "$0")" && pwd -P)

if [ "$#" -gt 1 ]; then
    printf 'Usage: %s [release|debug]\n' "$0" >&2
    exit 2
fi
case "${1-release}" in
    release|Release)
        build_type=Release
        build_dir="$project_dir/build"
        ;;
    debug|Debug)
        build_type=Debug
        build_dir="$project_dir/build-debug"
        ;;
    *)
        printf 'Usage: %s [release|debug]\n' "$0" >&2
        exit 2
        ;;
esac

cmake -S "$project_dir" -B "$build_dir" \
    -DCMAKE_BUILD_TYPE="$build_type" \
    -DCMAKE_CXX_STANDARD=17 \
    -DCMAKE_CXX_STANDARD_REQUIRED=ON \
    -DCMAKE_CXX_EXTENSIONS=OFF \
    -DCMAKE_EXPORT_COMPILE_COMMANDS=ON
cmake --build "$build_dir" --clean-first --parallel "${CMAKE_BUILD_PARALLEL_LEVEL:-4}"

printf 'Executable: %s (%s)\n' "$build_dir/newkplex" "$build_type"
