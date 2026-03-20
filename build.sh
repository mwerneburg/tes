#!/bin/bash
# Build script for TES Web Port - compiles tes_wasm.c to WebAssembly
# Requires: Emscripten SDK (emsdk) installed and activated

set -e

echo "Building TES WASM module..."

emcc tes_wasm.c -o tes_wasm.js \
  -s WASM=1 \
  -s EXPORTED_FUNCTIONS="['_tes_create','_tes_destroy','_tes_generate','_tes_erode_step','_tes_get_terrain','_tes_get_river_a','_tes_get_lakes','_tes_get_grid_size','_tes_get_high','_tes_get_low','_tes_get_ave','_tes_get_erosion_count','_malloc','_free']" \
  -s EXPORTED_RUNTIME_METHODS="['ccall','cwrap','wasmMemory']" \
  -s ALLOW_MEMORY_GROWTH=1 \
  -O2 -lm

echo "Build complete: tes_wasm.js + tes_wasm.wasm"
