# Terrain Evolution Simulator

**[Run it in your browser](https://mwerneburg.github.io/tes/)**

A fractal terrain generator with hydraulic erosion simulation. The program builds a 127×127 element landscape, models the drainage network that would develop on it, and then simulates the erosive effect of flowing water over time — watching the terrain evolve.

Originally written in C by Michael Werneburg in 1993. This version runs in the browser via WebAssembly.

---

## What it does

1. **Terrain generation** — A stochastic fractal (midpoint displacement) algorithm builds a self-similar elevation surface. The vertical scale is calibrated so that 1 unit = 1 mm of real elevation, giving a maximum relief of ~50 metres over a 1.27 km × 1.27 km area.

2. **Drainage modelling** — Flow direction and accumulation are computed across the surface to identify the stream network that would develop on the terrain.

3. **Erosion simulation** — Two erosion processes are applied iteratively:
   - *Overland flow and rilling* — a function of slope and contributing slope length
   - *Channel erosion* — a function of slope and accumulated runoff

   The terrain is modified by each pass, and the drainage network is recalculated as the surface evolves.

## Background

The model is based on geomorphological erosion equations from the early 1990s literature. It was originally a DOS program targeting a 127×127 integer elevation array — chosen because a 16-bit signed integer gave sufficient vertical resolution (±32,535 units) to represent millimetre-scale denudation rates while still fitting in the memory constraints of the era.

The average target slope of 4° was judged a reasonable global average, and the random generation parameters were tuned by hand to reliably produce terrains near that value.

## Files

| File | Description |
|------|-------------|
| `index.html` | Browser front-end and UI |
| `tes_wasm.c` | C source compiled to WebAssembly |
| `tes_wasm.wasm` | Compiled WebAssembly binary |
| `tes_wasm.js` | JS glue for the WASM module |
| `tes.c` / `tes_1xx.c` | Original C source, various versions (1993–95) |
| `TES1_16A.C` | Earliest surviving version |
| `tes_121.txt` | Annotated source with original commentary |
| `build.sh` | Build script (Emscripten) |

## Building from source

Requires [Emscripten](https://emscripten.org/).

```bash
./build.sh
```

## License

MIT
