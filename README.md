# SmogCast Serial Baseline (CC425 Phase 1, A1.3)

**Course:** Parallel and Distributed Computing (CC425), Section V10, Fall 2026
**Instructor:** Sir Awais Nasir
**Group:** Parallel Pair
**Members:** Zoobia Manzoor (f2023266589, leader), Laiba Nadeem (f2023266585)

## What this program does
It forecasts PM2.5 smog on an N x N grid for 48 simulated hours. In every time step each cell
is updated from its own old value and its 4 neighbours (wind, spreading, decay, new smog).
Every simulated hour it writes district statistics and the top-20 hotspot cells.

## Files
| File | Purpose |
|---|---|
| `serial.cpp` | The serial program (the reference for Phase 2) |
| `Makefile` | Build and run commands |
| `sample_output/` | Output of a TEST-data run on tier S, only to show the file format |
| `README.md` | This file |

## Build and run
```
make                 # g++ -O2 -std=c++17 serial.cpp -o serial   (no -ffast-math)
./serial S 5 out_S   # tier S (120 x 120), 5 timed runs, outputs in folder out_S
./serial M 5 out_M   # tier M (480 x 480)
```
Make the output folder first (`mkdir out_S`) or use `make run-S`.
Tiers: S = 1 km (120 x 120), M = 250 m (480 x 480), L = 100 m (1200 x 1200), XL = 50 m (2400 x 2400).

Output files: `hourly_stats.csv` (per district and whole region: mean, max, population-weighted
value, cells above 150 and 250) and `hotspots.csv` (top-20 cells each hour). The program also
prints a final-field checksum, which we use to compare later versions against the serial one.

## Design in short
- Two grids: `current` is only read, `next` is only written, then they are swapped.
  This stops a cell from reading a neighbour that was already updated.
- Time step from the project's stability rule, rounded down so a whole number of steps fills
  one hour. The program checks its step count against the project table
  (1200, 5232, 15360, 38400) and prints OK or MISMATCH.
- Edges: west, north and south are free outflow; the east edge uses the crop-burning inflow.
- No `-ffast-math`, so results do not depend on compiler tricks.

## Input data: status (please read)
The project documents we have do not give the input file name or format, so the real loader is
**not written yet**. The program currently uses a built-in TEST generator
(`make_test_inputs()` in `serial.cpp`). It is NOT the instructor's data, so the sample outputs
and any timings from it must not be reported as final results. When the instructor announces
the format, replace `make_test_inputs()` with a loader that fills the `Inputs` struct.
We also have to compare `step_once()` line by line with the instructor's discrete update.
Placeholders marked `TEST VALUE` in the code (for example the decay rate) must be replaced too.

## Correctness status
- Step counts match the project table for all four tiers (tier S and M verified by running).
- Repeated runs give the identical checksum (deterministic).
- NOT yet compared with the instructor's reference output (not available to us yet).

## How we time
Wall-clock time (`std::chrono::steady_clock`) around the whole 48-hour loop including the
hourly statistics. Output writing is timed separately. Each tier is run several times (default 5);
the program prints the average and the minimum.

## AI assistance disclosure
We used Claude (Anthropic) to explain the problem, draft the starter serial program and help with
documents. We read and understand every line we submit.

## Sources
Project documents: CC425 SmogCast phase guidelines and CCP PDC Fall 2026. Standard first-order
upwind advection-diffusion scheme (textbook method). No external libraries are used.
