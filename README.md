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
| `generate_smogcast_dataset.py` | Course dataset generator. Our only change: grid size and folder come from the command line |
| `Makefile` | Build and run commands |
| `sample_output/` | Output of the tier S run on generated data |

## Build and run
```
python3 generate_smogcast_dataset.py 120 data_S    # tier S data
python3 generate_smogcast_dataset.py 480 data_M    # tier M data (about 430 MB)
make
mkdir -p out_S out_M
./serial S data_S out_S 5
./serial M data_M out_M 5
```
Or simply `make run-S` and `make run-M`. On Windows use `python` in place of `python3`.

Outputs: `hourly_stats.csv`, `hotspots.csv` and `final_field.csv` (every cell at hour 48, for comparing
later versions).

## Design in short
- Two grids: `current` is only read, `next` is only written, then they are swapped.
  This stops a cell from reading a neighbour that was already updated.
- Time step from the project's stability rule, rounded down so a whole number of steps fills
  one hour. The program checks its step count against the project table
  (1200, 5232, 15360, 38400) and prints OK or MISMATCH.
- Edges: west, north and south are free outflow; the east edge uses the crop-burning inflow.
- No `-ffast-math`, so results do not depend on compiler tricks.

## Input data
The program reads `initial_conditions.csv` and `hourly_forcing.csv` (seed 42). Emission is converted
from per hour to per second. Wind is used per cell and per hour. Temperature and humidity are not used.

**Assumed, not in the dataset:** district mask, population, east-edge inflow, decay rate, one forecast
member only, row 0 is north, u > 0 is east, v > 0 is south. Confirm these with the instructor.

## Correctness status
- Step counts match the project table for S and M (run).
- Repeated runs give the identical checksum.
- Tier S final field matches a separate NumPy version of the same update (relative difference 1.3e-16).
- NOT yet compared with an instructor reference output (not available).

## How we time
Wall-clock time (`std::chrono::steady_clock`). The compute loop (stencil and hourly statistics, timed
separately), input reading and output writing are reported. Each tier runs 5 times.

## AI assistance disclosure
We used Claude (Anthropic) to explain the problem, write the serial program (including the data loader) and help with
documents. We read and understand every line we submit.

## Sources
Project documents: CC425 SmogCast phase guidelines CCP PDC Fall 2026 and the SmogCast Synthetic Dataset Generation Guide. Standard first-order
upwind advection-diffusion scheme (textbook method). No external libraries are used.
