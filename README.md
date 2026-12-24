# haussdorff-goodness — Experiment Code

Rust implementation of the experiments in:

> **Hausdorff Error Bounds and Goodness Measure Analysis for Streaming Convex Hull Approximation**  
> Raimi A. Rufai and Dana S. Richards  
> (follow-up to Rufai & Richards, CCCG 2015)

Paper: <https://github.com/rrufai/haussdorff-goodness>

---

## What this repo contains

The streaming convex hull algorithm maintains a k-vertex convex polygon approximation of a 2D
point stream using an **ear-based vertex deletion** strategy. This codebase validates the
experimental contributions from the paper:

1. **Local Hausdorff bound** — each deletion by the ear-height policy introduces O(D/k^2)
   displacement (proved); the global streaming O(D/k^2) bound is an open problem
2. **Goodness measure comparison** — six measures: area, height, beta, perimeter, base, angle;
   no universal coefficient ordering is proved; angle achieves empirical slope ~-0.2 (not O(1/k^2))
3. **Time upper bound** — O(log k) amortised (proved for the abstract priority-queue spec);
   a matching lower bound is open

---

## Build

```bash
cargo build --release
```

Requires Rust 1.70+.

---

## Run experiments

```bash
# All experiments
cargo run --release -- --output results

# Single experiment
cargo run --release -- --experiment e1 --output results

# Experiments requiring data files
cargo run --release -- --experiment e5 --data-dir data --output results
```

| Flag | Default | Description |
|------|---------|-------------|
| `--experiment` | `all` | `e1`–`e7` or `all` |
| `--output` | `results/` | Directory for CSV/JSON output |
| `--data-dir` | `data/` | Directory containing data files |

---

## Experiments

| ID | Description | Data |
|----|-------------|------|
| `e1` | Error rates on unit-circle streams (verifies O(1/k^2) rate) | Synthetic |
| `e2` | Hausdorff error vs area error correlation | Synthetic |
| `e3` | Leading constants across input types (disk, ellipse, jagged) | Synthetic |
| `e4` | Timing benchmark — amortized time per point vs k | Synthetic |
| `e5` | GPS trajectory — 50,000 Beijing coords (GeoLife) | `data/geolife/` |
| `e6` | Global airports — 7,698 locations (OpenFlights) | `data/airports.dat` |
| `e7` | Global earthquakes — 503 epicentres, M4.5+, 30 days (USGS) | `data/earthquakes_4.5_month.csv` |

---

## Data files

**GeoLife** (`data/geolife/`): GPS trajectories from Microsoft Research.  
Download from <https://www.microsoft.com/en-us/research/project/geolife-building-social-networks-using-human-location-history/>
and place PLT files under `data/geolife/`.

**OpenFlights** (`data/airports.dat`): included.

**USGS earthquakes** (`data/earthquakes_4.5_month.csv`): included (snapshot).

---

## Benchmarks

```bash
cargo bench
```

Results written to `target/criterion/`.

---

## Plots

```bash
python plot.py --results results/ --output figures/
```

Requires `matplotlib` and `pandas`.

---

## Crate layout

```
src/
  hull.rs        — streaming k-hull (ear deletion, six goodness measures)
  metrics.rs     — area error, Hausdorff distance
  generators.rs  — synthetic stream generators
  stats.rs       — log-log slope fitting, seed averaging
  gps.rs         — GeoLife PLT parser
  experiments/   — one module per experiment (e1–e7)
  main.rs        — CLI dispatcher
```
