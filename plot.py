#!/usr/bin/env python3
"""Read experiment CSVs and produce PDF figures for paper1."""
import argparse, csv, os
from pathlib import Path
import matplotlib.pyplot as plt
import numpy as np

MEASURES = ["area", "height", "angle", "beta", "perimeter", "base"]
COLORS   = {"area": "#1f77b4", "height": "#ff7f0e", "angle": "#2ca02c",
            "beta": "#d62728", "perimeter": "#9467bd", "base": "#8c564b"}
LABELS   = {"area": "area goodness", "height": "height goodness",
            "angle": "angle goodness", "beta": "beta goodness",
            "perimeter": "perimeter goodness", "base": "base goodness"}
STYLES   = {"area": "s--", "height": "o-", "angle": "^-",
            "beta": "D-", "perimeter": "v--", "base": "P:"}

def load_csv(path):
    with open(path) as f:
        return list(csv.DictReader(f))

def fit_slope(ks, errs):
    xs = np.log(np.array(ks, dtype=float))
    ys = np.log(np.array(errs, dtype=float))
    return np.polyfit(xs, ys, 1)

def fig_e1e2(results_dir, out_dir):
    rows = load_csv(Path(results_dir) / "e1e2_errors.csv")
    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(10, 4))
    all_ks = []
    for m in MEASURES:
        mr = [r for r in rows if r["measure"] == m]
        ks  = [int(r["k"]) for r in mr]
        ae  = [float(r["mean_area_err"]) for r in mr]
        hd  = [float(r["mean_hd_err"])  for r in mr]
        ax1.loglog(ks, ae, STYLES[m], color=COLORS[m], label=LABELS[m])
        ax2.loglog(ks, hd, STYLES[m], color=COLORS[m], label=LABELS[m])
        sl, _ = fit_slope(ks, ae)
        print(f"  E1 {m}: slope={sl:.3f}")
        all_ks.extend(ks)
    kref = np.array([min(all_ks), max(all_ks)], dtype=float)
    ax1.loglog(kref, 0.5*kref**-2, "k--", linewidth=1, label=r"$k^{-2}$")
    ax2.loglog(kref, 0.5*kref**-2, "k--", linewidth=1, label=r"$k^{-2}$")
    ax1.set(xlabel="k", ylabel="relative area error", title="E1: Area error vs k")
    ax2.set(xlabel="k", ylabel="Hausdorff distance",  title="E2: Hausdorff error vs k")
    for ax in (ax1, ax2):
        ax.legend(); ax.grid(True, which="both", alpha=0.3)
    plt.tight_layout()
    plt.savefig(Path(out_dir) / "fig_e1e2_error_vs_k.pdf")
    plt.close()
    print("-> fig_e1e2_error_vs_k.pdf")

def fig_e3(results_dir, out_dir):
    rows = load_csv(Path(results_dir) / "e3_constants.csv")
    streams = sorted(set(r["stream"] for r in rows))
    n = len(MEASURES)
    width = 0.7 / n
    x = np.arange(len(streams))
    fig, ax = plt.subplots(figsize=(8, 4))
    for i, m in enumerate(MEASURES):
        means = []
        for s in streams:
            row = next((r for r in rows if r["stream"] == s and r["measure"] == m), None)
            if row is None:
                raise ValueError(f"Missing CSV row for stream={s!r} measure={m!r}; "
                                 f"regenerate the CSV with the current binary.")
            means.append(float(row["mean_constant"]))
        ax.bar(x + i*width, means, width, label=LABELS[m], color=COLORS[m])
    ax.set(xticks=x + (n - 1)*width/2, xticklabels=streams,
           ylabel="C (err*k^2)", title="E3: Leading constants")
    ax.legend(); ax.grid(axis="y", alpha=0.3)
    plt.tight_layout()
    plt.savefig(Path(out_dir) / "fig_e3_constants.pdf")
    plt.close()
    print("-> fig_e3_constants.pdf")

def fig_e4(results_dir, out_dir):
    rows = load_csv(Path(results_dir) / "e4_timing.csv")
    ns   = [int(r["n"])    for r in rows]
    mu   = [float(r["mean_ns_per_insert"]) for r in rows]
    std  = [float(r["std_ns_per_insert"])  for r in rows]
    slope, _ = fit_slope(ns, mu)
    fig, ax = plt.subplots(figsize=(6, 4))
    ax.errorbar(ns, mu, yerr=std, fmt="o-", capsize=4)
    ax.set(xscale="log", xlabel="n", ylabel="ns / insert",
           title=f"E4: Timing (k=50), slope={slope:.2f}")
    ax.grid(True, which="both", alpha=0.3)
    plt.tight_layout()
    plt.savefig(Path(out_dir) / "fig_e4_timing.pdf")
    plt.close()
    print(f"-> fig_e4_timing.pdf  (slope={slope:.3f})")

def fig_e5(results_dir, out_dir):
    path = Path(results_dir) / "e5_gps.csv"
    if not path.exists():
        print("E5 CSV not found -- skipping fig_e5"); return
    rows = load_csv(path)
    ks  = [int(r["k"])   for r in rows]
    hd  = [float(r["hausdorff_err"]) for r in rows]
    fig, ax = plt.subplots(figsize=(5, 4))
    ax.loglog(ks, hd, "o-")
    kref = np.array([min(ks), max(ks)], dtype=float)
    ax.loglog(kref, hd[0]*ks[0]**2 * kref**-2, "k--", label="k^-2")
    ax.set(xlabel="k", ylabel="Hausdorff error (m)", title="E5: GPS trace")
    ax.legend(); ax.grid(True, which="both", alpha=0.3)
    plt.tight_layout()
    plt.savefig(Path(out_dir) / "fig_e5_gps.pdf")
    plt.close()
    print("-> fig_e5_gps.pdf")

def main():
    p = argparse.ArgumentParser()
    p.add_argument("--results", default="results")
    p.add_argument("--output",  default="figures")
    args = p.parse_args()
    os.makedirs(args.output, exist_ok=True)
    fig_e1e2(args.results, args.output)
    fig_e3(  args.results, args.output)
    fig_e4(  args.results, args.output)
    fig_e5(  args.results, args.output)

if __name__ == "__main__":
    main()
