import argparse
from pathlib import Path

import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt


N_RUNS = 100
DURATION = 100000
DT = 10
THRESHOLD = 1e-3


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("directory", type=Path)
    args = parser.parse_args()

    directory = args.directory
    plots = directory / "plots"
    plots.mkdir(exist_ok=True)

    time = np.arange(0, DURATION + DT, DT)

    full = []
    optimized = []
    runtime_full = []
    runtime_opt = []

    for i in range(1, N_RUNS + 1):
        run = directory / f"run_{i}"

        data_full = np.loadtxt(
            run / "history_full.csv",
            delimiter=",",
            skiprows=1,
            usecols=(0, 1)
        )

        data_opt = np.loadtxt(
            run / "history.csv",
            delimiter=",",
            skiprows=1,
            usecols=(0, 1)
        )

        if not np.array_equal(data_full[:, 0], time):
            raise ValueError(f"Incomplete original run {i}")

        if not np.array_equal(data_opt[:, 0], time):
            raise ValueError(f"Incomplete optimized run {i}")

        if not np.isfinite(data_full).all() or not np.isfinite(data_opt).all():
            raise ValueError(f"Invalid numerical values in run {i}")

        full.append(data_full[:, 1])
        optimized.append(data_opt[:, 1])

        with open(run / "runtime.txt") as f:
            lines = f.readlines()

        runtime_full.append(float(lines[0].split()[1]))
        runtime_opt.append(float(lines[1].split()[1]))

    full = np.array(full)
    optimized = np.array(optimized)

    runtime_full = np.array(runtime_full)
    runtime_opt = np.array(runtime_opt)

    final_full = full[:, -1]
    final_opt = optimized[:, -1]

    peak_full = np.max(np.abs(full), axis=1)
    peak_opt = np.max(np.abs(optimized), axis=1)

    crossed_full = np.abs(full) > THRESHOLD
    crossed_opt = np.abs(optimized) > THRESHOLD

    ever_full = np.maximum.accumulate(crossed_full, axis=1)
    ever_opt = np.maximum.accumulate(crossed_opt, axis=1)

    fraction_full = np.mean(ever_full, axis=0)
    fraction_opt = np.mean(ever_opt, axis=0)

    # Runtime comparison
    print("\nRuntime comparison:")
    print(f"Original mean:  {np.mean(runtime_full):.2f} s")
    print(f"Optimized mean: {np.mean(runtime_opt):.2f} s")
    print(f"Speedup: {np.sum(runtime_full) / np.sum(runtime_opt):.2f}x")
    print(f"Median individual speedup: "
          f"{np.median(runtime_full / runtime_opt):.2f}x")

    # Perturbation statistics
    print("\nPerturbation statistics:")
    print(f"{'Quantity':25s} {'Original':>14s} {'Optimized':>14s}")

    statistics = {
        "Mean signed": (np.mean(final_full), np.mean(final_opt)),
        "Mean absolute": (np.mean(np.abs(final_full)),
                          np.mean(np.abs(final_opt))),
        "Median absolute": (np.median(np.abs(final_full)),
                            np.median(np.abs(final_opt))),
        "Standard deviation": (np.std(final_full, ddof=1),
                               np.std(final_opt, ddof=1)),
        "RMS": (np.sqrt(np.mean(final_full**2)),
                np.sqrt(np.mean(final_opt**2))),
        "Mean peak": (np.mean(peak_full), np.mean(peak_opt))
    }

    for name, (original, opt) in statistics.items():
        print(f"{name:25s} {original:14.6e} {opt:14.6e}")

    # Paired differences
    difference = final_opt - final_full

    print("\nPaired final differences:")
    print(f"Mean signed difference: {np.mean(difference):.6e}")
    print(f"Mean absolute difference: {np.mean(np.abs(difference)):.6e}")
    print(f"Median absolute difference: {np.median(np.abs(difference)):.6e}")
    print(f"Maximum absolute difference: {np.max(np.abs(difference)):.6e}")

    # Threshold crossings
    c_full = ever_full[:, -1]
    c_opt = ever_opt[:, -1]

    print("\nThreshold crossings:")
    print(f"Original:  {np.sum(c_full)}/{N_RUNS}")
    print(f"Optimized: {np.sum(c_opt)}/{N_RUNS}")
    print(f"Both models: {np.sum(c_full & c_opt)}")
    print(f"Original only: {np.sum(c_full & ~c_opt)}")
    print(f"Optimized only: {np.sum(~c_full & c_opt)}")
    print(f"Neither: {np.sum(~c_full & ~c_opt)}")

    # First-crossing comparison for runs crossing in both models
    both = c_full & c_opt

    if np.any(both):
        first_full = time[np.argmax(crossed_full[both], axis=1)]
        first_opt = time[np.argmax(crossed_opt[both], axis=1)]

        print(f"Median absolute crossing-time difference: "
              f"{np.median(np.abs(first_opt - first_full)):.0f} yr")

    # Plot 1: Paired final perturbations
    plt.figure(figsize=(7, 7))

    limit = max(np.max(np.abs(final_full)),
                np.max(np.abs(final_opt)))

    plt.scatter(final_full, final_opt, alpha=0.7)
    plt.plot([-limit, limit], [-limit, limit],
             "k--", label="Perfect agreement")

    plt.xlabel(r"Original $\Delta a/a_0$")
    plt.ylabel(r"Optimized $\Delta a/a_0$")
    plt.xscale("symlog", linthresh=1e-5)
    plt.yscale("symlog", linthresh=1e-5)
    plt.xlim(-limit, limit)
    plt.ylim(-limit, limit)
    plt.legend()
    plt.tight_layout()
    plt.savefig(plots / "paired_perturbations.png", dpi=300)
    plt.close()

    # Plot 2: Absolute perturbation distributions
    abs_full = np.abs(final_full)
    abs_opt = np.abs(final_opt)

    combined = np.concatenate((abs_full, abs_opt))
    positive = combined[combined > 0]
    bins = np.geomspace(positive.min(), positive.max(), 20)

    plt.figure(figsize=(8, 5))
    plt.hist(abs_full, bins=bins, histtype="step",
             linewidth=2, label="Original")
    plt.hist(abs_opt, bins=bins, histtype="step",
             linewidth=2, label="Optimized")
    plt.axvline(THRESHOLD, color="black", linestyle="--")
    plt.xscale("log")
    plt.xlabel(r"$|\Delta a/a_0|$")
    plt.ylabel("Number of simulations")
    plt.legend()
    plt.tight_layout()
    plt.savefig(plots / "comparison_distribution.png", dpi=300)
    plt.close()

    # Plot 3: Average perturbation over time
    plt.figure(figsize=(9, 5))
    plt.plot(time / 1000, np.mean(np.abs(full), axis=0),
             label="Original mean")
    plt.plot(time / 1000, np.mean(np.abs(optimized), axis=0),
             label="Optimized mean")
    plt.plot(time / 1000, np.median(np.abs(full), axis=0),
             "--", label="Original median")
    plt.plot(time / 1000, np.median(np.abs(optimized), axis=0),
             "--", label="Optimized median")

    plt.axhline(THRESHOLD, color="black", linestyle=":")
    plt.xlabel("Time (kyr)")
    plt.ylabel(r"$|\Delta a/a_0|$")
    plt.legend()
    plt.tight_layout()
    plt.savefig(plots / "comparison_average.png", dpi=300)
    plt.close()

    # Plot 4: Cumulative threshold crossings
    plt.figure(figsize=(9, 5))
    plt.step(time / 1000, 100 * fraction_full,
             where="post", label="Original")
    plt.step(time / 1000, 100 * fraction_opt,
             where="post", label="Optimized")
    plt.xlabel("Time (kyr)")
    plt.ylabel("Simulations reaching threshold (%)")
    plt.legend()
    plt.tight_layout()
    plt.savefig(plots / "comparison_crossings.png", dpi=300)
    plt.close()


if __name__ == "__main__":
    main()

