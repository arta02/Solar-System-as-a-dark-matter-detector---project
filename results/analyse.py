import argparse
from pathlib import Path
import numpy as np
import matplotlib.pyplot as plt

DURATION = 100000
DT = 10
N_RUNS = 100
THRESHOLD = 1e-3


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("directory", type=Path)
    args = parser.parse_args()
    directory = args.directory
    plots = directory / "plots"
    plots.mkdir(exist_ok=True)

    # Read all simulations
    time = np.arange(0, DURATION + DT, DT)
    histories = []

    for i in range(1, N_RUNS + 1):
        path = directory / f"run_{i}" / "history.csv"
        data = np.loadtxt(
            path,
            delimiter=",",
            skiprows=1,
            usecols=(0, 1)
        )

        histories.append(data[:, 1])
    delta = np.array(histories)
    abs_delta = np.abs(delta)

    # Final perturbation of each simulation
    final = delta[:, -1]
    final_abs = np.abs(final)

    # Average perturbations over time
    mean_signed = np.mean(delta, axis=0)
    mean_abs = np.mean(abs_delta, axis=0)
    median_abs = np.median(abs_delta, axis=0)    
    rms = np.sqrt(np.mean(delta**2, axis=0))

    # Maximum perturbation of each simulation
    peak = np.max(abs_delta, axis=1)

    # First sampled threshold crossing
    crossed = abs_delta > THRESHOLD
    ever_crossed = np.maximum.accumulate(crossed, axis=1)
    crossing_fraction = np.mean(ever_crossed, axis=0)
    n_crossed = np.count_nonzero(ever_crossed[:, -1])
    
    # Identify the five strongest simulations
    strongest = np.argsort(peak)[-5:][::-1]

    print("\nFive strongest simulations:")

    for i in strongest:
        peak_time = time[np.argmax(abs_delta[i])]

        jump_index = np.argmax(np.abs(np.diff(delta[i]))) + 1
        jump_time = time[jump_index]

        print(
            f"Run {i + 1}: "
            f"Final = {final[i]:.6e}, "
            f"Peak = {peak[i]:.6e}, "
            f"Peak time = {peak_time:.0f} yr, "
            f"Largest jump at = {jump_time:.0f} yr"
        )


    # Statistics
    print(f"Completed simulations: {len(delta)}")
    print(f"Duration: {time[-1]:,.0f} years")
    print("\nFinal perturbation statistics:")
    print(f"Mean signed:    {np.mean(final):.6e}")
    print(f"Mean absolute:  {np.mean(final_abs):.6e}")
    print(f"Median absolute:{np.median(final_abs):.6e}")
    print(f"Standard dev.:  {np.std(final, ddof=1):.6e}")
    print(f"RMS:            {rms[-1]:.6e}")
    print("\nPeak perturbation statistics:")
    print(f"Mean peak:      {np.mean(peak):.6e}")
    print(f"Maximum peak:   {np.max(peak):.6e}")
    print("\nThreshold statistics:")
    print(f"Crossings: {n_crossed}/{N_RUNS}")
    print(f"Percentage: {100 * crossing_fraction[-1]:.1f}%")

    # Plot 1: Final signed perturbation distribution
    plt.figure(figsize=(8, 5))
    plt.hist(final, bins=15, edgecolor="black")
    plt.axvline(np.mean(final), color="red",
                linestyle="--", label="Mean")
    plt.xlabel(r"$\Delta a/a_0$")
    plt.ylabel("Number of simulations")
    plt.legend()
    plt.tight_layout()
    plt.savefig(plots / "distribution_signed.png", dpi=300)
    plt.close()

    # Plot 2: Final absolute perturbation distribution
    positive = final_abs[final_abs > 0]
    bins = np.geomspace(positive.min(), positive.max(), 20)
    plt.figure(figsize=(8, 5))
    plt.hist(positive, bins=bins, edgecolor="black")
    plt.axvline(np.mean(final_abs), color="red",linestyle="--", label="Mean")
    plt.axvline(np.median(final_abs), color="green", linestyle="--", label="Median")
    plt.axvline(THRESHOLD, color="black", linestyle=":", label="Critical threshold")

    plt.xscale("log")
    plt.xlabel(r"$|\Delta a/a_0|$")
    plt.ylabel("Number of simulations")
    plt.legend()
    plt.tight_layout()
    plt.savefig(plots / "distribution_absolute.png", dpi=300)
    plt.close()
    
   # Plot 3: Average perturbation over time
    plt.figure(figsize=(9, 5))
    plt.plot(time / 1000, mean_abs, label="Mean absolute")
    plt.plot(time / 1000, rms, label="RMS")
    plt.axhline(THRESHOLD, color="black",
                linestyle="--", label="Critical threshold")
    plt.xlabel("Time (kyr)")
    plt.ylabel(r"$|\Delta a/a_0|$")
    plt.legend()
    plt.tight_layout()
    plt.savefig(plots / "average_perturbation.png", dpi=300)
    plt.plot(time / 1000, median_abs, label="Median absolute")
    plt.close()

    # Plot 4: Cumulative threshold crossing percentage
    plt.figure(figsize=(9, 5))
    plt.step(time / 1000, 100 * crossing_fraction, where="post")
    plt.xlabel("Time (kyr)")
    plt.ylabel("Simulations reaching threshold (%)")
    plt.ylim(0, 100)
    plt.tight_layout()
    plt.savefig(plots / "threshold_crossings.png", dpi=300)
    plt.close()

    print(f"\nPlots saved in {plots}")


if __name__ == "__main__":
    main()
