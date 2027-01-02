import numpy as np
import matplotlib.pyplot as plt
from matplotlib.ticker import LogLocator

paths = {
    "30k": "results/61887714/run_1_reference/history.csv",
    "10k": "results/61887732/run_4_remove10k/history.csv"
}

labels = {
    "30k": "Removal at 30,000 AU",
    "10k": "Removal at 10,000 AU"
}

colors = {
    "30k": "steelblue",
    "10k": "darkred"
}

data = {}

for key, path in paths.items():
    t, delta = np.loadtxt(
        path,
        delimiter=",",
        skiprows=1,
        usecols=(0, 1),
        unpack=True
    )

    delta = np.abs(delta)
    valid = (t > 0) & (delta > 0) & np.isfinite(delta)

    data[key] = (t[valid], delta[valid])


def make_plot(methods, filename):

    fig, ax = plt.subplots(figsize=(10, 5))

    for key in methods:
        t, delta = data[key]

        ax.loglog(
            t, delta,
            color=colors[key],
            linewidth=0.9,
            label=labels[key],
            rasterized=True
        )

    ax.axhline(
        1e-3,
        color="black",
        linestyle="-.",
        linewidth=1,
        label=r"$\tilde{a}_c=10^{-3}$"
    )

    ax.set_xlim(1e2, 1e9)
    ax.set_ylim(1e-15, 1e2)

    ax.set_yticks([
        1e-15, 1e-12, 1e-9,
        1e-6, 1e-3, 1e0
    ])

    ax.xaxis.set_major_locator(LogLocator(base=10))

    ax.set_xlabel("Time [yrs]", fontsize=14)
    ax.set_ylabel(r"$|\Delta a/a_0|$", fontsize=14)

    ax.grid(True, which="major", alpha=0.25)
    ax.grid(True, which="minor", axis="x", alpha=0.12)

    ax.legend(loc="upper left", fontsize=11)

    fig.tight_layout()

    fig.savefig(filename + ".png", dpi=300)
    fig.savefig(filename + ".pdf")

    plt.close(fig)


# Individual reference simulation
make_plot(["30k"], "figure2_core_30k")

# Individual optimized simulation
make_plot(["10k"], "figure2_core_10k")

# Combined comparison
make_plot(["30k", "10k"], "figure2_core_comparison")

print("All three figures generated successfully.")
