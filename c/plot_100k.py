import numpy as np
import matplotlib.pyplot as plt
from pathlib import Path

folder = Path(__file__).resolve().parent

data = np.loadtxt(
    folder / "core_c_history.csv",
    delimiter=",",
    skiprows=1
)

time = data[:, 0]
delta = np.abs(data[:, 1])

plt.rcParams["path.simplify"] = False

delta[delta == 0] = np.nan
plt.figure(figsize=(14, 8))

plt.plot(
    time[1:],
    delta[1:],
    linewidth=1.2,
    label="Milky Way core"
)

plt.axhline(
    1e-3,
    color="red",
    linestyle="--",
    linewidth=1.5,
    label=r"Threshold $10^{-3}$"
)

plt.xscale("log")
plt.yscale("log")

plt.xlim(1e2, 1e5)
plt.ylim(1e-12, 2e-3)

plt.xlabel("Time [yr]", fontsize=15)
plt.ylabel(r"$|\Delta a/a_0|$", fontsize=15)

plt.title(
    "Neptune response to stellar flybys",
    fontsize=18
)

plt.xticks(fontsize=12)
plt.yticks(fontsize=12)

plt.grid(True, which="major", alpha=0.25)

plt.legend(loc="lower right", fontsize=13)

plt.tight_layout()

plt.savefig(
    folder / "core_100k.png",
    dpi=300
)

plt.show()
