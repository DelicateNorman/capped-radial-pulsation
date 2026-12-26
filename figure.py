"""Numerical illustration of two-layer examples at p=1/2."""

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
from example import profile, galerkin

plt.rcParams.update(
    {
        "axes.spines.right": False,
        "axes.spines.top": False,
        "axes.spines.left": False,
        "axes.spines.bottom": False,
        "font.size": 9,
        "axes.labelcolor": "#16304a",
        "text.color": "#16304a",
        "xtick.color": "#16304a",
        "ytick.color": "#16304a",
    }
)
fig, (ax, bx) = plt.subplots(1, 2, figsize=(8.2, 3.65), layout="constrained")
for b, c in zip([0.25, 0.125, 0.03125], ["#bd582f", "#6d83a0", "#00685e"]):
    x, v = profile(b, 1000, vector=True)
    w = 0.5 / (1 - b * b)
    m = (1 - w) * x**3 + w * np.minimum(1, (x / b) ** 3)
    label = r"$b=1/%d$" % int(1 / b)
    ax.plot(x, m, lw=2.2, color=c, label=label)
    bx.plot(x, v, lw=2.2, color=c)
    ax.scatter([b], [w + (1 - w) * b**3], color=c, s=20, zorder=4)
    bx.scatter([b], [v[1000]], color=c, s=20, zorder=4)
x = np.linspace(0, 1)
ax.plot(x, 0.5 + 0.5 * x**3, "--", color="#16304a", label="Point core")
for p in (ax, bx):
    p.set_xlabel("Radius")
    p.tick_params(length=0, pad=4)
    p.grid(axis="y", lw=0.6, alpha=0.5)
    p.set_ylim(-0.035, 1.04)
    p.set_xlim(-0.025, 1.025)
ax.legend(frameon=False, ncol=2, loc="lower right")
ax.set_title("Enclosed mass", weight="bold", loc="left")
bx.set_title(r"Relative displacement $f(r)/f(1)$", weight="bold", loc="left")
fig.savefig("core.png", dpi=200)
