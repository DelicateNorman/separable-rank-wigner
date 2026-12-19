"""Exact order-three example from section 8."""

from pathlib import Path
import matplotlib as mpl

mpl.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.patches import Rectangle

ink = "#162f4c"
teal = "#02675c"
rust = "#ae4724"
mpl.rcParams.update(
    {
        "font.size": 11,
        "text.color": ink,
        "xtick.color": ink,
        "ytick.color": ink,
        "axes.labelcolor": ink,
    }
)
fig, (left, right) = plt.subplots(
    1, 2, figsize=(10.6, 3.5), gridspec_kw={"width_ratios": [0.9, 1.3]}
)
fig.subplots_adjust(left=0.015, right=0.985, wspace=0.22, bottom=0.18, top=0.79)
left.set(aspect="equal", xlim=(0, 4), ylim=(4, 0))
left.set_title("A   Order 3 interaction", weight="bold", loc="left", pad=17)
left.axis("off")
labels = [
    ["1/4", "1/4", "√6/12", "√3/3"],
    ["1/4", "1/4", "√6/4"],
    ["√6/12", "√6/4"],
    ["√3/3"],
]
for i, row in enumerate(labels):
    for j in range(4):
        color = ("#e1eff1" if i < 2 else "#bdded7") if i + j <= 3 else "#f3ebdf"
        left.add_patch(Rectangle((j, i), 1, 1, fc=color, ec="white", lw=2))
        left.text(
            j + 0.5,
            i + 0.5,
            row[j] if i + j <= 3 else "0",
            ha="center",
            va="center",
            color=ink if i + j <= 3 else "#8d5938",
            fontsize=11,
        )
left.text(2, 4.46, "Two independent high rows", ha="center", color=teal)
right.set_title("B   Required low-mode weight", weight="bold", loc="left", pad=17)
right.set_xlim(-0.5, 1.85)
right.set_ylim(0, 0.81)
right.spines[:].set_visible(False)
right.set_xticks([0, 1], ["First cut", "Second cut"])
right.set_yticks([0, 1 / 3, 2 / 3], ["0", "1/3", "2/3"])
right.tick_params(length=0)
right.grid(axis="y", color="#d2dade")
right.set_axisbelow(True)
right.bar([0, 1], [1 / 3, 2 / 3], 0.52, color=teal)
right.hlines(1 / 3, -0.38, 1.65, color=rust, lw=2.0, ls="--")
right.text(
    1.78, 0.31, "Rank ≤ 3", ha="right", va="top", color=rust, weight="bold", fontsize=9
)
right.text(0, 0.38, "1/3", ha="center", weight="bold")
right.text(1, 0.71, "2/3", ha="center", weight="bold")
right.text(1.34, 0.53, "Missing\nweight", color=rust, va="center", fontsize=10)
right.set_xlabel("One marked row cannot meet both cuts", labelpad=7)
fig.savefig(Path(__file__).with_name("rank.png"), facecolor="white", dpi=215)
