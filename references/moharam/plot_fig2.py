# Engine against Moharam et al., JOSA A 12, 1068 (1995), Fig. 2: the transmitted -1 order of a
# binary grating (ridges n 2.04, fill 0.5, on n 2.04, from air) at 10 degrees, against depth.
import csv
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

rows = list(csv.DictReader(open("fig2_engine.csv")))
fig, axes = plt.subplots(2, 2, figsize=(8, 6), sharey=True)
for row, period in enumerate(("1", "10")):
    for col, (lo, hi) in enumerate(((0, 5), (45, 50))):
        ax = axes[1 - row][col]
        sel = [r for r in rows if r["period"] == period and lo <= float(r["d"]) <= hi]
        d = [float(r["d"]) for r in sel]
        for key, style in (("TE", "--"), ("TM", "-"), ("conical", "-.")):
            ax.plot(d, [float(r[key]) for r in sel], "k" + style, lw=0.9, label=key)
        ax.set(xlim=(lo, hi), ylim=(0, 1), xlabel="Normalized groove depth, d/λ")
        ax.text(lo + 0.3, 0.88, f"Λ = {period}λ")
axes[0][0].legend(loc="upper right")
for a in axes[:, 0]:
    a.set_ylabel("Diffraction efficiency, DE")
fig.tight_layout()
fig.savefig("fig2_engine.png", dpi=130)
