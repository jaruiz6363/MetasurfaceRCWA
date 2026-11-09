# The 1180 nm resonance of Zhou et al.'s posts at r = 210 nm: transmission against wavelength by
# the engine's two rules and by MEEP (fdtd/zhou_resonance.py).
import csv
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt


def read(path, x, y):
    rows = list(csv.DictReader(open(path)))
    return [float(r[x]) for r in rows], [float(r[y]) for r in rows]


fig, ax = plt.subplots(figsize=(6.5, 3.6))
for res, color in ((80, "#bbbbbb"), (120, "#888888"), (160, "#000000")):
    ax.plot(*read(f"../../fdtd/results/zhou_resonance_res{res}.csv", "wavelength_nm", "T"), color=color,
            lw=1.2, label=f"MEEP, resolution {res}")
ax.plot(*read("spectrum_r210_N11.csv", "wavelength", "T00"), color="#1f5fa8", lw=1, ls="--")
ax.plot(*read("spectrum_r210_N15.csv", "wavelength", "T00"), color="#1f5fa8", lw=1.8, label="Normal vector, ±15")
ax.plot(*read("spectrum_r210_laurent_N11.csv", "wavelength", "T00"), color="#d9531e", lw=1, ls="--")
ax.plot(*read("spectrum_r210_laurent_N15.csv", "wavelength", "T00"), color="#d9531e", lw=1.8, label="Laurent, ±15")
ax.set(xlim=(1150, 1210), ylim=(0, 1.05), xlabel="Wavelength (nm)", ylabel="Transmission",
       title="r = 210 nm (dashed: ±11)")
ax.legend(loc="lower right", fontsize=8)
fig.tight_layout()
fig.savefig("resonance_engine_meep.png", dpi=130)
