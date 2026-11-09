# Engine against Zhou et al., Nano Lett. 18, 7529 (2018), Fig. 2b,c: a-Si posts 750 nm tall in
# PDMS (1.4), square lattice 600 nm; n_Si 3.547 at 1180 nm and 3.47 at 1680 nm.
import csv
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

fig, axes = plt.subplots(1, 2, figsize=(8, 3.4))
for ax, lam in zip(axes, (1180, 1680)):
    rows = list(csv.DictReader(open(f"single_{lam}_N11.csv")))
    r = [float(x["radius"]) for x in rows]
    ax.plot(r, [float(x["phase_deg"]) / 360 for x in rows], color="#1f5fa8", label="Phase/2π")
    ax.plot(r, [float(x["T00"]) for x in rows], color="#d9531e", label="Transmission")
    ax.set(xlim=(90, 250), ylim=(0, 1.25 if lam == 1180 else 1.0), xlabel="Post radius (nm)", title=f"{lam} nm")
    ax.legend(loc="upper left", fontsize=8)
fig.tight_layout()
fig.savefig("fig2bc_engine.png", dpi=130)
