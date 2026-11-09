# Engine against Arbabi et al., Nat. Commun. 6, 7069 (2015), Fig. 1d: hexagonal lattice 800 nm,
# a-Si posts n 3.43, 940 nm tall, on fused silica, 1550 nm, light from the air side. Phase
# relative to D = 200 nm as in the figure.
import csv, sys
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

def load(name):
    rows = [r for r in csv.DictReader(open(name))]
    return [2 * float(r["radius"]) for r in rows], [float(r["T00"]) for r in rows], [float(r["phase_deg"]) / 360 for r in rows]

D, T, ph = load("hex_N9.csv")
Dr, Tr, _ = load("hex_resonance_N7.csv")
pts = sorted([(d, t) for d, t in zip(D, T) if not 390 <= d <= 460] + list(zip(Dr, Tr)))
p0 = ph[D.index(200)]
fig, ax = plt.subplots(figsize=(5, 3.6))
ax.plot([p[0] for p in pts], [p[1] for p in pts], color="#1f3b8a", label="Transmission")
ax.plot(D, [p - p0 if not 425 <= d <= 435 else float("nan") for d, p in zip(D, ph)], color="#e8742c", label="Phase/(2π)")
ax.axvspan(425, 437, color="0.85", zorder=0)  # the resonance, excluded as in the figure
ax.set(xlim=(200, 520), ylim=(0, 1.05), xlabel="Post diameter (nm)")
ax.legend(loc="center left")
fig.tight_layout()
fig.savefig(sys.argv[1] if len(sys.argv) > 1 else "fig1d_engine.png", dpi=150)
