"""Generate a deterministic worked example and process a two-column trace."""
import argparse
import csv
import json
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

from src.contact_mechanics import hertz, reduced_modulus
from src.fracture import detect_drops
from src.plasticity import residual_fraction


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--input", type=Path, help="CSV with depth_nm,load_mN")
    args = parser.parse_args()
    config = json.loads(Path("simulations/demo.json").read_text())
    modulus = reduced_modulus(config["sample_GPa"] * 1e9, config["sample_nu"],
                              config["tip_GPa"] * 1e9, config["tip_nu"])
    radius = config["radius_um"] * 1e-6

    def baseline(h):
        return 1000 * hertz(h * 1e-9, radius, modulus)[0]

    out = Path("outputs" if args.input else "examples")
    out.mkdir(exist_ok=True)
    if args.input:
        with args.input.open(encoding="utf-8-sig") as f:
            rows = list(csv.DictReader(f))
        x = [float(row["depth_nm"]) for row in rows]
        y = [float(row["load_mN"]) for row in rows]
    else:
        x = list(range(101))
        y = [baseline(h) - (1.2 if h >= 55 else 0) -
             (1.8 if h >= 83 else 0) for h in x]
        with (out / "synthetic.csv").open("w", newline="") as f:
            writer = csv.writer(f)
            writer.writerow(["depth_nm", "load_mN"])
            writer.writerows(zip(x, y))
    if len(x) < 2:
        raise ValueError("At least two data points required")
    ref = [baseline(h) for h in x]
    events = dict(detect_drops(x, y, config["drop_threshold_mN"]))
    with (out / "analysis.csv").open("w", newline="") as f:
        writer = csv.writer(f)
        writer.writerow(["depth_nm", "load_mN", "hertz_mN", "deficit_fraction", "drop_mN"])
        for i, (h, p, q) in enumerate(zip(x, y, ref)):
            writer.writerow([h, p, q, residual_fraction(p, q) if q else "", events.get(i, "")])
    print(f"Candidate drops at depths (nm): {[x[i] for i in events]}")
    print(f"Maximum depth / radius = {max(x)*1e-9/radius:.4g}. Check Hertz applicability.")
    fig, ax = plt.subplots(figsize=(9, 4.8), layout="constrained")
    ax.plot(x, ref, "--", color="#74859a", label="Elastic Hertz reference")
    label = "Input trace" if args.input else "Synthetic trace"
    ax.plot(x, y, color="#006b72", lw=2.5, label=label)
    ax.scatter([x[i] for i in events], [y[i] for i in events],
               color="#cb5025", s=50, zorder=4, label="Candidate load drop")
    ax.set(xlabel="Depth (nm)", ylabel="Load (mN)")
    ax.set_title(f"{label}   /   {len(events)} candidate drops", loc="left", weight="bold")
    ax.spines[["right", "top"]].set_visible(False)
    ax.grid(axis="y", alpha=.2)
    ax.legend(frameon=False)
    fig.savefig((out if args.input else Path("figures")) / "load_depth.png", dpi=180)


if __name__ == "__main__":
    main()
