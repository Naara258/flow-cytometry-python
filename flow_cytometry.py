"""Flow cytometry mini project: gating, percent positive and MFI in Python.

Learning project with SIMULATED data, declared as such. It reproduces the
logic of a basic flow cytometry readout (negative control gate, percent
positive, median fluorescence intensity) without presenting any real
experimental data. Motivated by hands-on flow cytometry experience with
immunophenotyping and fluorescence readouts.
"""

from __future__ import annotations

from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd

RESULTS = Path(__file__).parent / "results"
SEED = 7
N_EVENTS = 20_000
TRUE_POSITIVE_FRACTION = 0.32  # simulation ground truth, for validation only


def simulate_events(seed: int = SEED) -> pd.DataFrame:
    """Simulate log-normal fluorescence for negative and positive populations."""
    rng = np.random.default_rng(seed)
    n_pos = int(N_EVENTS * TRUE_POSITIVE_FRACTION)
    n_neg = N_EVENTS - n_pos
    negative = rng.lognormal(mean=2.0, sigma=0.45, size=n_neg)
    positive = rng.lognormal(mean=4.3, sigma=0.55, size=n_pos)
    fluorescence = np.concatenate([negative, positive])
    population = np.array(["negative"] * n_neg + ["positive"] * n_pos)
    # Forward scatter loosely correlated with fluorescence, as in real cytograms.
    fsc = rng.lognormal(mean=5.0, sigma=0.35, size=N_EVENTS) * (1 + 0.05 * np.log10(fluorescence))
    order = rng.permutation(N_EVENTS)
    return pd.DataFrame(
        {"fluorescence": fluorescence[order], "fsc": fsc[order], "true_population": population[order]}
    )


def gate_threshold(negative_control: np.ndarray, percentile: float = 99.0) -> float:
    """Gate set from the negative control, as in routine cytometry practice."""
    return float(np.percentile(negative_control, percentile))


def summarize(events: pd.DataFrame, threshold: float) -> pd.DataFrame:
    """Percent positive and MFI (median + geometric mean) per gated population."""
    gated = events.assign(gate=np.where(events["fluorescence"] > threshold, "positive", "negative"))
    rows = []
    for name, sub in gated.groupby("gate"):
        rows.append(
            {
                "gate": name,
                "events": len(sub),
                "percent_of_total": 100 * len(sub) / len(gated),
                "mfi_median": float(sub["fluorescence"].median()),
                "mfi_geometric_mean": float(np.exp(np.log(sub["fluorescence"]).mean())),
            }
        )
    return pd.DataFrame(rows).sort_values("gate").reset_index(drop=True)


def plot_histogram(events: pd.DataFrame, threshold: float, path: Path) -> None:
    fig, ax = plt.subplots(figsize=(7, 4.2))
    bins = np.logspace(0, 3.2, 70)
    ax.hist(events.loc[events.true_population == "negative", "fluorescence"], bins=bins, alpha=0.65, label="Negative population (simulated)")
    ax.hist(events.loc[events.true_population == "positive", "fluorescence"], bins=bins, alpha=0.65, label="Positive population (simulated)")
    ax.axvline(threshold, color="crimson", linestyle="--", linewidth=1.4, label="Gate (99th pct of negative control)")
    ax.set_xscale("log")
    ax.set_xlabel("Fluorescence intensity (a.u., log scale)")
    ax.set_ylabel("Events")
    ax.set_title("Simulated flow cytometry: fluorescence histogram and gate")
    ax.legend(frameon=False, fontsize=8)
    fig.tight_layout()
    fig.savefig(path, dpi=200)
    plt.close(fig)


def plot_scatter(events: pd.DataFrame, threshold: float, path: Path) -> None:
    fig, ax = plt.subplots(figsize=(7, 4.2))
    sample = events.sample(n=4000, random_state=SEED)
    ax.scatter(sample["fsc"], sample["fluorescence"], s=3, alpha=0.35)
    ax.axhline(threshold, color="crimson", linestyle="--", linewidth=1.4)
    ax.set_xscale("log")
    ax.set_yscale("log")
    ax.set_xlabel("Forward scatter (a.u., log scale)")
    ax.set_ylabel("Fluorescence intensity (a.u., log scale)")
    ax.set_title("Simulated cytogram: FSC vs fluorescence with gate")
    fig.tight_layout()
    fig.savefig(path, dpi=200)
    plt.close(fig)


def main() -> None:
    RESULTS.mkdir(parents=True, exist_ok=True)
    events = simulate_events()
    negative_control = events.loc[events.true_population == "negative", "fluorescence"].to_numpy()
    threshold = gate_threshold(negative_control)
    summary = summarize(events, threshold)
    summary.to_csv(RESULTS / "gating_summary.csv", index=False)
    plot_histogram(events, threshold, RESULTS / "fluorescence_histogram.png")
    plot_scatter(events, threshold, RESULTS / "cytogram_fsc_fluorescence.png")
    detected = float(summary.loc[summary.gate == "positive", "percent_of_total"].iloc[0])
    print(f"Gate threshold (99th percentile of negative control): {threshold:.2f}")
    print(summary.to_string(index=False))
    print(f"\nSimulated ground truth: {TRUE_POSITIVE_FRACTION:.0%} positive; gated readout: {detected:.1f}% positive.")
    print("All data in this project are simulated for learning; no experimental data are presented.")


if __name__ == "__main__":
    main()
