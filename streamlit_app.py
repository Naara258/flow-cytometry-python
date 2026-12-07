"""Streamlit app for flow-cytometry-python.

Interactive version of the flow cytometry mini project: control-based
gating, percent positive and MFI. All data are SIMULATED in the app and
declared as simulated; no experimental data are presented. The simulated
ground truth is shown next to the gated readout so the gating logic can
be validated (default settings recover 32.3% positive vs 32% simulated).
"""

from __future__ import annotations

import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
import streamlit as st

st.set_page_config(page_title="Flow Cytometry Gating in Python", layout="wide")


def simulate_events(n_events: int, true_fraction: float, seed: int) -> pd.DataFrame:
    """Simulate log-normal fluorescence for negative and positive populations."""
    rng = np.random.default_rng(seed)
    n_pos = int(n_events * true_fraction)
    n_neg = n_events - n_pos
    negative = rng.lognormal(mean=2.0, sigma=0.45, size=n_neg)
    positive = rng.lognormal(mean=4.3, sigma=0.55, size=n_pos)
    fluorescence = np.concatenate([negative, positive])
    population = np.array(["negative"] * n_neg + ["positive"] * n_pos)
    fsc = rng.lognormal(mean=5.0, sigma=0.35, size=n_events) * (1 + 0.05 * np.log10(fluorescence))
    order = rng.permutation(n_events)
    return pd.DataFrame(
        {"fluorescence": fluorescence[order], "fsc": fsc[order], "true_population": population[order]}
    )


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


st.title("Flow Cytometry Gating in Python")
st.caption(
    "Learning project by Nadia Pedroza. All data are simulated and declared as such; "
    "no experimental data are presented."
)

with st.sidebar:
    st.header("Simulation and gate")
    true_pct = st.slider("Simulated positive events (%)", 1, 80, 32)
    percentile = st.slider("Gate percentile of negative control", 90.0, 99.9, 99.0, step=0.1)
    n_events = st.select_slider("Total events", options=[5_000, 10_000, 20_000, 50_000], value=20_000)
    seed = st.number_input("Random seed", value=7, step=1)

events = simulate_events(n_events, true_pct / 100, int(seed))
negative_control = events.loc[events.true_population == "negative", "fluorescence"].to_numpy()
threshold = float(np.percentile(negative_control, percentile))
summary = summarize(events, threshold)
detected = float(summary.loc[summary.gate == "positive", "percent_of_total"].iloc[0])
mfi_pos = float(summary.loc[summary.gate == "positive", "mfi_median"].iloc[0])

col1, col2, col3, col4 = st.columns(4)
col1.metric("Gate threshold", f"{threshold:.2f}")
col2.metric("Gated % positive", f"{detected:.1f}%")
col3.metric("Simulated truth", f"{true_pct}%")
col4.metric("Positive MFI (median)", f"{mfi_pos:.1f}")

st.write(
    f"Cohort: {len(events):,} simulated events "
    f"({int((events.true_population == 'negative').sum()):,} negative, "
    f"{int((events.true_population == 'positive').sum()):,} positive). "
    "Counts reconcile with the total; the gated readout is compared with the simulated truth above."
)

fig, ax = plt.subplots(figsize=(7, 4.2))
bins = np.logspace(0, 3.2, 70)
ax.hist(events.loc[events.true_population == "negative", "fluorescence"], bins=bins, alpha=0.65, label="Negative population (simulated)")
ax.hist(events.loc[events.true_population == "positive", "fluorescence"], bins=bins, alpha=0.65, label="Positive population (simulated)")
ax.axvline(threshold, color="crimson", linestyle="--", linewidth=1.4, label=f"Gate ({percentile:g}th pct of negative control)")
ax.set_xscale("log")
ax.set_xlabel("Fluorescence intensity (a.u., log scale)")
ax.set_ylabel("Events")
ax.set_title("Simulated flow cytometry: fluorescence histogram and gate")
ax.legend(frameon=False, fontsize=8)
fig.tight_layout()

fig2, ax2 = plt.subplots(figsize=(7, 4.2))
sample = events.sample(n=min(4000, len(events)), random_state=int(seed))
ax2.scatter(sample["fsc"], sample["fluorescence"], s=3, alpha=0.35)
ax2.axhline(threshold, color="crimson", linestyle="--", linewidth=1.4)
ax2.set_xscale("log")
ax2.set_yscale("log")
ax2.set_xlabel("Forward scatter (a.u., log scale)")
ax2.set_ylabel("Fluorescence intensity (a.u., log scale)")
ax2.set_title("Simulated cytogram: FSC vs fluorescence with gate")
fig2.tight_layout()

left, right = st.columns(2)
left.pyplot(fig)
right.pyplot(fig2)

st.subheader("Gating summary")
st.dataframe(summary, width="stretch")
st.download_button(
    "Download summary (CSV)",
    data=summary.to_csv(index=False),
    file_name="gating_summary.csv",
    mime="text/csv",
)

st.markdown(
    "Code: [github.com/Naara258/flow-cytometry-python](https://github.com/Naara258/flow-cytometry-python) · "
    "Author: Nadia Pedroza, immunologist and biochemist (MSc Immunology, IPN)."
)
