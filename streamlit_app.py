"""Streamlit app for flow-cytometry-python.

Two modes:

- Demo (simulated data): interactive simulation with control-based
  gating, percent positive and MFI. All data are SIMULATED and declared
  as simulated; the simulated ground truth is shown next to the gated
  readout so the gating logic can be validated (default settings
  recover 32.3% positive vs 32% simulated).
- Use your own data: upload a CSV exported from a cytometer or FlowJo
  (multi-column exports work; pick the fluorescence channel), plus a
  negative-control CSV (or set a manual gate), and get percent
  positive, MFI, a histogram and downloadable results. Compensated
  data with zero or negative events are kept and shown on a symlog
  scale. Uploaded files are processed in the session only and are
  not stored.
"""

from __future__ import annotations

import io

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
    """Percent positive and MFI (median + geometric mean) per gated population.

    Both gated populations are always reported, even when one side of the
    gate is empty. The geometric mean uses positive values only (it is
    undefined at zero or below); the median and the percent positive use
    every finite value, so compensated data with zero or negative events
    are not silently dropped.
    """
    gated = events.assign(gate=np.where(events["fluorescence"] > threshold, "positive", "negative"))
    rows = []
    for name in ("negative", "positive"):
        sub = gated.loc[gated["gate"] == name, "fluorescence"]
        positive_values = sub[sub > 0]
        rows.append(
            {
                "gate": name,
                "events": int(len(sub)),
                "percent_of_total": 100 * len(sub) / len(gated) if len(gated) else 0.0,
                "mfi_median": float(sub.median()) if len(sub) else float("nan"),
                "mfi_geometric_mean": (
                    float(np.exp(np.log(positive_values).mean())) if len(positive_values) else float("nan")
                ),
                "gate_threshold": float(threshold),
            }
        )
    return pd.DataFrame(rows)


def read_numeric_columns(uploaded) -> tuple[pd.DataFrame | None, list[str], str | None]:
    """Read an uploaded CSV; return (frame, numeric columns, error message).

    Comma is tried first; semicolon and tab separated exports (also
    common from cytometer software) are detected from the header line.
    """
    try:
        raw = uploaded.getvalue()
    except Exception:
        try:
            uploaded.seek(0)
            raw = uploaded.read()
        except Exception:
            raw = b""
    if isinstance(raw, str):
        raw = raw.encode()
    if not raw or not raw.strip():
        return None, [], "The file is empty. Please upload a CSV with one row per event and a header row."
    try:
        frame = pd.read_csv(io.BytesIO(raw))
        if len(frame.columns) == 1:
            first_line = raw.splitlines()[0].decode("utf-8", errors="ignore") if raw.splitlines() else ""
            for sep in (";", "\t"):
                if sep in first_line:
                    frame = pd.read_csv(io.BytesIO(raw), sep=sep)
                    break
    except pd.errors.EmptyDataError:
        return None, [], "The file is empty. Please upload a CSV with one row per event and a header row."
    except Exception:
        return None, [], "The file could not be read as a CSV. Please upload a delimited text file (comma, semicolon or tab) with a header row."
    if frame.empty or len(frame.columns) == 0:
        return None, [], "The file is empty. Please upload a CSV with one row per event and a header row."
    numeric = []
    for col in frame.columns:
        coerced = pd.to_numeric(frame[col], errors="coerce")
        if coerced.notna().sum() >= 10:
            numeric.append(col)
    if not numeric:
        found = ", ".join(str(c) for c in frame.columns)
        return None, [], f"No numeric column with at least 10 values was found. Columns in the file: {found}."
    return frame, numeric, None


def column_values(frame: pd.DataFrame, column: str) -> tuple[np.ndarray, int]:
    """Finite values of a column, plus how many rows were excluded.

    Zero and negative values are kept: compensated cytometry data
    legitimately contain them, and dropping them would bias the percent
    positive. Only missing, non-numeric or non-finite rows are excluded.
    """
    values = pd.to_numeric(frame[column], errors="coerce").to_numpy(dtype=float)
    valid = values[np.isfinite(values)]
    return valid, int(len(values) - len(valid))


FLUORESCENCE_HINTS = (
    "fluor", "fitc", "pe-", "pe/", "pe ", "apc", "percp", "cy5", "cy7",
    "bv421", "bv510", "bv605", "bv711", "bv786", "alexa", "gfp", "mcherry",
    "yfp", "rfp", "comp-", "violet", "blue", "red", "green", "yellow",
)
SCATTER_TIME_HINTS = ("fsc", "ssc", "time", "event", "index")


def is_scatter_or_time(column: str) -> bool:
    name = str(column).lower()
    return any(hint in name for hint in SCATTER_TIME_HINTS)


def default_column(numeric: list[str]) -> int:
    """Prefer a fluorescence channel over scatter or time columns.

    Real exports list FSC-A and SSC-A before the fluorescence channels,
    so defaulting to the first numeric column would gate on scatter.
    """
    best_index, best_score = 0, -1
    for i, col in enumerate(numeric):
        name = str(col).lower()
        score = 0
        if any(hint in name for hint in FLUORESCENCE_HINTS):
            score += 2
        if is_scatter_or_time(col):
            score -= 3
        if score > best_score:
            best_index, best_score = i, score
    return best_index


def example_csvs() -> tuple[bytes, bytes]:
    """Example sample and negative-control CSVs from the validated simulation."""
    events = simulate_events(20_000, 0.32, 7)
    sample = events[["fluorescence"]].rename(columns={"fluorescence": "fluorescence_intensity"})
    control = events.loc[events.true_population == "negative", ["fluorescence"]].rename(
        columns={"fluorescence": "fluorescence_intensity"}
    )
    return sample.to_csv(index=False).encode(), control.to_csv(index=False).encode()


def _symlog_transform(values: np.ndarray, linthresh: float) -> np.ndarray:
    return np.sign(values) * np.log10(1 + np.abs(values) / linthresh)


def _symlog_inverse(transformed: np.ndarray, linthresh: float) -> np.ndarray:
    return np.sign(transformed) * linthresh * (10 ** np.abs(transformed) - 1)


def histogram_png(sample: np.ndarray, control: np.ndarray | None, threshold: float, title: str) -> bytes:
    """Histogram with gate; log scale, or symlog when data reach zero or below."""
    fig, ax = plt.subplots(figsize=(7, 4.2))
    combined = sample if control is None or len(control) == 0 else np.concatenate([sample, control])
    lo = min(float(combined.min()), threshold)
    hi = max(float(combined.max()), threshold)
    if lo > 0:
        bins = np.logspace(np.log10(max(lo / 2, 1e-3)), np.log10(hi * 2), 70)
        scale_label = "log scale"
        ax.set_xscale("log")
    else:
        # A generous linear region around zero keeps the compensated
        # negative population readable, like a biexponential display.
        linthresh = float(np.percentile(np.abs(combined), 50)) if len(combined) else 1.0
        linthresh = max(linthresh, 1e-3)
        edges_t = np.linspace(_symlog_transform(np.array([lo]), linthresh)[0],
                               _symlog_transform(np.array([hi]), linthresh)[0], 70)
        bins = _symlog_inverse(edges_t, linthresh)
        scale_label = "symlog scale (compensated data)"
        ax.set_xscale("symlog", linthresh=linthresh)
    if control is not None and len(control) > 0:
        ax.hist(control, bins=bins, alpha=0.55, label="Negative control")
    ax.hist(sample, bins=bins, alpha=0.65, label="Sample")
    ax.axvline(threshold, color="crimson", linestyle="--", linewidth=1.4, label=f"Gate ({threshold:.2f})")
    ax.set_xlabel(f"Fluorescence intensity (a.u., {scale_label})")
    ax.set_ylabel("Events")
    ax.set_title(title)
    ax.legend(frameon=False, fontsize=8)
    fig.tight_layout()
    buf = io.BytesIO()
    fig.savefig(buf, format="png", dpi=150)
    plt.close(fig)
    return buf.getvalue()


st.title("Flow Cytometry Gating in Python")
st.caption(
    "Learning project by Nadia Pedroza. The demo uses simulated data, declared as such; "
    "the own-data mode analyzes files you upload in this session."
)

with st.sidebar:
    st.header("Mode")
    mode = st.radio("Choose a mode", ["Demo (simulated data)", "Use your own data"])

if mode == "Demo (simulated data)":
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

else:
    st.subheader("Analyze your own data")
    st.write(
        "Upload a CSV with one row per event, for example an export from your cytometer "
        "software or FlowJo. Multi-column exports work: pick the fluorescence channel "
        "(for example FITC-A or PE-A) and the app ignores the rest. Add a negative-control "
        "CSV (unstained or isotype) to set the gate from its percentile, or set the gate "
        "manually. Compensated data with zero or negative events are kept. Files are "
        "processed in this session only and are not stored; closing the tab discards them."
    )

    example_sample, example_control = example_csvs()
    ex1, ex2 = st.columns(2)
    ex1.download_button("Download example sample CSV", data=example_sample, file_name="example_sample.csv", mime="text/csv")
    ex2.download_button("Download example negative control CSV", data=example_control, file_name="example_negative_control.csv", mime="text/csv")

    sample_file = st.file_uploader("Sample CSV", type=["csv", "txt"])
    control_file = st.file_uploader("Negative control CSV (optional)", type=["csv", "txt"])

    if sample_file is None:
        st.info("Upload a sample CSV to begin, or download the example files above to try the workflow.")
    else:
        sample_frame, sample_numeric, sample_error = read_numeric_columns(sample_file)
        if sample_error:
            st.error(f"Sample file: {sample_error}")
            st.stop()
        sample_column = st.selectbox(
            "Fluorescence column (sample)", sample_numeric, index=default_column(sample_numeric)
        )
        sample_values, sample_excluded = column_values(sample_frame, sample_column)
        if is_scatter_or_time(sample_column):
            st.warning(
                f"\"{sample_column}\" looks like a scatter or time channel, not fluorescence. "
                "Pick your fluorescence channel (for example FITC-A or PE-A) unless you really mean to gate on scatter."
            )
        if len(sample_values) < 10:
            st.error("The selected sample column has fewer than 10 numeric values, so no gate can be applied.")
            st.stop()

        control_values: np.ndarray | None = None
        if control_file is not None:
            control_frame, control_numeric, control_error = read_numeric_columns(control_file)
            if control_error:
                st.error(f"Negative control file: {control_error}")
                st.stop()
            control_index = control_numeric.index(sample_column) if sample_column in control_numeric else default_column(control_numeric)
            control_column = st.selectbox("Fluorescence column (negative control)", control_numeric, index=control_index)
            control_values, control_excluded = column_values(control_frame, control_column)
            if len(control_values) < 10:
                st.error("The selected negative-control column has fewer than 10 numeric values, so no gate can be derived from it.")
                st.stop()

        if control_values is not None:
            gate_percentile = st.slider("Gate percentile of negative control", 90.0, 99.9, 99.0, step=0.1)
            threshold = float(np.percentile(control_values, gate_percentile))
            gate_note = f"Gate set at the {gate_percentile:g}th percentile of your negative control ({len(control_values):,} events)."
        else:
            threshold = float(
                st.number_input(
                    "Manual gate threshold (fluorescence units)",
                    value=float(np.median(sample_values)),
                    step=1.0,
                )
            )
            gate_note = "Gate set manually. Upload a negative control to derive the gate from its percentile instead."

        events = pd.DataFrame({"fluorescence": sample_values})
        summary = summarize(events, threshold)
        positive_rows = summary.loc[summary.gate == "positive", "percent_of_total"]
        detected = float(positive_rows.iloc[0]) if len(positive_rows) else 0.0
        mfi_rows = summary.loc[summary.gate == "positive", "mfi_median"]
        mfi_pos = float(mfi_rows.iloc[0]) if len(mfi_rows) else float("nan")

        col1, col2, col3, col4 = st.columns(4)
        col1.metric("Gate threshold", f"{threshold:.2f}")
        col2.metric("Gated % positive", f"{detected:.1f}%")
        col3.metric("Events analyzed", f"{len(sample_values):,}")
        col4.metric("Positive MFI (median)", f"{mfi_pos:.1f}" if np.isfinite(mfi_pos) else "n/a")

        st.write(gate_note)
        nonpositive = int((sample_values <= 0).sum())
        if nonpositive:
            st.write(
                f"{nonpositive:,} events are zero or negative (typical after compensation) and are kept in the "
                "analysis; the histogram uses a symlog scale and the geometric mean uses positive values only."
            )
        if sample_excluded:
            st.write(f"{sample_excluded:,} sample rows were excluded (missing or non-numeric values).")

        png = histogram_png(sample_values, control_values, threshold, "Your data: fluorescence histogram and gate")
        st.image(png, caption="Fluorescence histogram with gate (log scale)")

        st.subheader("Gating summary")
        st.dataframe(summary, width="stretch")
        dl1, dl2 = st.columns(2)
        dl1.download_button(
            "Download summary (CSV)",
            data=summary.to_csv(index=False),
            file_name="gating_summary.csv",
            mime="text/csv",
        )
        dl2.download_button(
            "Download histogram (PNG)",
            data=png,
            file_name="gating_histogram.png",
            mime="image/png",
        )

st.markdown(
    "Code: [github.com/Naara258/flow-cytometry-python](https://github.com/Naara258/flow-cytometry-python) · "
    "Author: Nadia Pedroza, immunologist and biochemist (MSc Immunology, IPN)."
)
