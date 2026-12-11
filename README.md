# flow-cytometry-python

Basic flow cytometry analysis in Python: control-based gating, percent positive and median fluorescence intensity (MFI).

## What this project does

This is a small learning project that reproduces the logic of a routine flow cytometry readout with simulated data:

1. Simulates fluorescence events for a negative and a positive population (log-normal distributions, fixed seed).
2. Sets the positive gate from the 99th percentile of the negative control, as in standard cytometry practice.
3. Reports percent positive and MFI (median and geometric mean) per gated population.
4. Plots a fluorescence histogram with the gate and an FSC vs fluorescence cytogram.

## Live app

Try the interactive version: [Flow Cytometry Gating in Python](https://naara-flow-cytometry.streamlit.app/). In demo mode, move the sliders to change the simulated positive fraction and the gate percentile, and watch the gated readout track the simulated truth (with the default settings it recovers 32.3% positive against 32% simulated). The demo runs on simulated data declared as such, and the first load may take a few seconds while it wakes up.

## Use your own data

The app also analyzes your own measurements. Upload a CSV with one row per event, for example an export from your cytometer software or FlowJo. Multi-column exports work: pick the fluorescence channel (for example FITC-A or PE-A) and the app ignores the rest. Add a negative-control CSV (unstained or isotype) to set the gate from its percentile, or set the gate manually. You get percent positive, MFI (median and geometric mean), a histogram with the gate, and downloadable results. Compensated data with zero or negative events are kept and shown on a symlog scale. Example files (`example_sample.csv`, `example_negative_control.csv`) are included in this repository so you can try the workflow first. Uploaded files are held in memory for your app session and are not saved by the app; closing the session discards them. This is a learning and quick-analysis tool; it does not replace full analysis in dedicated cytometry software.

## Data

All data are simulated in the script and declared as simulated. No experimental data are presented. The simulation ground truth (32% positive events) is printed next to the gated readout so the gating logic can be validated.

## How to run

```bash
pip install -r requirements.txt
python flow_cytometry.py
```

Outputs are written to `results/`: `gating_summary.csv`, `fluorescence_histogram.png` and `cytogram_fsc_fluorescence.png`.

To run the interactive app locally:

```bash
streamlit run streamlit_app.py
```

## Background

I have hands-on experience with flow cytometry for immunophenotyping and fluorescence-based readouts in immunology and cancer cell biology research. This project translates that bench logic (negative controls, gates, MFI) into reproducible Python code as part of my bioinformatics learning portfolio.

## Author

Nadia Pedroza, immunologist and biochemist (MSc Immunology, IPN). GitHub: github.com/Naara258.

## License

MIT
