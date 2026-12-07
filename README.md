# flow-cytometry-python

Basic flow cytometry analysis in Python: control-based gating, percent positive and median fluorescence intensity (MFI).

## What this project does

This is a small learning project that reproduces the logic of a routine flow cytometry readout with simulated data:

1. Simulates fluorescence events for a negative and a positive population (log-normal distributions, fixed seed).
2. Sets the positive gate from the 99th percentile of the negative control, as in standard cytometry practice.
3. Reports percent positive and MFI (median and geometric mean) per gated population.
4. Plots a fluorescence histogram with the gate and an FSC vs fluorescence cytogram.

## Live app

Try the interactive version: [Flow Cytometry Gating in Python](https://naara-flow-cytometry.streamlit.app/). Move the sliders to change the simulated positive fraction and the gate percentile, and watch the gated readout track the simulated truth (with the default settings it recovers 32.3% positive against 32% simulated). The app runs on simulated data declared as such, and the first load may take a few seconds while it wakes up.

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
