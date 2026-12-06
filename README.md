# flow-cytometry-python

Basic flow cytometry analysis in Python: control-based gating, percent positive and median fluorescence intensity (MFI).

## What this project does

This is a small learning project that reproduces the logic of a routine flow cytometry readout with simulated data:

1. Simulates fluorescence events for a negative and a positive population (log-normal distributions, fixed seed).
2. Sets the positive gate from the 99th percentile of the negative control, as in standard cytometry practice.
3. Reports percent positive and MFI (median and geometric mean) per gated population.
4. Plots a fluorescence histogram with the gate and an FSC vs fluorescence cytogram.

## Data

All data are simulated in the script and declared as simulated. No experimental data are presented. The simulation ground truth (32% positive events) is printed next to the gated readout so the gating logic can be validated.

## How to run

```bash
pip install pandas numpy matplotlib
python flow_cytometry.py
```

Outputs are written to `results/`: `gating_summary.csv`, `fluorescence_histogram.png` and `cytogram_fsc_fluorescence.png`.

## Background

I have hands-on experience with flow cytometry for immunophenotyping and fluorescence-based readouts in immunology and cancer cell biology research. This project translates that bench logic (negative controls, gates, MFI) into reproducible Python code as part of my bioinformatics learning portfolio.

## Author

Nadia Pedroza, immunologist and biochemist (MSc Immunology, IPN). GitHub: github.com/Naara258.

## License

MIT
