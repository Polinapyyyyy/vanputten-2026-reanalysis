# Reanalysis of survival data in van Putten et al. (Nature Medicine, 2026)

This repository contains the reproduction code for the Matters Arising on:

> van Putten, J. et al. **Real-world clinical utility of tumor whole-genome sequencing in solid cancers.** Nature Medicine 32, 1286–1295 (2026). DOI: [10.1038/s41591-026-04280-2](https://doi.org/10.1038/s41591-026-04280-2)

## What this code does

The script `reproduce_analysis.py` performs the following analyses, which are reported in the Matters Arising:

1. **Reproduction** of the published hazard ratios in Fig. 5 (a, b, and c subgroup) from the released supplementary data.
2. **Proportional-hazards test** (Schoenfeld residuals) for the Fig. 5a contrast, both univariate and multivariable.
3. **Time-window hazard ratio** (early vs late follow-up) for the Fig. 5a contrast.
4. **Eligibility-landmark sensitivity sweep** for all three Fig. 5 contrasts, both unadjusted and adjusted for available baseline covariates (age, sex, number of prior systemic lines, biomarker-informed pretreatment, diagnosis category).

All analyses use only the publicly released supplementary data and reproduce the published HRs exactly at landmark = 0.

## How to run

### 1. Install dependencies

```
pip install -r requirements.txt
```

### 2. Download the data

Download Supplementary Information from the Nature Medicine article page:
https://www.nature.com/articles/s41591-026-04280-2

Place the file `41591_2026_4280_MOESM3_ESM.xlsx` (Supplementary Tables 1–7) in the same directory as the script.

### 3. Run

```
python reproduce_analysis.py
```

The full reproduction takes under one minute on a standard laptop.

## Expected output

See `expected_output.txt` for the full output of a successful run. Key results:

| Contrast | Paper HR | Reproduced HR | LM=90 HR | LM=180 HR |
|---|---|---|---|---|
| Fig. 5a (BIT+ vs BIT–) | 0.78 | 0.77 | 0.91 (p=0.40) | 0.98 (p=0.89) |
| Fig. 5b (BIT+ vs BIT–Rx–) | 0.60 | 0.61 | 0.92 (p=0.60) | 1.19 (p=0.35) |
| Fig. 5c subgroup (BIT+ vs BIT–Rx+, no prior Rx) | 0.52 | 0.49 | 0.52 (p=0.03) | 0.51 (p=0.04) |

## Citation

If you use this code, please cite:

> Shilo, P. Survival benefit attributable to whole-genome sequencing should be estimated under an immortal-time-aware design. Matters Arising on van Putten et al., Nature Medicine (in submission, 2026).

## License

MIT — see `LICENSE` file.

## Author

Polina Shilo, MD, MSc · Lahta Clinic Medical Center, St. Petersburg, Russia · polinashilo0@gmail.com
