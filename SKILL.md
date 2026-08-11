---
name: eis-activation-energy
description: >-
  Calculate activation energies from Electrochemical Impedance Spectroscopy (EIS)
  data for battery systems. Use when users mention EIS, impedance spectroscopy,
  activation energy, Arrhenius plots, Rsei, Rct, SEI resistance, charge transfer
  resistance, Nyquist plots, temperature-dependent impedance, CHI660E data,
  活化能, 阻抗, 阿伦尼乌斯, 变温阻抗, or folders of .txt EIS data at multiple
  temperatures that need activation-energy extraction.
---

# EIS Activation Energy Analysis

## Portable distribution

Send the entire `eis-activation-energy/` directory, never `SKILL.md` alone. The package must retain:

```
eis-activation-energy/
  SKILL.md
  requirements.txt
  agents/openai.yaml
  scripts/eis_activation.py
  scripts/generate_eis_report.py
  scripts/run_eis_pipeline.py
  references/data_layout.md
  references/lithium_metal_validation.md
```

The recipient needs Python 3.9+ and must install the bundled dependencies:

```powershell
python -m pip install -r eis-activation-energy/requirements.txt
```

Read `references/data_layout.md` before running the pipeline. With their data arranged as `data/<group>/<sample>/<temperature>.txt`, one command produces JSON, all PNG figures, and the Chinese HTML report:

```powershell
python eis-activation-energy/scripts/run_eis_pipeline.py data --output-dir output
```

Use `--groups Li ZIF` to process only selected groups. Use `--skip-fit` only when the matching result JSON files already exist and the goal is to regenerate figures/report.

## Primary workflow: fit, figures, and HTML report

Treat PNG figures and the HTML report as required deliverables. JSON is an intermediate, auditable result and is not sufficient by itself.

Run the fitting script once per top-level group, then generate all figures and the HTML report from the resulting JSON files:

```powershell
$groups = 'Li', 'MX', 'MP', 'HG', 'ZIF'
foreach ($group in $groups) {
  python scripts/eis_activation.py $group --output "output/${group}_activation_energy.json"
}

python scripts/generate_eis_report.py . `
  --results output/Li_activation_energy.json output/MX_activation_energy.json `
            output/MP_activation_energy.json output/HG_activation_energy.json `
            output/ZIF_activation_energy.json `
  --output-dir output
```

Require this output layout:

```
output/
  *_activation_energy.json
  group_activation_energy.png
  nyquist/<group>_<sample>.png
  arrhenius/<group>_<sample>.png
  EIS_Activation_Energy_Report.html
```

The Nyquist images must overlay each raw spectrum with its CNLS model curve. The individual Arrhenius images must show both Rsei and Rct, Ea, R2, and the regression-derived 95% Ea interval. The group comparison must include only samples with positive Ea for both terms and Arrhenius R2 >= 0.90; use replicate SD for its error bars and state exclusions in the HTML report.

When the purpose is experimental screening, make `all_samples_activation_energy.png` the primary figure: plot every sample individually, draw Rsei and Rct side by side, use each regression's 95% confidence interval as its error bar, and retain low-quality samples as gray hatched bars rather than deleting them. Generate the HTML in Chinese (`lang="zh-CN"`), put the full-sample figure before any aggregate view, and arrange each sample's Nyquist and Arrhenius images as a paired card under its group heading.

Before reporting a mechanistic conclusion, inspect every Nyquist overlay and flag overlap, a low-frequency diffusion tail, bound-hitting CPE parameters, negative Ea, or unresolved arcs. Do not use ZView `*-fitting.txt` exports as source data or create a synthetic Rsei/Rct split from a single unresolved arc.

Analyze temperature-dependent EIS data to extract SEI film resistance (Rsei) and charge transfer resistance (Rct), then calculate Arrhenius activation energies for lithium metal battery systems.

## Legacy reference

The full analysis pipeline: **Parse → Fit → Validate → Plot → Report**

1. Parse CHI660E `.txt` files from sample/temperature folder structure
2. Fit each spectrum with R0 + Rsei//CPEsei + Rct//CPEdl equivalent circuit
3. Calculate Arrhenius activation energies via ln(1/R) vs 1/T linear regression
4. Validate results against Li-metal battery physical benchmarks
5. Generate Nyquist plots, Arrhenius plots, and summary comparison charts
6. Produce an HTML report with methods, formulas, results, and references

## Data Structure

EIS data from CHI660E potentiostats in `.txt` format:
```
Freq/Hz, Z'/ohm, Z"/ohm, Z/ohm, Phase/deg
9.995e+4, 3.616e+0, -2.533e-1, 3.625e+0, -4.0
...
```

**Folder organization:** `SampleName/Temperature.txt` (e.g., `MP/13/30.txt`, `Li/1/50.txt`, `ZIF/3/70.txt`) where temperature is in Celsius (typically 30, 40, 50, 60, 70).

**Encoding:** CHI660E files from Chinese Windows systems are typically GBK-encoded. The scripts automatically handle GBK and UTF-8 with error replacement.

## Step 1: Run the Fitting Script

```bash
python scripts/eis_activation.py <data_directory> \
  --samples Group1/1 Group1/2 Group2/1 \
  --temperatures 30 40 50 60 70 \
  --output results.json
```

If `--samples` is omitted, all subdirectories in the data directory are processed automatically.

**What the script does:**
- Parses all EIS files for specified samples and temperatures
- Fits each spectrum with equivalent circuit: **R0 + Rsei//CPEsei + Rct//CPEdl**
- Uses multi-step CNLS fitting: R0 estimate → semicircle segmentation → initial parameter estimation → TRF refinement with 1/|Z| weighting
- Extracts Rsei and Rct values at each temperature
- Performs Arrhenius linear regression: ln(1/R) vs 1/T
- Calculates activation energy: Ea = -slope × R_gas (in kJ/mol)
- Validates results against known Li-metal battery ranges with warnings and notes

## Step 2: Generate Plots

```bash
python plot_eis_results.py <results.json> <data_directory> --output-dir ./plots
```

Generates four plot types:
- **Nyquist grid** — all samples, all temperatures overlaid with coolwarm color scale
- **Individual Arrhenius plots** — one per sample, Rsei (left) + Rct (right) panels
- **Combined Arrhenius plots** — all samples Rsei/Rct on single panels with color-coded groups
- **Summary bar chart** — Ea comparison with error bars, group separators, and typical range shading

For multi-group data (e.g., MP + Li + ZIF), use a unified plotting script that color-codes groups differently and adds vertical divider lines.

## Step 3: Generate HTML Report

Create a comprehensive, self-contained HTML report with embedded CSS containing:

1. **Methodology** — equivalent circuit with full equations, Arrhenius derivation, CNLS fitting strategy
2. **Results** — summary table (Ea, R², flags per sample), group statistics (mean ± σ), temperature-dependent R tables
3. **Figures** — Nyquist grid, combined Arrhenius, summary bar chart, selected individual plots
4. **Discussion** — group comparison (MP vs Li vs ZIF), SEI vs CT kinetics, outlier analysis with recommendations
5. **References** — key literature (Peled & Menkin 2017, Xu 2014, Aurbach 2002, Barsoukov 2018, Orazem 2017, Lu/Archer 2014, etc.)

Reference plot images using relative `<img src="plots/...">` paths so the HTML works alongside the plots directory.

## Equivalent Circuit Model

```
R0 + Rsei//CPEsei + Rct//CPEdl
```

| Element | Physical meaning | Typical values (Li-metal) |
|---------|-----------------|---------------------------|
| R0 | Ohmic resistance (electrolyte + contacts) | 2–8 Ω |
| Rsei | SEI film resistance (high-frequency semicircle) | 5–400 Ω (T-dependent) |
| CPEsei | SEI constant phase element (Qsei, nsei) | n ≈ 0.7–0.9 |
| Rct | Charge transfer resistance (mid-frequency semicircle) | 5–400 Ω (T-dependent) |
| CPEdl | Double layer CPE (Qdl, ndl) | n ≈ 0.7–0.85 |

**CPE impedance:** Z_CPE(ω) = 1 / [Q · (jω)^n]

**R//CPE impedance:** Z_R//CPE(ω) = R / [1 + R·Q·(jω)^n]

**Full model:** Z(ω) = R0 + Rsei/[1+Rsei·Qsei·(jω)^nsei] + Rct/[1+Rct·Qdl·(jω)^ndl]

## Arrhenius Analysis

**Fundamental equation:** 1/R = A · exp(-Ea / R_gas·T)

**Linearized:** ln(1/R) = ln(A) - (Ea / R_gas) · (1/T)

**Plot:** ln(1/R) vs 1000/T → slope = -Ea/(1000·R_gas) → Ea = -slope × R_gas

**Constants:** R_gas = 8.314 J/(mol·K); T(K) = T(°C) + 273.15; F = 96485.33 C/mol

**Units:** Ea (kJ/mol) = Ea (J/mol) / 1000; Ea (eV) = Ea (J/mol) / F

## Validation Criteria for Li-Metal Batteries

| Parameter | Expected range | Red flag | Physical meaning if out of range |
|-----------|---------------|----------|----------------------------------|
| Ea_Rsei | 20–60 kJ/mol | < 15 or > 65 kJ/mol | Too low: metallic conduction; Too high: thick resistive SEI |
| Ea_Rct | 40–80 kJ/mol | < 30 or > 90 kJ/mol | Too low: CT not resolved; Too high: diffusion contamination |
| Arrhenius R² | > 0.95 | < 0.90 | Non-Arrhenius, SEI evolution, or poor thermal equilibration |
| CPE exponent n | 0.7–0.9 | < 0.5 or = 1.0 | Extreme inhomogeneity or ideal capacitor (unphysical) |
| Resistance trend | dR/dT < 0 | R increases with T | Data quality issue or non-thermal process |

**Note on Ea_Rsei > Ea_Rct:** In conventional Li-metal, Ea_Rct usually exceeds Ea_Rsei (desolvation barrier > ion hopping). Systems with thick/resistive SEI may show the reverse — SEI transport becomes rate-limiting. This is flagged as a note, not necessarily an error.

## Common Issues and Solutions

| Symptom | Likely cause | Solution |
|---------|-------------|----------|
| Negative Ea_Rct | CT semicircle too small to fit (< 15 Ω) | Use single-R//CPE model; measure at higher T |
| Ea_Rct > 90 kJ/mol | Warburg diffusion overlapping CT | Add Warburg element; check low-frequency data quality |
| Poor Arrhenius R² (< 0.90) | Non-monotonic R trend, SEI evolution during ramp | Re-measure; verify thermal equilibration at each step |
| CNLS fails to converge | Poor initial parameter guesses | Segmented fitting fallback is automatic in the script |
| GBK/Unicode encoding errors | CHI660E on Chinese Windows uses GBK | Script handles GBK with UTF-8 stdout wrapper |

## Output Files

| File | Content |
|------|---------|
| `*_results.json` | Full fitting parameters, Arrhenius data, validation results |
| `plots/nyquist_*.png` | Nyquist plots with temperature color scale |
| `plots/*_arrhenius.png` | Individual and combined Arrhenius plots |
| `plots/summary_*.png` | Bar chart comparing Ea across all sample groups |
| `*_Report.html` | Comprehensive HTML report with methods, results, and references |

## Reproducibility and Audit Update

- Accept both five-column CHI660E CSV forms: a `Freq/Hz` header followed by data, or headerless data. Read the first three numeric columns as frequency, Z', and Z''.
- Do not use ZView `*-fitting.txt` exports as raw spectra. They are not a fitted-parameter table.
- Require all resistance values to be finite and positive before an Arrhenius regression.
- Report activation-energy standard error and a 95% confidence interval derived from the regression slope.
- Inspect raw-and-fit Nyquist overlays at every temperature. Never invent an Rsei/Rct split when one arc is unresolved; exclude it from Rsei-versus-Rct statistics.
- Treat negative Ea, Arrhenius R² below 0.90, CPE parameters at bounds, and diffusion-overlapped CT arcs as exclusions or documented refit cases.
- Compute plotted error bars from the regression uncertainty, never from `Ea × (1 − R²)`.
