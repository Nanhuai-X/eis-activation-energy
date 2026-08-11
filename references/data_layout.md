# Data layout

Give the recipient the complete skill folder and a separate data folder. Arrange input data as:

```
data/
  Li/
    sample_1/30.txt
    sample_1/40.txt
    sample_1/50.txt
    sample_1/60.txt
    sample_1/70.txt
  MX/
    sample_13/30.txt
  MP/
  HG/
  ZIF/
```

Each temperature file must be a CHI660E five-column comma-separated export. Both a `Freq/Hz` header and headerless numeric CSV are accepted. The first three columns must be frequency in Hz, Z' in ohm, and Z'' in ohm.

Run from the folder containing `data/` and the unpacked skill folder:

```powershell
python -m pip install -r eis-activation-energy/requirements.txt
python eis-activation-energy/scripts/run_eis_pipeline.py data --output-dir output
```

For a subset, add `--groups Li ZIF`. To regenerate only plots and the Chinese HTML after checking JSON, add `--skip-fit`.
