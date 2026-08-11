# Validation Ranges for Li-Metal Battery EIS

## Physical Background

In lithium metal batteries, the EIS response typically shows two semicircles in the Nyquist plot:

1. **High-frequency semicircle (SEI)**: Corresponds to Li+ ion migration through the solid electrolyte interphase (SEI) film. The resistance Rsei follows Arrhenius behavior with activation energies reflecting the ion transport mechanism through the SEI.

2. **Mid-frequency semicircle (CT)**: Corresponds to the Li/Li+ charge transfer reaction at the electrode/electrolyte interface. The charge transfer resistance Rct is typically more temperature-sensitive than SEI transport.

## Expected Activation Energy Ranges

### SEI Film Resistance (Rsei)

| System | Ea range (kJ/mol) | Notes |
|--------|-------------------|-------|
| Li metal in carbonate electrolytes | 25-55 | Typical for Li2CO3/ROCO2Li-rich SEI |
| Li metal in ether electrolytes | 20-45 | More conductive SEI |
| Li metal with artificial SEI | 15-40 | Engineered SEI lowers barrier |
| Aged Li metal (thick SEI) | 40-65 | Diffusion-limited through thick SEI |

### Charge Transfer Resistance (Rct)

| System | Ea range (kJ/mol) | Notes |
|--------|-------------------|-------|
| Li metal in carbonate electrolytes | 45-75 | Typical desolvation + CT barrier |
| Li metal in ether electrolytes | 35-60 | Lower desolvation energy |
| Li metal with additives (FEC, VC) | 40-70 | Additive-dependent |
| Poorly wetting systems | 60-90 | Additional nucleation barrier |

## Key Physical Constraints

1. **Resistance decreases with temperature**: dR/dT < 0, so Ea > 0
2. **Ea(Rct) > Ea(Rsei)**: CT involves both desolvation and electron transfer, SEI only involves ion hopping
3. **Arrhenius linearity**: ln(1/R) vs 1/T should be linear (R² > 0.95 for good data)
4. **CPE exponent n**: n_sei typically 0.7-0.9, n_dl typically 0.7-0.85 for Li metal

## Common Fitting Pitfalls

1. **Overlapping semicircles**: When SEI and CT time constants are similar, the two semicircles merge. Try fitting with a single (Rsei+Rct) combined resistance.
2. **Inductive loop at high frequency**: Caused by cable inductance. Ignore points where -Z" < 0.
3. **Warburg tail at low frequency**: Diffusion impedance. Don't include in semicircle fitting.
4. **Too few data points per semicircle**: Adjust frequency range to capture at least 5-10 points per feature.
