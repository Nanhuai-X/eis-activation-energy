#!/usr/bin/env python3
"""
EIS Activation Energy Calculator for Lithium Metal Battery Systems.

Parses CHI660E EIS data, fits equivalent circuit models to extract Rsei and Rct,
and calculates Arrhenius activation energies.

Equivalent circuit: R0 + Rsei//CPEsei + Rct//CPEdl
Fitting method: weighted Complex Nonlinear Least Squares (CNLS) via SciPy.
"""

import numpy as np
from scipy.optimize import curve_fit
from pathlib import Path
import json
import sys
import io
import warnings
warnings.filterwarnings('ignore')

# Fix Windows console encoding issues
if sys.platform == 'win32' and __name__ == '__main__':
    sys.stdout = io.TextIOWrapper(sys.stdout.buffer, encoding='utf-8', errors='replace')
    sys.stderr = io.TextIOWrapper(sys.stderr.buffer, encoding='utf-8', errors='replace')

# Physical constants
R_GAS = 8.314462618  # J/(mol·K), universal gas constant
KB = 1.380649e-23    # J/K, Boltzmann constant
FARADAY = 96485.33   # C/mol, Faraday constant
T0 = 273.15          # 0°C in Kelvin


def parse_eis_file(filepath):
    """Parse CHI660E impedance data file.

    Returns:
        freq: numpy array of frequencies (Hz)
        Z_real: numpy array of real impedance (ohm)
        Z_imag: numpy array of negative imaginary impedance (ohm), positive for plotting
    """
    filepath = Path(filepath)
    with open(filepath, 'r', encoding='gbk', errors='replace') as f:
        lines = f.readlines()

    # CHI exports occur in two valid forms in this project: a CSV preceded by
    # "Freq/Hz" and an otherwise identical, headerless CSV.  Treat a row as
    # data only when its first three comma-separated cells are numeric.
    data_start = 0
    for i, line in enumerate(lines):
        if line.strip().startswith('Freq/Hz'):
            data_start = i + 1
            break

    freq, z_real, z_imag = [], [], []
    for line in lines[data_start:]:
        parts = line.strip().split(',')
        if len(parts) < 5:
            continue
        try:
            freq.append(float(parts[0].strip()))
            z_real.append(float(parts[1].strip()))
            z_imag.append(float(parts[2].strip()))
        except (ValueError, IndexError):
            continue

    if len(freq) < 3:
        raise ValueError(f"Found fewer than three numeric EIS points in {filepath}")

    return np.array(freq), np.array(z_real), np.array(z_imag)


def r_cpe_impedance(freq, R, Q, n):
    """Impedance of R//CPE element: Z = R / (1 + R*Q*(jω)^n)."""
    omega = 2 * np.pi * freq
    Z_cpe_denom = Q * (1j * omega) ** n
    return R / (1 + R * Z_cpe_denom)


def model_impedance(params, freq):
    """Full equivalent circuit model: R0 + Rsei//CPEsei + Rct//CPEdl.

    params: [R0, Rsei, Qsei, nsei, Rct, Qct, nct]
    """
    R0, Rsei, Qsei, nsei, Rct, Qdl, ndl = params
    Z = np.full_like(freq, R0, dtype=complex)
    Z += r_cpe_impedance(freq, Rsei, Qsei, nsei)
    Z += r_cpe_impedance(freq, Rct, Qdl, ndl)
    return Z


def fit_eis_spectrum(freq, Z_real, Z_imag):
    """Fit EIS data to R0 + Rsei//CPEsei + Rct//CPEdl model.

    Uses a multi-step fitting strategy:
    1. Estimate R0 from high-frequency intercept
    2. Segment the spectrum into SEI and CT regions
    3. Fit each semicircle separately as initial guess
    4. Refine with full model CNLS fit

    Returns:
        dict with keys: R0, Rsei, Qsei, nsei, Rct, Qdl, ndl, fit_quality
    """
    Z_imag_neg = -Z_imag  # Convert to -Z" (positive for Nyquist convention)

    # Step 1: Estimate R0 (high-frequency intercept, >10 kHz)
    hf_mask = freq > 1e4
    if np.sum(hf_mask) >= 3:
        R0_est = np.min(Z_real[hf_mask])
        R0_est = max(R0_est, 0.1)
    else:
        R0_est = 1.0

    # Step 2: Build Nyquist data for semicircle analysis
    Z_nyq = Z_real - R0_est  # Shift by subtracting Rs

    # Step 3: Find the two-semicircle regions
    # SEI semicircle: typically high frequency (first arc)
    # CT semicircle: mid-to-low frequency (second arc)

    # Find where -Z'' peaks to identify semicircle transitions
    # SEI peak: find max -Z'' in high-frequency region and mid-frequency region
    mid_idx = len(freq) // 2

    # High-freq region for SEI
    sei_range = freq > 100  # Typically SEI shows above ~100 Hz
    ct_range = freq <= 100   # CT shows at lower frequencies for Li-metal

    # But let's be more adaptive - find the two peaks in -Z''
    from scipy.signal import argrelextrema

    # Smooth the -Z'' curve slightly
    window = max(3, len(Z_imag_neg) // 20)
    z_img_smooth = np.convolve(Z_imag_neg, np.ones(window)/window, mode='same')

    # Find local maxima
    local_max_idx = argrelextrema(z_img_smooth, np.greater, order=max(3, len(freq)//30))[0]

    # Filter to reasonable regions
    local_max_idx = local_max_idx[(freq[local_max_idx] > 0.5) & (freq[local_max_idx] < 5e4)]

    # Separate into SEI (higher freq) and CT (lower freq) peaks
    if len(local_max_idx) >= 2:
        # Sort by frequency (descending)
        sorted_peaks = local_max_idx[np.argsort(-freq[local_max_idx])]
        sei_peak_idx = sorted_peaks[0]
        ct_peak_idx = sorted_peaks[-1]
    elif len(local_max_idx) == 1:
        sei_peak_idx = local_max_idx[0]
        ct_peak_idx = local_max_idx[0]
    else:
        # Fallback: use frequency-based split
        sei_peak_idx = np.argmax(Z_imag_neg[freq > 50]) if np.sum(freq > 50) > 0 else len(freq)//4
        ct_peak_idx = np.argmax(Z_imag_neg[freq <= 50]) if np.sum(freq <= 50) > 0 else 3*len(freq)//4

    # Step 4: Estimate parameters from semicircle geometry
    # SEI: diameter ≈ Rsei, peak -Z'' ≈ Rsei/2
    Rsei_est = 2.0 * Z_imag_neg[sei_peak_idx]
    # Frequency at SEI peak: ω_max = 1/(Rsei*Qsei)^(1/nsei)
    omega_sei = 2 * np.pi * freq[sei_peak_idx]
    Qsei_est = 1.0 / (Rsei_est * omega_sei)
    nsei_est = 0.85

    # CT: similar estimation
    Rct_est = 2.0 * Z_imag_neg[ct_peak_idx]
    if Rct_est < Rsei_est:
        Rct_est = Rsei_est * 1.5  # Ensure CT > SEI physically
    omega_ct = 2 * np.pi * freq[ct_peak_idx]
    Qdl_est = 1.0 / (Rct_est * omega_ct)
    ndl_est = 0.80

    # Bound checks
    Rsei_est = np.clip(Rsei_est, 1.0, 1e6)
    Rct_est = np.clip(Rct_est, 1.0, 1e7)
    Qsei_est = np.clip(Qsei_est, 1e-9, 1e-2)
    Qdl_est = np.clip(Qdl_est, 1e-9, 1e-2)

    # Step 5: Full CNLS fit
    p0 = [R0_est, Rsei_est, Qsei_est, nsei_est, Rct_est, Qdl_est, ndl_est]

    # Bounds
    bounds_lower = [0.1, 0.5, 1e-10, 0.5, 0.5, 1e-10, 0.5]
    bounds_upper = [500, 1e7, 1e-1, 1.0, 1e8, 1e-1, 1.0]

    def residual(params, f, zr, zi):
        Z_model = model_impedance(params, f)
        res = np.concatenate([Z_model.real - zr, Z_model.imag - zi])
        # Weight by 1/|Z| to balance high and low impedance regions
        weight = 1.0 / (np.abs(Z_model) + 1e-6)
        w_res = np.concatenate([weight * (Z_model.real - zr),
                                weight * (Z_model.imag - zi)])
        return w_res

    try:
        from scipy.optimize import least_squares
        result = least_squares(
            residual, p0, args=(freq, Z_real, Z_imag),
            bounds=(bounds_lower, bounds_upper),
            method='trf', max_nfev=2000, ftol=1e-10, xtol=1e-10
        )
        popt = result.x

        # Calculate fit quality
        Z_fit = model_impedance(popt, freq)
        residuals_r = Z_real - Z_fit.real
        residuals_i = Z_imag - Z_fit.imag
        ss_res = np.sum(residuals_r**2 + residuals_i**2)
        ss_tot = np.sum((Z_real - np.mean(Z_real))**2 + (Z_imag - np.mean(Z_imag))**2)
        r2 = 1 - ss_res / ss_tot

        # Chi-squared
        n_points = 2 * len(freq)
        n_params = 7
        chi2 = ss_res / (n_points - n_params) if n_points > n_params else np.inf

        R0, Rsei, Qsei, nsei, Rct, Qdl, ndl = popt
        fit_status = 'cnls'

    except Exception as e:
        # Fallback: use simplified fitting for each semicircle
        print(f"    Warning: Full CNLS fit failed ({e}), using segmented fit")

        # Fit SEI semicircle using high-frequency data
        sei_mask = freq > freq[ct_peak_idx]
        sei_mask &= freq < 5e4
        if np.sum(sei_mask) < 5:
            sei_mask = freq > 100

        # Simplified SEI fit
        def sei_circle(params, f):
            R, Q, n = params
            Z = r_cpe_impedance(f, R, Q, n)
            return np.concatenate([Z.real, Z.imag])

        try:
            popt_sei, _ = curve_fit(
                sei_circle, freq[sei_mask],
                np.concatenate([Z_nyq[sei_mask], Z_imag[sei_mask]]),
                p0=[Rsei_est, Qsei_est, nsei_est],
                bounds=([0.5, 1e-10, 0.5], [1e7, 1e-1, 1.0]),
                maxfev=2000
            )
            Rsei, Qsei, nsei = popt_sei
        except Exception:
            Rsei, Qsei, nsei = Rsei_est, Qsei_est, nsei_est

        # Simplified CT fit
        ct_mask = freq < freq[sei_peak_idx]
        ct_mask &= freq > 0.5
        if np.sum(ct_mask) < 5:
            ct_mask = freq < 100

        Z_nyq_ct = Z_real - R0_est

        def ct_circle(params, f):
            R, Q, n = params
            Z = r_cpe_impedance(f, R, Q, n)
            return np.concatenate([Z.real, Z.imag])

        try:
            popt_ct, _ = curve_fit(
                ct_circle, freq[ct_mask],
                np.concatenate([Z_nyq_ct[ct_mask], Z_imag[ct_mask]]),
                p0=[Rct_est, Qdl_est, ndl_est],
                bounds=([0.5, 1e-10, 0.5], [1e8, 1e-1, 1.0]),
                maxfev=2000
            )
            Rct, Qdl, ndl = popt_ct
        except Exception:
            Rct, Qdl, ndl = Rct_est, Qdl_est, ndl_est

        R0 = R0_est
        r2 = 0.0
        chi2 = np.inf
        fit_status = 'segmented_fallback'

        popt = [R0, Rsei, Qsei, nsei, Rct, Qdl, ndl]

    return {
        'R0': float(R0),
        'Rsei': float(Rsei),
        'Qsei': float(Qsei),
        'nsei': float(nsei),
        'Rct': float(Rct),
        'Qdl': float(Qdl),
        'ndl': float(ndl),
        'fit_r2': float(r2),
        'fit_chi2': float(chi2),
        'fit_status': fit_status,
        'Z_fit_real': Z_fit.real.tolist() if 'Z_fit' in dir() else [],
        'Z_fit_imag': Z_fit.imag.tolist() if 'Z_fit' in dir() else [],
    }


def calculate_activation_energy(temperatures_c, resistances, resistance_name="R"):
    """Calculate Arrhenius activation energy.

    Arrhenius: 1/R ∝ exp(-Ea/RT)
    Linearized: ln(1/R) = ln(A) - Ea/(R*T)
    slope = -Ea/R  →  Ea = -slope * R

    Args:
        temperatures_c: list of temperatures in Celsius
        resistances: list of resistance values (ohm)
        resistance_name: label for output

    Returns:
        dict with Ea (kJ/mol), Ea (eV), r_squared, slope, intercept, T_inv, ln_invR
    """
    if len(temperatures_c) != len(resistances):
        raise ValueError("temperatures and resistances must have the same length")
    if len(temperatures_c) < 3:
        raise ValueError("at least three temperature points are required")

    T_kelvin = np.asarray(temperatures_c, dtype=float) + T0
    resistance_array = np.asarray(resistances, dtype=float)
    if not np.all(np.isfinite(resistance_array)) or np.any(resistance_array <= 0):
        raise ValueError("all resistances must be finite and positive")
    if not np.all(np.isfinite(T_kelvin)) or np.any(T_kelvin <= 0):
        raise ValueError("all temperatures must result in positive Kelvin values")

    T_inv = 1.0 / T_kelvin
    ln_invR = np.log(1.0 / resistance_array)

    # Linear regression: ln(1/R) = ln(A) - Ea/(R*T)
    slope, intercept = np.polyfit(T_inv, ln_invR, 1)
    # Better: use scipy stats for R²
    from scipy import stats
    regression = stats.linregress(T_inv, ln_invR)
    slope, intercept, r_value = regression.slope, regression.intercept, regression.rvalue

    Ea_J_per_mol = -slope * R_GAS  # J/mol
    Ea_kJ_per_mol = Ea_J_per_mol / 1000.0  # kJ/mol
    Ea_eV = Ea_J_per_mol / (FARADAY * 1.0)  # eV (actually Ea/F)

    # More standard: Ea in eV = Ea_J_per_mol / FARADAY
    Ea_eV = Ea_J_per_mol / FARADAY
    Ea_kJ_per_mol_stderr = regression.stderr * R_GAS / 1000.0
    Ea_kJ_per_mol_ci95 = 1.96 * Ea_kJ_per_mol_stderr

    return {
        'resistance_type': resistance_name,
        'Ea_kJ_per_mol': round(Ea_kJ_per_mol, 3),
        'Ea_kJ_per_mol_stderr': float(Ea_kJ_per_mol_stderr),
        'Ea_kJ_per_mol_ci95': float(Ea_kJ_per_mol_ci95),
        'Ea_eV': round(Ea_eV, 4),
        'r_squared': round(r_value ** 2, 6),
        'slope': round(slope, 6),
        'intercept': round(intercept, 6),
        'temperatures_C': temperatures_c,
        'temperatures_K': T_kelvin.tolist(),
        'T_inv': T_inv.tolist(),
        'ln_invR': ln_invR.tolist(),
        'resistances': resistance_array.tolist(),
    }


def validate_lithium_metal(Ea_Rsei_kJ, Ea_Rct_kJ):
    """Validate activation energies for lithium metal battery system.

    Expected ranges for Li-metal batteries:
    - Rsei (SEI film): 20-60 kJ/mol
    - Rct (charge transfer): 40-80 kJ/mol

    Also checks:
    - Ea_Rct should generally be > Ea_Rsei (CT more temperature-sensitive than SEI)
    - Negative values are unphysical (resistance decreases with T, ln(1/R) increases)
    """
    warnings = []
    notes = []

    # Range checks
    if Ea_Rsei_kJ < 15:
        warnings.append(f"Rsei Ea={Ea_Rsei_kJ:.1f} kJ/mol is low (<15). "
                       "Check if SEI semicircle is properly resolved. "
                       "Very low Ea may indicate metallic conduction or fitting artifact.")
    elif Ea_Rsei_kJ < 20:
        notes.append(f"Rsei Ea={Ea_Rsei_kJ:.1f} kJ/mol is slightly below typical range (20-60 kJ/mol).")
    elif Ea_Rsei_kJ > 65:
        warnings.append(f"Rsei Ea={Ea_Rsei_kJ:.1f} kJ/mol is high (>65). "
                       "Check for possible data artifacts or phase transition effects.")
    elif Ea_Rsei_kJ > 60:
        notes.append(f"Rsei Ea={Ea_Rsei_kJ:.1f} kJ/mol is slightly above typical range (20-60 kJ/mol).")

    if Ea_Rct_kJ < 30:
        warnings.append(f"Rct Ea={Ea_Rct_kJ:.1f} kJ/mol is low (<30). "
                       "Check if charge transfer semicircle is properly resolved. "
                       "May indicate overlap with SEI semicircle or diffusion-dominated response.")
    elif Ea_Rct_kJ < 40:
        notes.append(f"Rct Ea={Ea_Rct_kJ:.1f} kJ/mol is slightly below typical range (40-80 kJ/mol).")
    elif Ea_Rct_kJ > 90:
        warnings.append(f"Rct Ea={Ea_Rct_kJ:.1f} kJ/mol is high (>90). "
                       "Check if diffusion contribution is distorting the CT semicircle.")
    elif Ea_Rct_kJ > 80:
        notes.append(f"Rct Ea={Ea_Rct_kJ:.1f} kJ/mol is slightly above typical range (40-80 kJ/mol).")

    # Physical consistency
    if Ea_Rct_kJ < Ea_Rsei_kJ:
        notes.append(f"Ea_Rct ({Ea_Rct_kJ:.1f}) < Ea_Rsei ({Ea_Rsei_kJ:.1f}). "
                    "This is unusual for Li-metal: charge transfer is typically more "
                    "temperature-sensitive than SEI ion transport. Verify fitting assignments.")

    # Negative Ea check (should not happen in normal Li-metal systems)
    if Ea_Rsei_kJ < 0:
        warnings.append(f"Rsei Ea is NEGATIVE ({Ea_Rsei_kJ:.1f} kJ/mol)! This is unphysical for Li-metal SEI. "
                       "Resistance should decrease with increasing temperature. Check data quality.")
    if Ea_Rct_kJ < 0:
        warnings.append(f"Rct Ea is NEGATIVE ({Ea_Rct_kJ:.1f} kJ/mol)! This is unphysical. "
                       "Check data quality and fitting.")

    is_valid = bool(warnings)
    is_clean = not warnings

    return {
        'is_valid': is_clean,
        'has_warnings': bool(warnings),
        'warnings': warnings,
        'notes': notes,
    }


def process_sample(sample_name, base_dir, temperatures_c):
    """Process all temperatures for one sample."""
    results = {
        'sample': sample_name,
        'temperatures': {},
        'Rsei_fit': {},
        'Rct_fit': {},
        'Ea_Rsei': None,
        'Ea_Rct': None,
        'validation': None,
    }

    Rsei_values = []
    Rct_values = []
    valid_temps = []

    for T in temperatures_c:
        filepath = Path(base_dir) / sample_name / f"{T}.txt"
        if not filepath.exists():
            print(f"  WARNING: {filepath} not found, skipping T={T}C")
            continue

        print(f"  Fitting {sample_name} T={T}C...")
        try:
            freq, Z_real, Z_imag = parse_eis_file(str(filepath))
            fit_result = fit_eis_spectrum(freq, Z_real, Z_imag)

            results['temperatures'][str(T)] = {
                'freq': freq.tolist(),
                'Z_real': Z_real.tolist(),
                'Z_imag': Z_imag.tolist(),
                'fit': fit_result,
            }

            if fit_result['fit_status'] != 'cnls':
                print("    WARNING: CNLS did not converge; spectrum retained for audit "
                      "but excluded from Arrhenius statistics")
                continue

            Rsei_values.append(fit_result['Rsei'])
            Rct_values.append(fit_result['Rct'])
            valid_temps.append(T)

            print(f"    R0={fit_result['R0']:.2f}, Rsei={fit_result['Rsei']:.2f}, "
                  f"Rct={fit_result['Rct']:.2f}, R2={fit_result['fit_r2']:.4f}")

        except Exception as e:
            print(f"    ERROR fitting {filepath}: {e}")
            continue

    # Calculate Arrhenius activation energies
    if len(valid_temps) >= 3:
        print(f"\n  Calculating Arrhenius activation energies with {len(valid_temps)} points...")
        results['Ea_Rsei'] = calculate_activation_energy(valid_temps, Rsei_values, "Rsei")
        results['Ea_Rct'] = calculate_activation_energy(valid_temps, Rct_values, "Rct")

        Ea_sei = results['Ea_Rsei']['Ea_kJ_per_mol']
        Ea_ct = results['Ea_Rct']['Ea_kJ_per_mol']

        print(f"  Rsei: Ea = {Ea_sei:.2f} kJ/mol ({results['Ea_Rsei']['Ea_eV']:.4f} eV), "
              f"R2 = {results['Ea_Rsei']['r_squared']:.4f}")
        print(f"  Rct:  Ea = {Ea_ct:.2f} kJ/mol ({results['Ea_Rct']['Ea_eV']:.4f} eV), "
              f"R2 = {results['Ea_Rct']['r_squared']:.4f}")

        results['validation'] = validate_lithium_metal(Ea_sei, Ea_ct)
        if results['validation']['warnings']:
            for w in results['validation']['warnings']:
                print(f"  WARNING: {w}")
        if results['validation']['notes']:
            for n in results['validation']['notes']:
                print(f"  NOTE: {n}")

        results['Rsei_fit'] = {
            'temperatures_C': valid_temps,
            'Rsei_values': [float(r) for r in Rsei_values],
            'Rct_values': [float(r) for r in Rct_values],
        }
    else:
        print(f"  Not enough valid temperatures for Arrhenius fit (need >=3, got {len(valid_temps)})")

    return results


def main():
    import argparse

    parser = argparse.ArgumentParser(
        description='Calculate EIS activation energies for battery systems')
    parser.add_argument('data_dir', help='Base directory containing sample folders')
    parser.add_argument('--samples', nargs='+', help='Sample names to process (e.g., Li/1 Li/2 MP/13)')
    parser.add_argument('--temperatures', nargs='+', type=int,
                        default=[30, 40, 50, 60, 70],
                        help='Temperatures in Celsius (default: 30 40 50 60 70)')
    parser.add_argument('--output', '-o', default='eis_results.json',
                        help='Output JSON file')
    parser.add_argument('--summary-only', action='store_true',
                        help='Only print summary table')

    args = parser.parse_args()

    if args.samples:
        samples = args.samples
    else:
        # Auto-detect sample folders
        base = Path(args.data_dir)
        samples = sorted([d.name for d in base.iterdir() if d.is_dir()])

    print(f"Processing {len(samples)} samples: {samples}")
    print(f"Temperatures: {args.temperatures}C")
    print(f"Base directory: {args.data_dir}")
    print("=" * 60)

    all_results = {}

    for sample in samples:
        print(f"\n{'='*60}")
        print(f"Sample: {sample}")
        print(f"{'='*60}")
        result = process_sample(sample, args.data_dir, args.temperatures)
        all_results[sample] = result

    # Save results
    output_path = Path(args.output)
    # Convert complex objects for JSON serialization
    output_data = {}
    for sample, data in all_results.items():
        output_data[sample] = {
            'sample': data['sample'],
            'Rsei_fit': data.get('Rsei_fit', {}),
            'Rct_fit': data.get('Rct_fit', {}),
            'Ea_Rsei': data.get('Ea_Rsei'),
            'Ea_Rct': data.get('Ea_Rct'),
            'validation': data.get('validation'),
            # Don't save raw spectra to keep JSON manageable
            'temperatures_processed': list(data['temperatures'].keys()),
        }

    with open(output_path, 'w') as f:
        json.dump(output_data, f, indent=2, default=str)
    print(f"\nResults saved to {output_path}")

    # Print summary table
    print("\n" + "=" * 80)
    print("SUMMARY: Activation Energies")
    print("=" * 80)
    print(f"{'Sample':<12} {'Ea_Rsei':>10} {'Rsei_R2':>10} {'Ea_Rct':>10} {'Rct_R2':>10} {'Warnings':>8}")
    print("-" * 80)
    for sample in samples:
        data = all_results.get(sample, {})
        ea_sei = data.get('Ea_Rsei', {})
        ea_ct = data.get('Ea_Rct', {})
        val = data.get('validation', {})

        sei_str = f"{ea_sei.get('Ea_kJ_per_mol', 'N/A'):.1f}" if ea_sei else "N/A"
        r2_sei = f"{ea_sei.get('r_squared', 0):.4f}" if ea_sei else "N/A"
        ct_str = f"{ea_ct.get('Ea_kJ_per_mol', 'N/A'):.1f}" if ea_ct else "N/A"
        r2_ct = f"{ea_ct.get('r_squared', 0):.4f}" if ea_ct else "N/A"
        n_warn = len(val.get('warnings', [])) if val else 0

        print(f"{sample:<12} {sei_str:>10} {r2_sei:>10} {ct_str:>10} {r2_ct:>10} {n_warn:>8}")

    print("-" * 80)
    print("Ea units: kJ/mol")
    print("Expected ranges for Li-metal: Rsei 20-60, Rct 40-80 kJ/mol")
    print("R2 values near 1.0 indicate good Arrhenius linearity")

    return 0


if __name__ == '__main__':
    sys.exit(main())
