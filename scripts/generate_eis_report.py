#!/usr/bin/env python3
"""Create audit-ready EIS figures and an HTML report from activation-energy JSON."""

import argparse
import html
import json
import sys
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

SCRIPT_DIR = Path(__file__).resolve().parent
sys.path.insert(0, str(SCRIPT_DIR))
from eis_activation import fit_eis_spectrum, parse_eis_file  # noqa: E402


GROUP_COLORS = {
    "Li": "#2563eb", "MX": "#d97706", "MP": "#7c3aed",
    "HG": "#059669", "ZIF": "#dc2626",
}


def group_from_path(path):
    return Path(path).stem.replace("_activation_energy", "")


def comparison_ready(rsei, rct):
    return bool(
        rsei and rct
        and rsei["Ea_kJ_per_mol"] > 0 and rct["Ea_kJ_per_mol"] > 0
        and rsei["r_squared"] >= 0.90 and rct["r_squared"] >= 0.90
    )


def summarize_results(result_paths):
    """Return per-sample rows and comparison-ready group statistics."""
    rows = []
    for path in result_paths:
        group = group_from_path(path)
        data = json.loads(Path(path).read_text(encoding="utf-8"))
        for sample, result in data.items():
            rsei = result.get("Ea_Rsei")
            rct = result.get("Ea_Rct")
            if not rsei or not rct:
                continue
            rows.append({
                "group": group, "sample": sample, "result": result,
                "rsei": rsei, "rct": rct,
                "comparison_ready": comparison_ready(rsei, rct),
            })

    groups = {}
    for group in sorted({row["group"] for row in rows}):
        valid = [row for row in rows if row["group"] == group and row["comparison_ready"]]
        rsei = np.array([row["rsei"]["Ea_kJ_per_mol"] for row in valid], dtype=float)
        rct = np.array([row["rct"]["Ea_kJ_per_mol"] for row in valid], dtype=float)
        groups[group] = {
            "n": len(valid),
            "rsei_mean": float(np.mean(rsei)) if len(rsei) else float("nan"),
            "rct_mean": float(np.mean(rct)) if len(rct) else float("nan"),
            "rsei_sd": float(np.std(rsei, ddof=1)) if len(rsei) > 1 else 0.0,
            "rct_sd": float(np.std(rct, ddof=1)) if len(rct) > 1 else 0.0,
        }
    return rows, groups


def slug(text):
    return str(text).replace("/", "_").replace("\\", "_").replace(" ", "_")


def plot_nyquist(root_dir, row, output_dir):
    """Plot raw spectra and their CNLS overlays for one sample."""
    fig, ax = plt.subplots(figsize=(6.2, 5.2))
    temperatures = row["rsei"]["temperatures_C"]
    colors = plt.cm.coolwarm(np.linspace(0.1, 0.9, len(temperatures)))
    group, sample = row["group"], row["sample"]
    for temperature, color in zip(temperatures, colors):
        source = Path(root_dir) / group / sample / f"{temperature}.txt"
        try:
            freq, z_real, z_imag = parse_eis_file(source)
            fit = fit_eis_spectrum(freq, z_real, z_imag)
            ax.scatter(z_real, -z_imag, s=16, color=color, alpha=0.85,
                       label=f"{temperature} C raw")
            if fit["fit_status"] == "cnls":
                ax.plot(fit["Z_fit_real"], -np.asarray(fit["Z_fit_imag"]),
                        color=color, linewidth=1.2, alpha=0.9)
        except Exception as exc:
            ax.text(0.02, 0.02, f"Missing/invalid {temperature} C: {exc}",
                    transform=ax.transAxes, fontsize=7)
    ax.axhline(0, color="#94a3b8", linewidth=0.7)
    ax.set_xlabel("Z' (ohm)")
    ax.set_ylabel("-Z'' (ohm)")
    ax.set_title(f"Nyquist fit: {group}/{sample}")
    ax.set_aspect("equal", adjustable="datalim")
    ax.grid(alpha=0.25, linestyle="--")
    ax.legend(fontsize=7, ncol=2)
    fig.tight_layout()
    path = Path(output_dir) / "nyquist" / f"{slug(group)}_{slug(sample)}.png"
    path.parent.mkdir(parents=True, exist_ok=True)
    fig.savefig(path, dpi=220)
    plt.close(fig)
    return path


def plot_arrhenius(row, output_dir):
    fig, axes = plt.subplots(1, 2, figsize=(9.4, 4.0))
    for axis, key, label, color in [
        (axes[0], "rsei", "Rsei", "#2563eb"),
        (axes[1], "rct", "Rct", "#dc2626"),
    ]:
        fit = row[key]
        x = 1000 * np.asarray(fit["T_inv"])
        y = np.asarray(fit["ln_invR"])
        axis.scatter(x, y, s=42, color=color, edgecolors="black", linewidths=0.5)
        line_x = np.linspace(x.min(), x.max(), 100)
        axis.plot(line_x, fit["slope"] * line_x / 1000 + fit["intercept"], color=color)
        ci95 = fit.get("Ea_kJ_per_mol_ci95", float("nan"))
        axis.set_title(f"{label}: Ea={fit['Ea_kJ_per_mol']:.2f} +/- {ci95:.2f} kJ mol-1\nR2={fit['r_squared']:.4f}")
        axis.set_xlabel("1000/T (K-1)")
        axis.set_ylabel(f"ln(1/{label})")
        axis.grid(alpha=0.25, linestyle="--")
    fig.suptitle(f"Arrhenius: {row['group']}/{row['sample']}", y=1.03)
    fig.tight_layout()
    path = Path(output_dir) / "arrhenius" / f"{slug(row['group'])}_{slug(row['sample'])}.png"
    path.parent.mkdir(parents=True, exist_ok=True)
    fig.savefig(path, dpi=220, bbox_inches="tight")
    plt.close(fig)
    return path


def plot_group_summary(groups, output_dir):
    names = list(groups)
    x = np.arange(len(names))
    width = 0.36
    rsei = [groups[name]["rsei_mean"] for name in names]
    rct = [groups[name]["rct_mean"] for name in names]
    rsei_sd = [groups[name]["rsei_sd"] for name in names]
    rct_sd = [groups[name]["rct_sd"] for name in names]
    fig, ax = plt.subplots(figsize=(8.6, 5.0))
    ax.bar(x - width / 2, rsei, width, yerr=rsei_sd, capsize=4,
           label="Ea(Rsei)", color="#2563eb", edgecolor="#1e3a8a")
    ax.bar(x + width / 2, rct, width, yerr=rct_sd, capsize=4,
           label="Ea(Rct)", color="#dc2626", edgecolor="#7f1d1d")
    ax.set_xticks(x, [f"{name}\n(n={groups[name]['n']})" for name in names])
    ax.set_ylabel("Activation energy (kJ mol-1)")
    ax.set_title("Comparison-ready activation energies (mean +/- SD)")
    ax.grid(axis="y", alpha=0.25, linestyle="--")
    ax.legend()
    fig.tight_layout()
    path = Path(output_dir) / "group_activation_energy.png"
    fig.savefig(path, dpi=260)
    plt.close(fig)
    return path


def plot_all_samples(rows, output_dir):
    """Plot every sample individually; do not aggregate replicates."""
    ordered = sorted(rows, key=lambda item: (item["group"], item["sample"]))
    x = np.arange(len(ordered))
    width = 0.38
    rsei = [item["rsei"]["Ea_kJ_per_mol"] for item in ordered]
    rct = [item["rct"]["Ea_kJ_per_mol"] for item in ordered]
    rsei_ci = [item["rsei"].get("Ea_kJ_per_mol_ci95", 0) for item in ordered]
    rct_ci = [item["rct"].get("Ea_kJ_per_mol_ci95", 0) for item in ordered]
    labels = [f"{item['group']}/{item['sample']}" for item in ordered]
    fig, ax = plt.subplots(figsize=(max(16, len(ordered) * 0.65), 7.4))
    left = ax.bar(x - width / 2, rsei, width, yerr=rsei_ci, capsize=2.5,
                  label="Ea(Rsei)", color="#2563eb", edgecolor="#1e3a8a")
    right = ax.bar(x + width / 2, rct, width, yerr=rct_ci, capsize=2.5,
                   label="Ea(Rct)", color="#dc2626", edgecolor="#7f1d1d")
    for index, item in enumerate(ordered):
        if not item["comparison_ready"]:
            left[index].set_facecolor("#94a3b8")
            right[index].set_facecolor("#94a3b8")
            left[index].set_hatch("//")
            right[index].set_hatch("//")
    previous = ordered[0]["group"] if ordered else None
    for index, item in enumerate(ordered[1:], 1):
        if item["group"] != previous:
            ax.axvline(index - 0.5, color="#94a3b8", linewidth=0.9)
            previous = item["group"]
    ax.axhline(0, color="#334155", linewidth=0.8)
    ax.set_xticks(x, labels, rotation=60, ha="right", fontsize=8)
    ax.set_ylabel("Activation energy (kJ mol-1)")
    ax.set_title("All samples: Ea(Rsei) and Ea(Rct) (error bars: 95% regression CI)")
    ax.grid(axis="y", alpha=0.25, linestyle="--")
    ax.legend(loc="upper right")
    ax.text(0.01, 0.02, "Gray hatched bars: excluded from comparison (negative Ea or R2 < 0.90)",
            transform=ax.transAxes, fontsize=9, color="#475569")
    fig.tight_layout()
    path = Path(output_dir) / "all_samples_activation_energy.png"
    fig.savefig(path, dpi=260, bbox_inches="tight")
    plt.close(fig)
    return path


def write_html(rows, groups, nyquist, arrhenius, all_samples, output_dir):
    def rel(path):
        return Path(path).relative_to(output_dir).as_posix()

    comparison_label = "\u53ef\u6bd4\u8f83"
    reference_label = "\u4ec5\u4f5c\u5bf9\u7167"
    sample_rows = "".join(
        f"<tr><td>{html.escape(row['group'])}</td><td>{html.escape(row['sample'])}</td>"
        f"<td>{row['rsei']['Ea_kJ_per_mol']:.2f}</td><td>{row['rsei']['r_squared']:.4f}</td>"
        f"<td>{row['rct']['Ea_kJ_per_mol']:.2f}</td><td>{row['rct']['r_squared']:.4f}</td>"
        f"<td>{comparison_label if row['comparison_ready'] else reference_label}</td></tr>"
        for row in rows
    )
    sections = []
    for group in sorted({row["group"] for row in rows}):
        cards = "".join(
            f"<article class='sample-card'><h3>{html.escape(row['group'] + '/' + row['sample'])}</h3>"
            f"<div class='plots'><figure><img src='{rel(nyquist[index])}'><figcaption>Nyquist: raw data and CNLS fit</figcaption></figure>"
            f"<figure><img src='{rel(arrhenius[index])}'><figcaption>Arrhenius: Rsei and Rct</figcaption></figure></div></article>"
            for index, row in enumerate(rows) if row["group"] == group
        )
        sections.append(f"<section class='group'><h2>{html.escape(group)} \u7ec4\u6837\u54c1</h2><div class='sample-grid'>{cards}</div></section>")
    title = "\u53d8\u6e29 EIS \u6d3b\u5316\u80fd\u5206\u6790\u62a5\u544a"
    circuit = "\u7b49\u6548\u7535\u8def"
    fit_text = "\u62df\u5408"
    selection = "\u5982\u4f55\u9009\u6837"
    main_note = "\u4e0b\u9762\u4e3b\u56fe\u4fdd\u7559\u5168\u90e8\u6837\u54c1\uff0c\u4e0d\u505a\u5e73\u5747\u3002\u6bcf\u4e2a\u6837\u54c1\u6709 Rsei \u548c Rct \u4e24\u6839\u67f1\uff0c\u8bef\u5dee\u68d2\u4e3a\u5404\u81ea Arrhenius \u56de\u5f52\u7684 95% \u7f6e\u4fe1\u533a\u95f4\u3002\u7070\u8272\u659c\u7ebf\u67f1\u8868\u793a\u8d1f\u6d3b\u5316\u80fd\u6216 R2 < 0.90\uff0c\u5efa\u8bae\u53ea\u4f5c\u4e3a\u5dee\u5bf9\u7167\uff0c\u4e0d\u4f5c\u4e3a\u673a\u7406\u7ed3\u8bba\u7684\u4e3b\u6837\u54c1\u3002"
    all_samples_text = "\u5168\u90e8\u6837\u54c1\u9010\u4e00\u5bf9\u6bd4"
    table_text = "\u6837\u54c1\u7b5b\u9009\u603b\u8868"
    headers = ("\u7ec4\u522b", "\u6837\u54c1", "\u72b6\u6001")
    report = f"""<!doctype html><html lang='zh-CN'><head><meta charset='utf-8'><title>{title}</title>
<style>body{{font-family:'Microsoft YaHei',Arial,sans-serif;max-width:1500px;margin:0 auto;padding:34px 26px;background:#f8fafc;color:#172033;line-height:1.55}}h1{{font-size:30px;margin:0 0 6px;color:#0f172a}}h2{{font-size:22px;color:#1e3a8a;border-left:5px solid #2563eb;padding-left:10px;margin-top:38px}}h3{{font-size:16px;margin:0 0 10px;color:#1e293b}}.subtitle{{color:#475569;margin-top:0}}.note{{background:#fff7ed;padding:13px 16px;border-left:4px solid #f97316;border-radius:4px}}.main-figure{{background:#fff;border:1px solid #e2e8f0;border-radius:10px;padding:14px;box-shadow:0 2px 8px #0f172a0d}}.main-figure img{{width:100%;height:auto}}table{{border-collapse:collapse;width:100%;margin:14px 0;background:#fff;font-size:14px}}th,td{{border:1px solid #dbe3ee;padding:8px;text-align:center}}th{{background:#e8efff;color:#172554}}tr:nth-child(even){{background:#f8fafc}}.group{{margin-top:32px}}.sample-grid{{display:grid;grid-template-columns:repeat(auto-fit,minmax(620px,1fr));gap:18px}}.sample-card{{background:#fff;border:1px solid #dbe3ee;border-radius:10px;padding:14px;box-shadow:0 2px 7px #0f172a0a}}.plots{{display:grid;grid-template-columns:1fr 1fr;gap:12px}}figure{{margin:0}}figure img{{width:100%;height:auto;border:1px solid #edf2f7}}figcaption{{font-size:12px;color:#64748b;margin-top:4px;text-align:center}}@media(max-width:700px){{.sample-grid{{grid-template-columns:1fr}}.plots{{grid-template-columns:1fr}}}}</style></head><body>
<h1>{title}</h1><p class='subtitle'>{circuit}: R0 + (Rsei || CPEsei) + (Rct || CPEdl); Arrhenius {fit_text}: ln(1/R) vs 1/T.</p>
<div class='note'><b>{selection}:</b>{main_note}</div>
<h2>{all_samples_text}</h2><div class='main-figure'><img src='{rel(all_samples)}'></div>
<h2>{table_text}</h2><table><tr><th>{headers[0]}</th><th>{headers[1]}</th><th>Ea(Rsei)</th><th>R2(Rsei)</th><th>Ea(Rct)</th><th>R2(Rct)</th><th>{headers[2]}</th></tr>{sample_rows}</table>
{''.join(sections)}</body></html>"""
    path = Path(output_dir) / "EIS_Activation_Energy_Report.html"
    path.write_text(report, encoding="utf-8")
    return path


def generate_report(root_dir, result_paths, output_dir):
    output_dir = Path(output_dir)
    output_dir.mkdir(parents=True, exist_ok=True)
    rows, groups = summarize_results(result_paths)
    nyquist = [plot_nyquist(root_dir, row, output_dir) for row in rows]
    arrhenius = [plot_arrhenius(row, output_dir) for row in rows]
    summary = plot_group_summary(groups, output_dir)
    all_samples = plot_all_samples(rows, output_dir)
    report = write_html(rows, groups, nyquist, arrhenius, all_samples, output_dir)
    return {"summary_figure": summary, "report_html": report,
            "all_samples_figure": all_samples, "nyquist_figures": nyquist,
            "arrhenius_figures": arrhenius}


def main():
    parser = argparse.ArgumentParser(description="Generate EIS figures and an HTML report")
    parser.add_argument("data_dir", help="Directory containing Li/MX/MP/HG/ZIF folders")
    parser.add_argument("--results", nargs="+", required=True, help="Activation-energy JSON files")
    parser.add_argument("--output-dir", default="output", help="Directory for PNG and HTML outputs")
    args = parser.parse_args()
    artifacts = generate_report(args.data_dir, [Path(path) for path in args.results], args.output_dir)
    print(f"Report: {artifacts['report_html']}")
    print(f"Summary figure: {artifacts['summary_figure']}")
    print(f"Nyquist figures: {len(artifacts['nyquist_figures'])}")
    print(f"Arrhenius figures: {len(artifacts['arrhenius_figures'])}")


if __name__ == "__main__":
    main()
