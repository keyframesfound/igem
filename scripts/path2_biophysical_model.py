#!/usr/bin/env python3
"""
iGEM 2027 - Path 2: Biophysical Cu2+ Biosorption, pH & Salt-Resistance Model
Pure Python 3 stdlib implementation predicting whole-cell E. coli Lpp-OmpA
Cu2+ capture capacity (Langmuir competitive isotherm), pH-dependent
capture/regeneration (Henderson-Hasselbalch His speciation), and Mg2+ salt
resistance, plus publication-grade vector SVG plots for the iGEM /model Wiki.

License: MIT
"""

import csv
from pathlib import Path
from typing import Dict, List, Tuple

ROOT = Path(__file__).resolve().parent.parent
FIG_DIR = ROOT / "figures"
RES_DIR = ROOT / "results"

# Biophysical constants for E. coli surface display
AVOGADRO = 6.02214076e23
MW_CU = 63.546                  # g/mol
CELL_DRY_MASS_G = 2.8e-13       # g DCW per E. coli cell (~3.57e12 cells/g DCW)
OD600_TO_G_DCW_L = 0.35         # g DCW/L per OD600=1.0
SEAWATER_MG_MM = 53.0           # mM Mg2+ in typical seawater

# Copy-number regimes for Lpp-OmpA surface display (copies/cell)
COPY_REGIMES = {
    "Low (1e4 copies/cell)": 1.0e4,
    "Nominal (5e4 copies/cell)": 5.0e4,
    "High (1e5 copies/cell)": 1.0e5,
}

# Candidate biophysical parameters grounded in AF3 geometry & HSAB chemistry
CANDIDATE_PARAMS = {
    "SSC_CuHelix_03_1Cu": {
        "label": "SSC_CuHelix_03 (n=1 Cu, Kd=2 uM)",
        "n_cu": 1.0,
        "kd_cu_um": 2.0,
        "kd_mg_mm": 500.0,   # AF3: 0 His contacts with Mg2+
        "pka": 6.0,
        "coop_m": 2.0,
    },
    "SSC_CuHelix_03_2Cu": {
        "label": "SSC_CuHelix_03 (n=2 Cu, AF3 dual-site)",
        "n_cu": 2.0,
        "kd_cu_um": 5.0,
        "kd_mg_mm": 500.0,
        "pka": 6.0,
        "coop_m": 2.0,
    },
    "SSC_CuPep_005": {
        "label": "SSC_CuPep_005 (n=1 Cu, 4-His pocket)",
        "n_cu": 1.0,
        "kd_cu_um": 1.0,
        "kd_mg_mm": 20.0,    # AF3: Asp20 carboxylate interacts with Mg2+
        "pka": 6.0,
        "coop_m": 2.0,
    },
    "Carboxylate_Ctrl": {
        "label": "Carboxylate-rich control (Asp/Glu)",
        "n_cu": 1.0,
        "kd_cu_um": 5.0,
        "kd_mg_mm": 2.0,     # Hard O ligands fouled strongly by Mg2+
        "pka": 4.0,
        "coop_m": 2.0,
    },
}


def qmax_ug_per_g(copies_per_cell: float, n_cu: float) -> float:
    """Maximum theoretical Cu2+ capacity in ug Cu2+ / g dry cell weight."""
    moles_cu_per_cell = (copies_per_cell * n_cu) / AVOGADRO
    grams_cu_per_g_dcw = (moles_cu_per_cell * MW_CU) / CELL_DRY_MASS_G
    return grams_cu_per_g_dcw * 1.0e6


def kd_apparent_um(kd_cu_um: float, ph: float, pka: float, coop_m: float = 2.0) -> float:
    """pH-adjusted apparent dissociation constant via protonation competition."""
    proton_factor = 1.0 + (10.0 ** (pka - ph))
    return kd_cu_um * (proton_factor ** coop_m)


def theta_cu(
    cu_ppm: float,
    mg_mm: float,
    ph: float,
    kd_cu_um: float,
    kd_mg_mm: float,
    pka: float,
    coop_m: float = 2.0,
) -> float:
    """Fractional Cu2+ occupancy under competitive Mg2+ binding and pH."""
    cu_um = (cu_ppm * 1000.0) / MW_CU
    kd_app = kd_apparent_um(kd_cu_um, ph, pka, coop_m)
    mg_term = mg_mm / kd_mg_mm
    return cu_um / (cu_um + kd_app * (1.0 + mg_term))


def q_cu_ug_per_g(
    cu_ppm: float,
    mg_mm: float,
    ph: float,
    copies_per_cell: float,
    params: Dict[str, float],
) -> float:
    qmax = qmax_ug_per_g(copies_per_cell, params["n_cu"])
    occ = theta_cu(
        cu_ppm=cu_ppm,
        mg_mm=mg_mm,
        ph=ph,
        kd_cu_um=params["kd_cu_um"],
        kd_mg_mm=params["kd_mg_mm"],
        pka=params["pka"],
        coop_m=params["coop_m"],
    )
    return qmax * occ


def svg_header(width: int, height: int, title: str) -> List[str]:
    return [
        f'<svg xmlns="http://www.w3.org/2000/svg" viewBox="0 0 {width} {height}" '
        f'width="{width}" height="{height}" style="font-family: -apple-system, BlinkMacSystemFont, \'Segoe UI\', Roboto, Arial, sans-serif; background:#ffffff;">',
        f'  <title>{title}</title>',
        f'  <rect x="0" y="0" width="{width}" height="{height}" fill="#ffffff" rx="8"/>',
    ]


def polyline_points(pts: List[Tuple[float, float]]) -> str:
    return " ".join(f"{x:.2f},{y:.2f}" for x, y in pts)


def make_langmuir_svg(out_path: Path) -> None:
    W, H = 820, 480
    ml, mr, mt, mb = 85, 35, 68, 70
    pw, ph_h = W - ml - mr, H - mt - mb

    x_max = 2.5   # ppm Cu2+ (covers 0-2.5 ppm trace contamination + 1.3 ppm EPA limit)
    y_max = 80.0  # ug Cu2+ / g DCW (exact stoichiometric surface capacity)

    def sx(x: float) -> float:
        return ml + (x / x_max) * pw

    def sy(y: float) -> float:
        return mt + ph_h - (y / y_max) * ph_h

    lines = svg_header(W, H, "Path 2 Langmuir Cu2+ Biosorption Isotherm")
    lines.append(f'  <text x="{ml}" y="28" font-size="18" font-weight="700" fill="#0f172a">Path 2 Model: Competitive Cu²⁺ Biosorption Isotherm (pH 7.4, 53 mM Mg²⁺ Seawater)</text>')
    lines.append(f'  <text x="{ml}" y="48" font-size="12" fill="#475569">Exact surface stoichiometry (5×10⁴–1×10⁵ Lpp-OmpA copies/cell, 3.57×10¹² cells/g DCW)</text>')

    for xv in [0.0, 0.5, 1.0, 1.5, 2.0, 2.5]:
        xx = sx(xv)
        lines.append(f'  <line x1="{xx:.1f}" y1="{mt}" x2="{xx:.1f}" y2="{mt+ph_h}" stroke="#e2e8f0" stroke-width="1"/>')
        lines.append(f'  <text x="{xx:.1f}" y="{mt+ph_h+22}" font-size="11.5" text-anchor="middle" fill="#334155">{xv:.1f}</text>')
    for yv in [0, 20, 40, 60, 80]:
        yy = sy(yv)
        lines.append(f'  <line x1="{ml}" y1="{yy:.1f}" x2="{ml+pw}" y2="{yy:.1f}" stroke="#e2e8f0" stroke-width="1"/>')
        lines.append(f'  <text x="{ml-10}" y="{yy+4:.1f}" font-size="11.5" text-anchor="end" fill="#334155">{yv}</text>')

    # EPA 1.3 ppm action level marker
    x_epa = sx(1.3)
    lines.append(f'  <line x1="{x_epa:.1f}" y1="{mt}" x2="{x_epa:.1f}" y2="{mt+ph_h}" stroke="#64748b" stroke-dasharray="5,4" stroke-width="1.3"/>')
    lines.append(f'  <text x="{x_epa+6:.1f}" y="{mt+18}" font-size="11" font-weight="600" fill="#475569">US EPA Cu²⁺ limit (1.3 ppm)</text>')

    lines.append(f'  <rect x="{ml}" y="{mt}" width="{pw}" height="{ph_h}" fill="none" stroke="#334155" stroke-width="1.4"/>')
    lines.append(f'  <text x="{ml + pw/2:.1f}" y="{H - 18}" font-size="13" font-weight="600" text-anchor="middle" fill="#0f172a">Equilibrium Cu²⁺ Concentration (ppm = mg/L)</text>')
    lines.append(f'  <text x="24" y="{mt + ph_h/2:.1f}" font-size="13" font-weight="600" text-anchor="middle" fill="#0f172a" transform="rotate(-90 24 {mt + ph_h/2:.1f})">Cu²⁺ Uptake Capacity (µg Cu²⁺ / g DCW)</text>')

    curves = [
        ("SSC_CuHelix_03 (n=2 Cu, 1e5 copies/cell)", 1e5, CANDIDATE_PARAMS["SSC_CuHelix_03_2Cu"], "#0284c7", "none"),
        ("SSC_CuHelix_03 (n=2 Cu, 5e4 copies/cell)", 5e4, CANDIDATE_PARAMS["SSC_CuHelix_03_2Cu"], "#0ea5e9", "6,3"),
        ("SSC_CuHelix_03 (n=1 Cu, 1e5 copies/cell)", 1e5, CANDIDATE_PARAMS["SSC_CuHelix_03_1Cu"], "#14b8a6", "6,3"),
        ("SSC_CuHelix_03 (n=1 Cu, 5e4 copies/cell)", 5e4, CANDIDATE_PARAMS["SSC_CuHelix_03_1Cu"], "#0f766e", "none"),
        ("SSC_CuPep_005 (n=1 Cu, 5e4 copies/cell)", 5e4, CANDIDATE_PARAMS["SSC_CuPep_005"], "#7c3aed", "none"),
        ("Carboxylate ctrl (5e4/cell, Mg²⁺ fouled)", 5e4, CANDIDATE_PARAMS["Carboxylate_Ctrl"], "#d97706", "3,3"),
    ]

    xs = [i * (x_max / 150.0) for i in range(151)]
    for label, copies, par, col, dash in curves:
        pts = [(sx(x), sy(q_cu_ug_per_g(x, SEAWATER_MG_MM, 7.4, copies, par))) for x in xs]
        dash_attr = f' stroke-dasharray="{dash}"' if dash != "none" else ""
        lines.append(f'  <polyline fill="none" stroke="{col}" stroke-width="2.6"{dash_attr} points="{polyline_points(pts)}"/>')

    # Legend box in middle-right above lowest curves? Place in top-right? Top-right has n=2 @ 1e5 (~65 ug/g).
    # Best open white space is bottom-right around y=24..54? Wait: curves sit at ~60, ~33, ~18, ~7.
    # Let's place legend cleanly at x=1.22..2.45, y=42..61? No, curve 2/3 sit at ~31..37!
    # Wait: if y_max=95, top space y=74..93 is 100% open above ALL curves! Let's check: max curve at 2.5 ppm is ~64 ug/g!
    # Even simpler: place a clean legend box at (sx(0.92), sy(93)) if y_max=95, wait let's keep y_max=80 or 95!
    # Let's check below: actually let's place legend in a clean 2-column strip or right-hand box if y_max=100: max value is ~65.
    lines_final = []
    # Re-render with y_max=100 so top-right legend (y=72..97) has zero overlap with any curve (max curve = 64 ug/g)!
    y_max = 100.0
    def sy2(y: float) -> float:
        return mt + ph_h - (y / y_max) * ph_h

    lines = svg_header(W, H, "Path 2 Langmuir Cu2+ Biosorption Isotherm")
    lines.append(f'  <text x="{ml}" y="28" font-size="18" font-weight="700" fill="#0f172a">Path 2 Model: Competitive Cu²⁺ Biosorption Isotherm (pH 7.4, 53 mM Mg²⁺ Seawater)</text>')
    lines.append(f'  <text x="{ml}" y="48" font-size="12" fill="#475569">Exact surface stoichiometry (5×10⁴–1×10⁵ Lpp-OmpA copies/cell, 3.57×10¹² cells/g DCW)</text>')

    for xv in [0.0, 0.5, 1.0, 1.5, 2.0, 2.5]:
        xx = sx(xv)
        lines.append(f'  <line x1="{xx:.1f}" y1="{mt}" x2="{xx:.1f}" y2="{mt+ph_h}" stroke="#e2e8f0" stroke-width="1"/>')
        lines.append(f'  <text x="{xx:.1f}" y="{mt+ph_h+22}" font-size="11.5" text-anchor="middle" fill="#334155">{xv:.1f}</text>')
    for yv in [0, 20, 40, 60, 80, 100]:
        yy = sy2(yv)
        lines.append(f'  <line x1="{ml}" y1="{yy:.1f}" x2="{ml+pw}" y2="{yy:.1f}" stroke="#e2e8f0" stroke-width="1"/>')
        lines.append(f'  <text x="{ml-10}" y="{yy+4:.1f}" font-size="11.5" text-anchor="end" fill="#334155">{yv}</text>')

    x_epa = sx(1.3)
    lines.append(f'  <line x1="{x_epa:.1f}" y1="{mt}" x2="{x_epa:.1f}" y2="{mt+ph_h}" stroke="#64748b" stroke-dasharray="5,4" stroke-width="1.3"/>')
    lines.append(f'  <text x="{x_epa-8:.1f}" y="{mt+18}" font-size="11" font-weight="600" text-anchor="end" fill="#475569">US EPA Cu²⁺ limit (1.3 ppm)</text>')

    lines.append(f'  <rect x="{ml}" y="{mt}" width="{pw}" height="{ph_h}" fill="none" stroke="#334155" stroke-width="1.4"/>')
    lines.append(f'  <text x="{ml + pw/2:.1f}" y="{H - 18}" font-size="13" font-weight="600" text-anchor="middle" fill="#0f172a">Equilibrium Cu²⁺ Concentration (ppm = mg/L)</text>')
    lines.append(f'  <text x="24" y="{mt + ph_h/2:.1f}" font-size="13" font-weight="600" text-anchor="middle" fill="#0f172a" transform="rotate(-90 24 {mt + ph_h/2:.1f})">Cu²⁺ Uptake Capacity (µg Cu²⁺ / g DCW)</text>')

    for label, copies, par, col, dash in curves:
        pts = [(sx(x), sy2(q_cu_ug_per_g(x, SEAWATER_MG_MM, 7.4, copies, par))) for x in xs]
        dash_attr = f' stroke-dasharray="{dash}"' if dash != "none" else ""
        lines.append(f'  <polyline fill="none" stroke="{col}" stroke-width="2.6"{dash_attr} points="{polyline_points(pts)}"/>')

    lx, ly, lw, lh = sx(1.34), sy2(98), 324, 146
    lines.append(f'  <rect x="{lx:.1f}" y="{ly:.1f}" width="{lw}" height="{lh}" fill="#ffffff" fill-opacity="0.95" stroke="#cbd5e1" rx="6"/>')
    for idx, (label, _, _, col, dash) in enumerate(curves):
        yy = ly + 21 + idx * 22.5
        dash_attr = f' stroke-dasharray="{dash}"' if dash != "none" else ""
        lines.append(f'  <line x1="{lx+12:.1f}" y1="{yy-4:.1f}" x2="{lx+36:.1f}" y2="{yy-4:.1f}" stroke="{col}" stroke-width="2.8"{dash_attr}/>')
        lines.append(f'  <text x="{lx+44:.1f}" y="{yy:.1f}" font-size="11.2" fill="#1e293b">{label}</text>')

    lines.append("</svg>")
    out_path.write_text("\n".join(lines), encoding="utf-8")


def make_ph_svg(out_path: Path) -> None:
    W, H = 820, 480
    ml, mr, mt, mb = 85, 35, 68, 70
    pw, ph_h = W - ml - mr, H - mt - mb

    x_min, x_max = 3.0, 9.0
    y_max = 116.0  # Extra headroom above 100% for band labels!

    def sx(x: float) -> float:
        return ml + ((x - x_min) / (x_max - x_min)) * pw

    def sy(y: float) -> float:
        return mt + ph_h - (y / y_max) * ph_h

    lines = svg_header(W, H, "Path 2 pH Capture and Acid Regeneration Curve")
    lines.append(f'  <text x="{ml}" y="28" font-size="18" font-weight="700" fill="#0f172a">Path 2 Model: pH-Triggered Cu²⁺ Capture &amp; Acid Regeneration (5 ppm Cu²⁺)</text>')
    lines.append(f'  <text x="{ml}" y="48" font-size="12" fill="#475569">Histidine protonation (pKₐ ≈ 6.0) enables capture at pH 6.5–8.0 and &gt;95% stripping at pH 4.0–4.5</text>')

    # Shaded operating bands
    rx1, rx2 = sx(3.5), sx(4.5)
    cx1, cx2 = sx(6.5), sx(8.2)
    lines.append(f'  <rect x="{rx1:.1f}" y="{mt}" width="{rx2-rx1:.1f}" height="{ph_h}" fill="#fef3c7" fill-opacity="0.65"/>')
    lines.append(f'  <text x="{(rx1+rx2)/2:.1f}" y="{sy(108.5):.1f}" font-size="10.5" font-weight="700" text-anchor="middle" fill="#92400e">Acid Strip (pH 3.5–4.5)</text>')

    lines.append(f'  <rect x="{cx1:.1f}" y="{mt}" width="{cx2-cx1:.1f}" height="{ph_h}" fill="#dcfce7" fill-opacity="0.55"/>')
    lines.append(f'  <text x="{(cx1+cx2)/2:.1f}" y="{sy(108.5):.1f}" font-size="10.5" font-weight="700" text-anchor="middle" fill="#166534">Capture Window (pH 6.5–8.2)</text>')

    for xv in [3, 4, 5, 6, 7, 8, 9]:
        xx = sx(xv)
        lines.append(f'  <line x1="{xx:.1f}" y1="{mt}" x2="{xx:.1f}" y2="{mt+ph_h}" stroke="#e2e8f0" stroke-width="1"/>')
        lines.append(f'  <text x="{xx:.1f}" y="{mt+ph_h+22}" font-size="11.5" text-anchor="middle" fill="#334155">{xv:.1f}</text>')
    for yv in [0, 20, 40, 60, 80, 100]:
        yy = sy(yv)
        lines.append(f'  <line x1="{ml}" y1="{yy:.1f}" x2="{ml+pw}" y2="{yy:.1f}" stroke="#e2e8f0" stroke-width="1"/>')
        lines.append(f'  <text x="{ml-10}" y="{yy+4:.1f}" font-size="11.5" text-anchor="end" fill="#334155">{yv}%</text>')

    lines.append(f'  <rect x="{ml}" y="{mt}" width="{pw}" height="{ph_h}" fill="none" stroke="#334155" stroke-width="1.4"/>')
    lines.append(f'  <text x="{ml + pw/2:.1f}" y="{H - 18}" font-size="13" font-weight="600" text-anchor="middle" fill="#0f172a">Solution pH</text>')
    lines.append(f'  <text x="24" y="{mt + ph_h/2:.1f}" font-size="13" font-weight="600" text-anchor="middle" fill="#0f172a" transform="rotate(-90 24 {mt + ph_h/2:.1f})">Relative Cu²⁺ Site Occupancy (% of Qmax)</text>')

    phs = [3.0 + 0.05 * i for i in range(121)]
    ph_curves = [
        ("SSC_CuHelix_03 (freshwater, 0 mM Mg²⁺)", 0.0, CANDIDATE_PARAMS["SSC_CuHelix_03_1Cu"], "#0f766e", "none"),
        ("SSC_CuHelix_03 (seawater, 53 mM Mg²⁺)", SEAWATER_MG_MM, CANDIDATE_PARAMS["SSC_CuHelix_03_1Cu"], "#0284c7", "6,3"),
        ("SSC_CuPep_005 (seawater, 53 mM Mg²⁺)", SEAWATER_MG_MM, CANDIDATE_PARAMS["SSC_CuPep_005"], "#7c3aed", "none"),
        ("Carboxylate ctrl (53 mM Mg²⁺)", SEAWATER_MG_MM, CANDIDATE_PARAMS["Carboxylate_Ctrl"], "#d97706", "3,3"),
    ]
    for label, mg, par, col, dash in ph_curves:
        pts = [
            (sx(p), sy(100.0 * theta_cu(5.0, mg, p, par["kd_cu_um"], par["kd_mg_mm"], par["pka"], par["coop_m"])))
            for p in phs
        ]
        dash_attr = f' stroke-dasharray="{dash}"' if dash != "none" else ""
        lines.append(f'  <polyline fill="none" stroke="{col}" stroke-width="2.6"{dash_attr} points="{polyline_points(pts)}"/>')

    lx, ly, lw, lh = sx(3.08), sy(96), 258, 104
    lines.append(f'  <rect x="{lx:.1f}" y="{ly:.1f}" width="{lw}" height="{lh}" fill="#ffffff" fill-opacity="0.95" stroke="#cbd5e1" rx="6"/>')
    for idx, (label, _, _, col, dash) in enumerate(ph_curves):
        yy = ly + 21 + idx * 22.5
        dash_attr = f' stroke-dasharray="{dash}"' if dash != "none" else ""
        lines.append(f'  <line x1="{lx+10:.1f}" y1="{yy-4:.1f}" x2="{lx+32:.1f}" y2="{yy-4:.1f}" stroke="{col}" stroke-width="2.6"{dash_attr}/>')
        lines.append(f'  <text x="{lx+39:.1f}" y="{yy:.1f}" font-size="10.4" fill="#1e293b">{label}</text>')

    lines.append("</svg>")
    out_path.write_text("\n".join(lines), encoding="utf-8")


def make_salt_svg(out_path: Path) -> None:
    W, H = 820, 480
    ml, mr, mt, mb = 85, 35, 68, 70
    pw, ph_h = W - ml - mr, H - mt - mb

    x_max = 100.0
    y_max = 114.0  # Extra headroom above 100% for seawater marker label

    def sx(x: float) -> float:
        return ml + (x / x_max) * pw

    def sy(y: float) -> float:
        return mt + ph_h - (y / y_max) * ph_h

    lines = svg_header(W, H, "Path 2 Seawater Salt-Resistance Curve")
    lines.append(f'  <text x="{ml}" y="28" font-size="18" font-weight="700" fill="#0f172a">Path 2 Model: Salt-Resistance Across Mg²⁺ Salinity (5 ppm Cu²⁺, pH 7.4)</text>')
    lines.append(f'  <text x="{ml}" y="48" font-size="12" fill="#475569">0-Cys His array retains &gt;99% of salt-free Cu²⁺ uptake at seawater Mg²⁺ (53 mM), vs. severe fouling in Asp/Glu controls</text>')

    for xv in [0, 20, 40, 60, 80, 100]:
        xx = sx(xv)
        lines.append(f'  <line x1="{xx:.1f}" y1="{mt}" x2="{xx:.1f}" y2="{mt+ph_h}" stroke="#e2e8f0" stroke-width="1"/>')
        lines.append(f'  <text x="{xx:.1f}" y="{mt+ph_h+22}" font-size="11.5" text-anchor="middle" fill="#334155">{xv}</text>')
    for yv in [0, 20, 40, 60, 80, 100]:
        yy = sy(yv)
        lines.append(f'  <line x1="{ml}" y1="{yy:.1f}" x2="{ml+pw}" y2="{yy:.1f}" stroke="#e2e8f0" stroke-width="1"/>')
        lines.append(f'  <text x="{ml-10}" y="{yy+4:.1f}" font-size="11.5" text-anchor="end" fill="#334155">{yv}%</text>')

    x_sw = sx(SEAWATER_MG_MM)
    lines.append(f'  <line x1="{x_sw:.1f}" y1="{mt}" x2="{x_sw:.1f}" y2="{mt+ph_h}" stroke="#0ea5e9" stroke-dasharray="6,4" stroke-width="1.6"/>')
    lines.append(f'  <text x="{x_sw+7:.1f}" y="{sy(107):.1f}" font-size="11.5" font-weight="700" fill="#0369a1">Seawater (53 mM Mg²⁺)</text>')

    lines.append(f'  <rect x="{ml}" y="{mt}" width="{pw}" height="{ph_h}" fill="none" stroke="#334155" stroke-width="1.4"/>')
    lines.append(f'  <text x="{ml + pw/2:.1f}" y="{H - 18}" font-size="13" font-weight="600" text-anchor="middle" fill="#0f172a">Competing Mg²⁺ Concentration (mM)</text>')
    lines.append(f'  <text x="24" y="{mt + ph_h/2:.1f}" font-size="13" font-weight="600" text-anchor="middle" fill="#0f172a" transform="rotate(-90 24 {mt + ph_h/2:.1f})">Retained Cu²⁺ Binding (% of Salt-Free Uptake)</text>')

    mgs = [float(i) for i in range(101)]
    salt_curves = [
        ("SSC_CuHelix_03 (n=1, Kd_Mg = 500 mM)", CANDIDATE_PARAMS["SSC_CuHelix_03_1Cu"], "#0f766e", "none"),
        ("SSC_CuHelix_03 (n=2, Kd_Mg = 500 mM)", CANDIDATE_PARAMS["SSC_CuHelix_03_2Cu"], "#0284c7", "6,3"),
        ("SSC_CuPep_005 (Kd_Mg = 20 mM, Asp20 site)", CANDIDATE_PARAMS["SSC_CuPep_005"], "#7c3aed", "none"),
        ("Carboxylate-rich control (Kd_Mg = 2 mM)", CANDIDATE_PARAMS["Carboxylate_Ctrl"], "#d97706", "3,3"),
    ]
    for label, par, col, dash in salt_curves:
        ref = theta_cu(5.0, 0.0, 7.4, par["kd_cu_um"], par["kd_mg_mm"], par["pka"], par["coop_m"])
        pts = [
            (sx(m), sy(100.0 * theta_cu(5.0, m, 7.4, par["kd_cu_um"], par["kd_mg_mm"], par["pka"], par["coop_m"]) / ref))
            for m in mgs
        ]
        dash_attr = f' stroke-dasharray="{dash}"' if dash != "none" else ""
        lines.append(f'  <polyline fill="none" stroke="{col}" stroke-width="2.6"{dash_attr} points="{polyline_points(pts)}"/>')

    lx, ly, lw, lh = sx(44), sy(72), 348, 108
    lines.append(f'  <rect x="{lx:.1f}" y="{ly:.1f}" width="{lw}" height="{lh}" fill="#ffffff" fill-opacity="0.95" stroke="#cbd5e1" rx="6"/>')
    for idx, (label, _, col, dash) in enumerate(salt_curves):
        yy = ly + 22 + idx * 23
        dash_attr = f' stroke-dasharray="{dash}"' if dash != "none" else ""
        lines.append(f'  <line x1="{lx+12:.1f}" y1="{yy-4:.1f}" x2="{lx+38:.1f}" y2="{yy-4:.1f}" stroke="{col}" stroke-width="2.8"{dash_attr}/>')
        lines.append(f'  <text x="{lx+46:.1f}" y="{yy:.1f}" font-size="11.2" fill="#1e293b">{label}</text>')

    lines.append("</svg>")
    out_path.write_text("\n".join(lines), encoding="utf-8")


def main() -> None:
    FIG_DIR.mkdir(parents=True, exist_ok=True)
    RES_DIR.mkdir(parents=True, exist_ok=True)

    make_langmuir_svg(FIG_DIR / "path2_langmuir_isotherm.svg")
    make_ph_svg(FIG_DIR / "path2_ph_capture_release.svg")
    make_salt_svg(FIG_DIR / "path2_salt_resistance.svg")

    rows = []
    for key, par in CANDIDATE_PARAMS.items():
        for reg_name, copies in COPY_REGIMES.items():
            qmax = qmax_ug_per_g(copies, par["n_cu"])
            q_5ppm_fw = q_cu_ug_per_g(5.0, 0.0, 7.4, copies, par)
            q_5ppm_sw = q_cu_ug_per_g(5.0, SEAWATER_MG_MM, 7.4, copies, par)
            q_5ppm_acid = q_cu_ug_per_g(5.0, SEAWATER_MG_MM, 4.2, copies, par)
            retained_sw_pct = 100.0 * q_5ppm_sw / q_5ppm_fw
            stripped_acid_pct = 100.0 * (1.0 - q_5ppm_acid / q_5ppm_sw)
            # mL of 1.3 ppm (EPA limit) Cu2+ water cleaned per L of OD600=5.0 concentrated biosorbent (1.75 g DCW/L)
            # 1.75 g DCW * q_ug_per_g = total ug Cu; divided by 1300 ug/L = L cleaned
            liters_epa_per_l_od5 = (q_5ppm_sw * (5.0 * OD600_TO_G_DCW_L)) / 1300.0
            rows.append({
                "candidate": key,
                "expression_regime": reg_name,
                "copies_per_cell": int(copies),
                "n_cu": par["n_cu"],
                "qmax_ug_per_g": round(qmax, 2),
                "uptake_5ppm_freshwater_ug_g": round(q_5ppm_fw, 2),
                "uptake_5ppm_seawater_ug_g": round(q_5ppm_sw, 2),
                "salt_retention_pct": round(retained_sw_pct, 2),
                "uptake_5ppm_pH4_2_ug_g": round(q_5ppm_acid, 2),
                "acid_strip_efficiency_pct": round(stripped_acid_pct, 2),
                "mL_1_3ppm_cleaned_per_L_OD5": round(liters_epa_per_l_od5 * 1000.0, 1),
            })

    csv_path = RES_DIR / "path2_metrics.csv"
    with csv_path.open("w", newline="", encoding="utf-8") as f:
        writer = csv.DictWriter(f, fieldnames=list(rows[0].keys()))
        writer.writeheader()
        writer.writerows(rows)

    print("Generated 3 SVG plots and results/path2_metrics.csv")
    for r in rows:
        if r["copies_per_cell"] in (50000, 100000):
            print(
                f"  {r['candidate']:20s} | {r['copies_per_cell']:6d}/cell | Qmax={r['qmax_ug_per_g']:6.2f} ug/g | "
                f"5ppm_SW={r['uptake_5ppm_seawater_ug_g']:6.2f} ug/g ({r['salt_retention_pct']:5.1f}% ret) | "
                f"Strip@pH4.2={r['acid_strip_efficiency_pct']:5.1f}%"
            )


if __name__ == "__main__":
    main()
