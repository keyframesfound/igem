# iGEM 2027 Dry-Lab: Salt-Resistant $\text{Cu}^{2+}$-Binding Metallopeptides on *E. coli* Lpp-OmpA

**Rational sequence engineering, AlphaFold 3 metallopeptide validation, Lpp-OmpA fusion linker optimization, competitive biophysical modeling, and synthesis-ready DNA constructs.**

> **Bottom Line:** Starting from an *in silico* random-motif library (`candidates.fasta`), we diagnosed disulfide-locking and disorder risks across the top ColabFold apo candidates, rationally engineered a **0-Cys salt-bridged $\alpha$-helical 6-His peptide (`SSC_CuHelix_03`: `SAEHEAHAKAHEAHAKQHEAHQKS`)**, validated **$\text{Cu}^{2+}$ over $\text{Mg}^{2+}$ selectivity** in AlphaFold 3 (`Seed 42`), rescued helix stability on the **Lpp-OmpA** anchor by replacing `(GGGGS)₂` with a rigid **`AEAAAKEAAAKA`** rod linker (`+20.8` to `+22.4` pLDDT, `20/20` peptide $\alpha$-helix H-bonds), and built a Path 2 Langmuir/pH biosorption model plus codon-diversified *E. coli* cloning constructs.

---

## Table of Contents
1. [Project Motivation & HSAB Chemistry](#1-project-motivation--hsab-chemistry)
2. [DBTL Cycle 1: ColabFold Apo Screen of Random-Library Candidates](#2-dbtl-cycle-1-colabfold-apo-screen-of-random-library-candidates)
3. [DBTL Cycle 2: Rational 0-Cys $\alpha$-Helical Design & AlphaFold 3 Holo Validation](#3-dbtl-cycle-2-rational-0-cys-%CE%B1-helical-design--alphafold-3-holo-validation)
4. [DBTL Cycle 3: Full Lpp-OmpA Fusion & Rigid-Linker Optimization](#4-dbtl-cycle-3-full-lpp-ompA-fusion--rigid-linker-optimization)
5. [Path 2 Biophysical Model: Isotherm, pH Regeneration & Salt Resistance](#5-path-2-biophysical-model-isotherm-ph-regeneration--salt-resistance)
6. [Ready-to-Order *E. coli* DNA Constructs & Wet-Lab Plan](#6-ready-to-order-e-coli-dna-constructs--wet-lab-plan)
7. [Repository Structure & Reproducibility](#7-repository-structure--reproducibility)

---

## 1. Project Motivation & HSAB Chemistry

Conventional heavy-metal biosorbents rely heavily on negatively charged carboxylate groups ($\text{Asp}/\text{Glu}$) or free thiols ($\text{Cys}$), which fail in real saline wastewater or *E. coli* surface display for two reasons:
1. **Saltwater Fouling (Hard–Soft Acid–Base Principle):** Seawater and brackish industrial streams contain high concentrations of hard cations ($\sim 53\text{ mM Mg}^{2+}$, $\sim 0.47\text{ M Na}^+$) that outcompete trace $\text{Cu}^{2+}$ on hard oxygen ligands ($\text{Asp}/\text{Glu}$). Borderline **Histidine imidazole nitrogens ($\text{ND1}/\text{NE2}$)** selectively favor borderline $\text{Cu}^{2+}$ over hard $\text{Mg}^{2+}$ and $\text{Na}^+$.
2. **Oxidizing Periplasm on Lpp-OmpA:** *E. coli* **Lpp(1–29)–OmpA(46–159)** routes displayed peptides through the oxidizing periplasm (where DsbA catalyzes disulfide formation) onto the aerobic outer membrane. Multi-cysteine peptides risk locking into non-binding intramolecular disulfides or intermolecular aggregates before encountering $\text{Cu}^{2+}$.

---

## 2. DBTL Cycle 1: ColabFold Apo Screen of Random-Library Candidates

Using [`snippet.py`](snippet.py), 30 candidate peptides were generated (`candidates.fasta`, `candidates_summary.csv`) and top candidates (`SSC_CuPep_001`, `002`, `005`) were folded with ColabFold (`AlphaFold2-ptm`) and inspected via PDB coordinate parsing + Mol\* Viewer.

| Metric (ColabFold Apo, `rank_001`) | `SSC_CuPep_001` (4-Cys, 5-His) | `SSC_CuPep_002` (2-Cys, 5-His) | `SSC_CuPep_005` (0-Cys, 6-His) |
| :--- | :--- | :--- | :--- |
| **Sequence (Length)** | `SHTTSDTTCGHCHCGHCDSSQTH` (23 aa) | `SHAEADCGGHGHSGHGCGGHG` (21 aa) | `ANHGDHHATHANNQEHGGHDE` (21 aa) |
| **Mean pLDDT (Whole / Core)** | 63.66 / 70.33 (res 9–17) | 58.35 / 59.41 (res 7–20) | 67.99 / 68.20 (res 3–19) |
| **Disulfide Risk (`SG–SG <= 2.5 Å`)** | **WARNING:** `C9:SG–C17:SG = 1.51 Å` | **PASS:** `C7:SG–C17:SG = 3.54 Å` | **PASS:** 0 Cys |
| **Cradle Pairs (`3.0–5.5 Å`)** | 4 pairs (`3.30–4.76 Å`) | 1 pair (`C7:SG–C17:SG = 3.54 Å`) | 2 pairs (`H16–H19: 3.85, 5.38 Å`) |
| **Min / Max Inter-Donor Dist (Å)** | 1.51 / 15.30 | 3.54 / 30.80 | 3.85 / 44.56 |
| **Mol\* Apo Fold & Exposure** | $\beta$-hairpin; `C9–C17` locked at stem | Open Gly-rich loop; all 7 exposed | Extended wavy coil; all 6 His exposed |
| **Apo Screening Verdict** | **WARNING** | **WARNING** | **WARNING** |

| `SSC_CuPep_001` (4-Cys, Disulfide Lock) | `SSC_CuPep_002` (2-Cys, Open Loop) | `SSC_CuPep_005` (0-Cys, Extended Coil) |
| :---: | :---: | :---: |
| <img src="figures/SSC_CuPep_001_molstar.png" width="250" alt="SSC_CuPep_001 Mol*"> | <img src="figures/SSC_CuPep_002_molstar.png" width="250" alt="SSC_CuPep_002 Mol*"> | <img src="figures/SSC_CuPep_005_molstar.png" width="250" alt="SSC_CuPep_005 Mol*"> |

**Learnings from Cycle 1:**
- `SSC_CuPep_001` forms a pre-organized $\beta$-hairpin cradle (`H13:ND1–C14:SG = 3.30 Å`, `C9:SG–C12:SG = 3.46 Å`, `H13:NE2–C14:SG = 4.09 Å`, `C12:SG–C17:SG = 4.76 Å`), **but `C9:SG` and `C17:SG` sit `1.51 Å` apart** across the hairpin base, creating a severe disulfide-locking/steric-clash risk on Lpp-OmpA.
- `SSC_CuPep_002` avoids immediate disulfide locking (`3.54 Å`), yet still carries 2 oxidizable cysteines and low apo confidence (`58.35` pLDDT).
- `SSC_CuPep_005` eliminates Cys completely, but `SPACER_POOL` (`GGGSSSSTTTAAANNQQDDDEEEHH`) produces an unfolded apo coil (`max 44.56 Å` across His donors).

---

## 3. DBTL Cycle 2: Rational 0-Cys $\alpha$-Helical Design & AlphaFold 3 Holo Validation

### Rational Helical-Wheel Engineering
To combine **zero disulfide risk**, **rigid pre-organization**, and **minimal non-specific salt charge**, we designed **`SSC_CuHelix_03`** (`SAEHEAHAKAHEAHAKQHEAHQKS`, 24 aa, passes all [`snippet.py`](snippet.py) filters with `hsab_score = 10.444`, `GRAVY = -1.704`, `net_charge_ph7 = -0.40`):
- **Single-Face 6-His Array:** Alternating `i, i+3` / `i, i+4` spacing places **`H4, H7, H11, H14, H18, H21`** along one solvent-exposed $100^\circ$ arc ($200^\circ\text{–}300^\circ$ on the helical wheel).
- **Opposite-Face Salt-Bridge Stabilization:** Three `i, i+4` **`Glu–Lys` salt bridges** (`E5–K9`, `E12–K16`, `E19–K23` on $0^\circ\text{–}80^\circ$) plus an `S–A–E` N-cap and `Ala` spacers lock the $\alpha$-helix backbone.

### AlphaFold 3 Holo Validation (`Seed 42`, `model_0.cif`)

| Job | Peptide / Metal | `ranking_score` | `ipTM` / `pTM` | `PAE min` (Å) | Mean pLDDT (Whole / Core / Ion) | Closest Metal–Donor Contacts (Å) | `His–His` (`3.0–5.5 Å`) | Verdict |
| :--- | :--- | :---: | :---: | :---: | :---: | :--- | :---: | :--- |
| **`ssc_cuhelix_03`** | `SSC_CuHelix_03` + `1 Cu²⁺` | **0.94** | **0.46** / 0.37 | **1.20** | **93.08** / **94.56** / **86.63** | `H11:ND1 = 2.11`, `H7:NE2 = 2.15` *(inner-sphere)* | **2** (`4.17`, `4.59`) | **PASS** |
| **`ssc_cuhelix_03_2cu`** | `SSC_CuHelix_03` + `2 Cu²⁺` | **0.91** | 0.41 / **0.42** | 1.21 (B), 1.68 (C) | **95.38** / **96.28** / 86.17 (B), 85.23 (C) | `CU(B)`: `H7:NE2=1.75`, `H11:NE2=1.87`<br>`CU(C)`: `H18:ND1=2.72`, `H14:NE2=3.22` | **4** (`3.10–5.19`) | **PASS** |
| **`ssc_cuhelix_03_mg`** | `SSC_CuHelix_03` + `1 Mg²⁺` *(Salt Control)* | 0.85 | **0.33** / 0.43 | **2.88** | 97.45 / 98.15 / 89.89 | **0 His contacts $\le 4.5$ Å** (`Q22:O=2.58`, `E19:O=3.28`) | 0 (`min 5.51`) | **PASS (Selectivity)** |
| **`ssc_cuhelix_03_zn`** | `SSC_CuHelix_03` + `1 Zn²⁺` *(Rival Stress Test)* | 0.94 | 0.46 / 0.35 | 1.25 | 92.58 / 93.93 / 87.72 | `H11:ND1 = 2.06`, `H7:NE2 = 2.10` | 3 (`3.84–5.12`) | **WARNING (`Zn²⁺` rival)** |
| **`ssc_cupep_005_cu`** | `SSC_CuPep_005` + `1 Cu²⁺` | 0.75 | 0.27 / 0.20 | 1.22 | 88.88 / 90.24 / 87.16 | `H6:NE2=1.76`, `H16:NE2=2.02`, `H10:NE2=2.19`, `H7:ND1=2.54` | **17** (`3.41–5.45`) | **PASS (Induced-Fit)** |
| **`ssc_cupep_005_mg`** | `SSC_CuPep_005` + `1 Mg²⁺` *(Salt Control)* | 0.73 | **0.24** / 0.21 | 1.96 | 91.85 / 92.49 / 82.11 | `ASP20:OD1 = 2.21` *(Asp carboxylate)*, `H6:ND1=2.85` | 3 (`4.37–4.87`) | **PASS (Selectivity)** |

| `SSC_CuHelix_03` + `1 Cu²⁺` | `SSC_CuHelix_03` + `2 Cu²⁺` |
| :---: | :---: |
| <img src="figures/SSC_CuHelix_03_1Cu_molstar.png" width="380" alt="SSC_CuHelix_03 1 Cu2+"> | <img src="figures/SSC_CuHelix_03_2Cu_molstar.png" width="380" alt="SSC_CuHelix_03 2 Cu2+"> |

**Key Insights from Cycle 2:**
- **Pre-organized vs. Induced-Fit:** `SSC_CuHelix_03` maintains $>93$ pLDDT across all conformations and chelates $\text{Cu}^{2+}$ at $2.11\text{–}2.15\text{ Å}$ (`ipTM 0.46`), whereas `SSC_CuPep_005` folds around $\text{Cu}^{2+}$ via induced fit into a 3–4 His pocket (`ipTM 0.27`, `ranking_score 0.75`).
- **HSAB $\text{Mg}^{2+}$ Rejection:** With $\text{Mg}^{2+}$, `SSC_CuHelix_03` makes **zero Histidine contacts** (`ipTM` drops `0.46 -> 0.33`, `PAE min` worsens `1.20 -> 2.88 Å`, while back-face salt bridges `E5–K9 = 3.45 Å` and `E12–K16 = 3.78 Å` hold the helix rigid at `97.45` pLDDT). In `SSC_CuPep_005`, $\text{Mg}^{2+}$ coordinates the C-terminal `Asp20` carboxylate (`2.21 Å`).
- **$\text{Zn}^{2+}$ Competition Stress Test:** AlphaFold 3 predicts similar local binding geometry for $\text{Zn}^{2+}$ (`2.06–2.10 Å`) because AF3 cannot compute relative $\Delta\Delta G$ affinities between transition metals. Under the **Irving–Williams stability series** ($\text{Cu}^{2+} > \text{Zn}^{2+} > \text{Ni}^{2+} > \text{Co}^{2+} > \text{Fe}^{2+} > \text{Mn}^{2+} > \text{Mg}^{2+}$), $\text{Cu}^{2+}$ is expected to outcompete $\text{Zn}^{2+}$ on Histidine sites—making a $\text{Cu}^{2+}/\text{Zn}^{2+}$ competition assay an essential wet-lab check.

---

## 4. DBTL Cycle 3: Full Lpp-OmpA Fusion & Rigid-Linker Optimization

We fused `SSC_CuHelix_03` to the processed Georgiou **Lpp(1–9)–OmpA(46–159)** anchor (`CSSNAKIDQ` + `OmpA` residues `46–159` from UniProt P69776 / P0A910) and performed an AlphaFold 3 A/B test comparing a flexible `(GGGGS)₂` linker (`157 aa`) against a rigid helical **`AEAAAKEAAAKA`** rod linker (`159 aa`).

| Metric (`model_0.cif`, `Seed 42`) | Floppy `(GGGGS)₂` + `1 Cu²⁺` | Rigid `AEAAAKEAAAKA` + `1 Cu²⁺` | Rigid `AEAAAKEAAAKA` + `2 Cu²⁺` |
| :--- | :---: | :---: | :---: |
| **`ipTM` / `pTM`** | 0.63 / 0.49 | **0.71 / 0.54** | 0.63 / 0.48 |
| **`PAE min` (Å)** | 5.98 | **4.13** | 4.87 (B), 7.17 (C) |
| **`fraction_disordered` / `ranking_score`** | 0.34 / 0.77 *(AF3 disorder bonus)* | **0.00** / 0.67 | **0.09** / 0.65 |
| **Mean pLDDT (Whole / OmpA Anchor)** | 67.10 / 73.84 | **76.82 / 80.77** | 73.77 / 76.43 |
| **Linker pLDDT** | 33.59 | **55.44** | **56.18** |
| **`SSC_CuHelix_03` Peptide pLDDT** | 46.50 | **67.26** | **68.89** |
| **$\alpha$-Helix H-bonds (`O_i–N_{i+4} <= 3.5 Å`)** | 0/20 (unwound tail) | **32/32** (**20/20** inside peptide) | **30/32** (**18/20** inside peptide) |
| **Barrel Contacts `< 4.5 Å` (min dist)** | 0 (`19.33 Å`) | 109 (`2.58 Å`, tilted via `C1` bridge) | **5** (`3.15 Å`, grazing only) |
| **`Cu²⁺` Binding Site (`model_0`)** | Drifted to `OmpA H79:NE2` (`2.44 Å`) | `H139:NE2` (`1.97 Å`) + un-lipidated `C1:N` (`1.67 Å`) | **`H142–H146`** (`1.79, 2.01 Å`) & **`H149–H153`** (`1.78, 1.84 Å`) |

| Floppy `(GGGGS)₂` Fusion (`+ 1 Cu²⁺`) | Rigid `AEAAAKEAAAKA` Fusion (`+ 1 Cu²⁺`) |
| :---: | :---: |
| <img src="figures/LppOmpA_Flex_CuHelix03_1Cu_molstar.png" width="380" alt="LppOmpA Flex Fusion"> | <img src="figures/LppOmpA_Rigid_CuHelix03_1Cu_molstar.png" width="380" alt="LppOmpA Rigid Fusion"> |

**Why Rigid `AEAAAKEAAAKA` Wins:**
- `(GGGGS)₂` decoupled the peptide from the anchor, dropping peptide pLDDT to `46.50` (`0/20` helical H-bonds) and letting $\text{Cu}^{2+}$ drift to `OmpA H79` in `model_0`. *(In the matching `Mg²⁺` control `lppompa_cuhelix03_mg`, $\text{Mg}^{2+}$ made **0 contacts** with `SSC_CuHelix_03` across all 5 models.)*
- **`AEAAAKEAAAKA`** propagated a stiff, continuous 10-turn $\alpha$-helical rod directly out of the `Lpp-OmpA` cradle (`+20.8` to `+22.4` peptide pLDDT, `20/20` canonical helical H-bonds, `0.00` disorder, `ipTM 0.71`), and in `2 Cu²⁺` both $\text{Cu}^{2+}$ ions bind cleanly along the solvent-exposed `SSC_CuHelix_03` His ridge (`H142–H146` and `H149–H153`) across `model_0`–`model_3`.

---

## 5. Path 2 Biophysical Model: Isotherm, pH Regeneration & Salt Resistance

Implemented in [`scripts/path2_biophysical_model.py`](scripts/path2_biophysical_model.py) (results exported to [`results/path2_metrics.csv`](results/path2_metrics.csv)), linking AF3 stoichiometry directly to whole-cell biosorption:

$$Q_{\max} = \frac{N_{\text{copies}} \cdot n_{\text{Cu}} \cdot \text{MW}_{\text{Cu}}}{N_A \cdot m_{\text{cell}}}, \qquad \theta_{\text{Cu}}(\text{pH}, [\text{Mg}^{2+}]) = \frac{[\text{Cu}^{2+}]}{[\text{Cu}^{2+}] + K_{d,\text{Cu}}\left(1 + 10^{\text{p}K_a - \text{pH}}\right)^m \left(1 + \frac{[\text{Mg}^{2+}]}{K_{d,\text{Mg}}}\right)}$$

Using *E. coli* dry cell mass $m_{\text{cell}} = 2.8 \times 10^{-13}\text{ g DCW/cell}$ ($3.57 \times 10^{12}\text{ cells/g DCW}$), $\text{His p}K_a = 6.0$ ($m = 2$), and seawater $[\text{Mg}^{2+}] = 53\text{ mM}$:

| Model Regime ($5\times 10^4\text{ copies/cell}$) | $Q_{\max}$ ($\mu\text{g Cu}^{2+}/\text{g DCW}$) | Uptake @ 5 ppm SW ($\mu\text{g/g}$) | Salt Retention vs. Freshwater | Acid Strip @ pH 4.2 |
| :--- | :---: | :---: | :---: | :---: |
| **`SSC_CuHelix_03` ($n=1\text{ Cu}^{2+}$, $K_{d,\text{Cu}}=2\ \mu\text{M}$)** | 18.84 | 18.29 | **99.7%** | **99.1%** |
| **`SSC_CuHelix_03` ($n=2\text{ Cu}^{2+}$, AF3 dual-site)** | **37.69** *(75.37 @ $10^5$/cell)* | **35.02** *(70.05 @ $10^5$/cell)* | **99.3%** | **99.6%** |
| **`SSC_CuPep_005` ($n=1\text{ Cu}^{2+}$, Asp20 $\text{Mg}^{2+}$ site)** | 18.84 | 17.94 | 96.5% | 99.5% |
| **Carboxylate Control ($\text{Asp}/\text{Glu}$, $K_{d,\text{Mg}}=2\text{ mM}$)** | 18.84 | 6.85 | **38.7%** *(fouled)* | 51.3% |

<p align="center">
  <img src="figures/path2_langmuir_isotherm.svg" width="760" alt="Path 2 Langmuir Isotherm"><br><br>
  <img src="figures/path2_ph_capture_release.svg" width="760" alt="Path 2 pH Capture and Release"><br><br>
  <img src="figures/path2_salt_resistance.svg" width="760" alt="Path 2 Salt Resistance">
</p>

---

## 6. Ready-to-Order *E. coli* DNA Constructs & Wet-Lab Plan

Generated and verified in [`constructs/CONSTRUCTS.md`](constructs/CONSTRUCTS.md) and [`constructs/dna_constructs.fasta`](constructs/dna_constructs.fasta) via [`scripts/design_dna_constructs.py`](scripts/design_dna_constructs.py). All 4 constructs include the 20-aa Lpp signal peptide (`MKATKLVLGAVILGSTLLAG`), double stop (`TAATAA`), exact lossless back-translation, zero homopolymers $\ge 6\text{ bp}$, zero internal Shine–Dalgarno (`AGGAGG`) sites, and **zero restriction sites** (`EcoRI`, `XbaI`, `SpeI`, `PstI`, `BsaI`, `BsmBI`, `SapI`, `NdeI`, `BamHI`, `XhoI`) on both strands.

| Construct ID | Length (aa / bp) | GC% | Max Tail / CDS Repeat | Role |
| :--- | :---: | :---: | :---: | :--- |
| **`LppOmpA_Rigid_SSC_CuHelix_03`** | 179 aa / 543 bp | 52.85% | 0 bp / 0 bp | **Primary candidate:** rigid $\alpha$-helical rod + 0-Cys 6-His array |
| **`LppOmpA_Flex_SSC_CuPep_005`** | 174 aa / 528 bp | 53.03% | 0 bp / 0 bp | **DBTL benchmark:** library-derived induced-fit 4-His pocket |
| **`LppOmpA_Rigid_SSC_CuHelix_03_6A`** | 179 aa / 543 bp | 54.33% | 8 bp / 0 bp | **Knockout control:** all 6 His $\to$ Ala (`SAEAEAAAKAAEAAAKQAEAAQKS`) |
| **`LppOmpA_Empty`** | 143 aa / 435 bp | 52.41% | 0 bp / 0 bp | **Baseline control:** empty Lpp-OmpA membrane anchor |

> **Wet-Lab Tag Warning:** Do **not** append a $6\times\text{His}$ tag (it binds $\text{Cu}^{2+}$ and confounds assays). Use an **HA (`YPYDVPDYA`)** or **Strep-tag II (`WSHPQFEK`)** tag if antibody display verification is needed.

### Recommended Wet-Lab Validation Sequence
1. **Outer-Membrane Display Verification:** Proteinase K surface accessibility assay or anti-HA/Strep immunofluorescence.
2. **Salt-Resistant $\text{Cu}^{2+}$ Biosorption:** Compare $\text{CuSO}_4$ depletion across all 4 constructs in freshwater buffer vs. artificial seawater ($\sim 0.5\text{ M NaCl}$, $53\text{ mM MgCl}_2$) and $\text{Cu}^{2+}+\text{Zn}^{2+}$ competition using ICP-OES/ICP-MS or colorimetric assay.
3. **pH Regeneration Cycles:** Capture at pH $7.4$ and strip/reuse at pH $4.0\text{–}4.5$ across $\ge 3$ cycles.

---

## 7. Repository Structure & Reproducibility

```text
├── README.md                              # Project Wiki documentation & DBTL summary
├── LICENSE                                # MIT License
├── snippet.py                             # Path 1: HSAB metallopeptide library generator
├── candidates.fasta / candidates_summary.csv
├── scripts/
│   ├── design_dna_constructs.py           # Codon-diversified E. coli CDS generator & QC
│   └── path2_biophysical_model.py         # Path 2 Langmuir / pH / salinity model & SVG plots
├── constructs/
│   ├── CONSTRUCTS.md                      # Synthesis-ready cloning sheet
│   ├── dna_constructs.fasta
│   └── dna_constructs.csv
├── figures/                               # Mol* 3D visualizations & Path 2 SVG plots
├── results/path2_metrics.csv              # Quantitative Path 2 model outputs
├── SSC_CuPep_001_dfdd4/ ... 030_93186/    # ColabFold apo predictions
├── folds_2026_12_03_08_47/                # AF3 peptide + Cu2+/Mg2+ models (seed 42)
├── folds_2026_12_03_13_55/                # AF3 Lpp-OmpA (GGGGS)2 fusion + Zn2+/Mg2+ controls
├── folds_2026_12_03_14_32/                # AF3 Lpp-OmpA rigid AEAAAKEAAAKA fusion (1Cu/2Cu)
└── iGEM_2027_CuPep_Evaluation_Chat_Report.pdf
```

All scripts use pure Python 3 standard library (`>= 3.9`, zero external dependencies):
```bash
python3 snippet.py --count 30 --seed 42
python3 scripts/design_dna_constructs.py
python3 scripts/path2_biophysical_model.py
```
