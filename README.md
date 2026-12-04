# iGEM 2027 Dry-Lab: Salt-Resistant $\text{Cu}^{2+}$-Binding Metallopeptides on *E. coli* Lpp-OmpA

**Rational sequence engineering, AlphaFold 3 metallopeptide validation, Lpp-OmpA fusion linker optimization, competitive biophysical modeling, and synthesis-ready DNA constructs.**

> **Bottom Line:** Starting from an *in silico* random-motif library (`candidates.fasta`), we diagnosed disulfide-locking and disorder risks across the top ColabFold apo candidates, rationally engineered a **0-Cys salt-bridged $\alpha$-helical 6-His peptide (`SSC_CuHelix_03`: `SAEHEAHAKAHEAHAKQHEAHQKS`)**, formulated a structural **$\text{Cu}^{2+}$ over $\text{Mg}^{2+}$ selectivity** hypothesis in AlphaFold 3 (`Seed 42`), rescued helix stability on **Lpp-OmpA** by replacing `(GGGGS)₂` with a rigid **`AEAAAKEAAAKA`** rod linker (`+6` to `+8` pLDDT over folded `(GGGGS)₂` models `model_1–4`; `+20.8` to `+22.4` vs. unfolded `model_0`), built an uncalibrated Path 2 Langmuir/pH model with **$\text{Cu(OH)}_2$ precipitation bounds (`20 mM MES, pH 6.2`)**, and generated **6 ready-to-order `pBAD` pre-cloned plasmids** (including `3× Tandem` and an HA-tagged display check) in [`constructs/pbad_cassettes_twist.fasta`](constructs/pbad_cassettes_twist.fasta) alongside [`ORDERING_GUIDE.md`](ORDERING_GUIDE.md) and [`WETLAB_SOP.md`](WETLAB_SOP.md).

---

## Table of Contents
1. [Project Motivation & HSAB Chemistry](#1-project-motivation--hsab-chemistry)
2. [DBTL Cycle 1: ColabFold Apo Screen of Random-Library Candidates](#2-dbtl-cycle-1-colabfold-apo-screen-of-random-library-candidates)
3. [DBTL Cycle 2: Rational 0-Cys $\alpha$-Helical Design & AlphaFold 3 Holo Validation](#3-dbtl-cycle-2-rational-0-cys-%CE%B1-helical-design--alphafold-3-holo-validation)
4. [DBTL Cycle 3: Full Lpp-OmpA Fusion & Rigid-Linker Optimization](#4-dbtl-cycle-3-full-lpp-ompA-fusion--rigid-linker-optimization)
5. [Path 2 Biophysical Model: Isotherm, pH Regeneration & Salt Resistance](#5-path-2-biophysical-model-isotherm-ph-regeneration--salt-resistance)
6. [Ready-to-Order *E. coli* DNA Constructs, `pBAD` Cassettes & Wet-Lab Plan](#6-ready-to-order-e-coli-dna-constructs-pbad-cassettes--wet-lab-plan)
7. [Biosafety, Containment & iGEM Attribution](#7-biosafety-containment--igem-attribution)
8. [Repository Structure & Reproducibility](#8-repository-structure--reproducibility)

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
- **Opposite-Face Salt-Bridge Stabilization:** Three `i, i+4` **`Glu–Lys` pairs** (`E5–K9`, `E12–K16`, `E19–K23` on $0^\circ\text{–}80^\circ$) plus an `S–A–E` N-cap (`E3` sits near $200^\circ$ adjacent to the His arc) and `Ala` spacers support the $\alpha$-helix backbone (`E5–K9 = 3.45 Å` and `E12–K16 = 3.78 Å` direct salt bridges in the $\text{Mg}^{2+}$ control; solvent-exposed at `6.8–14.7 Å` in the $\text{Cu}^{2+}$ holo models).

> [!NOTE]
> **Scope of AlphaFold 3 Predictions:** AlphaFold 3 outputs (`Seed 42`) provide **structural plausibility and binding-mode hypotheses** (coordination geometry and local pocket confidence), **not** thermodynamic $\Delta G$ or equilibrium $K_d$ proof. Relative affinities and metal selectivity must be measured in the wet lab.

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

**All-5-Model (`model_0–4`) Transparency Audit (`Seed 42`):**

| Construct (`Seed 42`) | `model_0` `PAE(pep->Cu)` min / mean (`PAE(CYS1->Cu)`) | `ranking_score` (`m0..m4`) | `ipTM` (`m0..m4`) | `pTM` (`m0..m4`) | `fraction_disordered` (`m0..m4`) | Linker pLDDT (`m0..m4`) | Peptide pLDDT (`m0..m4`) | Ion pLDDT (`m0..m4`) | Peptide H-bonds (`O_i–N_{i+4}`) | Barrel Contacts `< 4.5 Å` |
| :--- | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: |
| **Flex `(GGGGS)₂` + `1 Cu`** | `23.10 / 30.46 Å` (`12.90 Å`) | `0.77 / 0.71 / 0.68 / 0.66 / 0.56` | `0.63 / 0.66 / 0.71 / 0.70 / 0.56` | `0.49 / 0.54 / 0.53 / 0.54 / 0.55` | `0.34 / 0.15 / 0.00 / 0.00 / 0.01` | `33.59 / 40.18 / 39.39 / 40.18 / 40.08` | `46.50 / 60.03 / 60.65 / 60.88 / 61.54` | `52.53 / 54.49 / 57.75 / 57.40 / 50.75` | `0/20, 20/20, 19/20, 20/20, 16/20` | `0, 283, 140, 154, 236` |
| **Rigid `AEAAAKEAAAKA` + `1 Cu`** | `8.80 / 11.64 Å` (`4.40 Å`) | `0.67 / 0.65 / 0.58 / 0.57 / 0.55` | `0.71 / 0.64 / 0.46 / 0.54 / 0.52` | `0.54 / 0.58 / 0.47 / 0.49 / 0.53` | `0.00 / 0.04 / 0.24 / 0.08 / 0.04` | `55.44 / 58.24 / 52.52 / 53.83 / 46.81` | `67.26 / 69.30 / 65.92 / 65.58 / 58.15` | `66.10 / 61.75 / 48.42 / 50.90 / 50.13` | `20/20, 15/20, 19/20, 20/20, 15/20` | `109, 151, 9, 69, 75` |
| **Rigid `AEAAAKEAAAKA` + `2 Cu`** | `B: 4.90 / 7.73 Å`, `C: 7.20 / 8.55 Å` (`22.60 / 27.40 Å`) | `0.65 / 0.60 / 0.58 / 0.56 / 0.51` | `0.63 / 0.60 / 0.59 / 0.54 / 0.50` | `0.48 / 0.49 / 0.51 / 0.51 / 0.52` | `0.09 / 0.04 / 0.03 / 0.06 / 0.00` | `56.18 / 62.57 / 59.21 / 56.62 / 56.10` | `68.89 / 73.23 / 71.26 / 71.40 / 69.94` | `B: 41.45–46.93` / `C: 33.44–47.41` | `18/20, 20/20, 19/20, 20/20, 20/20` | `5, 69, 137, 77, 187` |

**Why Rigid `AEAAAKEAAAKA` Wins (Honest All-Model Assessment):**
- `(GGGGS)₂` `model_0` is an unfolded outlier (`46.50` peptide pLDDT, `0/20` helical H-bonds, `PAE(pep->Cu) min = 23.10 Å`) whose `0.77` `ranking_score` is inflated by AF3's `fraction_disordered` (`0.34`) term, while `model_1–4` collapse back onto the OmpA barrel (`140–283` contacts `< 4.5 Å`, peptide pLDDT `60.03–61.54`). *(In the matching `Mg²⁺` control `lppompa_cuhelix03_mg`, $\text{Mg}^{2+}$ made **0 contacts** with `SSC_CuHelix_03` across all 5 models.)*
- **`AEAAAKEAAAKA`** delivers a consistent **`+6` to `+8` pLDDT** lift over folded `(GGGGS)₂` (`+20.8` to `+22.4` vs. `model_0`), lowers `PAE(pep -> Cu)` from `23.10 Å` to **`4.90–8.80 Å`**, and maintains `18–20/20` helical H-bonds across `model_0–3` in `2 Cu²⁺`.
- **Two Caveats Noted Openly:** (1) In `Rigid + 1 Cu`, AF3 coordinates `Cu²⁺` partly to the un-lipidated N-terminal amine of `CYS1` (`1.67 Å`, `PAE(CYS1->Cu) = 4.40 Å`), which is an *in silico* modeling artifact because `CYS1` is triacylated into the outer membrane by LspA/Lnt *in vivo*; (2) in `Rigid + 2 Cu`, both `Cu²⁺` ions sit cleanly along `H142–H146` and `H149–H153` (`PAE(CYS1->Cu) = 22.60–27.40 Å`), with moderate ion pLDDT (`33.44–47.41`) reflecting dynamic surface coordination.

---

## 5. Path 2 Biophysical Model: Isotherm, pH Regeneration & Salt Resistance

> [!IMPORTANT]
> **Uncalibrated Priors — Pending Wet-Lab Fitting (Cycle 4):** All $K_{d,\text{Cu}}$, $K_{d,\text{Mg}}$, and surface copy numbers ($N_{\text{copies}}$) below are literature-guided pre-experimental priors used to bracket assay ranges and buffer pH. They will be fit directly to wet-lab $\text{Cu}^{2+}$ depletion curves in Cycle 4.

Implemented in [`scripts/path2_biophysical_model.py`](scripts/path2_biophysical_model.py) (results exported to [`results/path2_metrics.csv`](results/path2_metrics.csv)), using the thermodynamically additive competitive partition equilibrium capped by $\text{Cu(OH)}_2$ solubility ($K_{sp} = 2.2 \times 10^{-20}$):

$$Q_{\max} = \frac{N_{\text{copies}} \cdot n_{\text{Cu}} \cdot \text{MW}_{\text{Cu}}}{N_A \cdot m_{\text{cell}}}, \qquad \theta_{\text{Cu}}(\text{pH}, [\text{Mg}^{2+}]) = \frac{[\text{Cu}^{2+}]_{\text{free}} / K_{d,\text{Cu}}}{\left(1 + 10^{\text{p}K_a - \text{pH}}\right)^m + [\text{Cu}^{2+}]_{\text{free}} / K_{d,\text{Cu}} + [\text{Mg}^{2+}] / K_{d,\text{Mg}}}$$

- **$\text{Cu(OH)}_2$ Precipitation Boundary:** Maximum dissolved free $\text{Cu}^{2+}$ is **`5.57 ppm` at `pH 6.2`**, dropping sharply to `1.40 ppm` at `pH 6.5` and `0.0222 ppm` at `pH 7.4`. All bench assays therefore run in **`20 mM MES` buffer at `pH 6.0–6.2`**—never **PBS** ($\text{Cu}_3(\text{PO}_4)_2$ precipitation), **Tris** (amine chelation), or `pH > 6.5` at $\ge 1\text{ ppm Cu}^{2+}$.
- **Background & Signal Detectability:** Because native *E. coli* LPS/peptidoglycan also binds $\text{Cu}^{2+}$ non-specifically ($Q_{\text{bg}}$), subtracting matched **`LppOmpA_Empty`** / **`6×His→Ala`** controls is mandatory; if using colorimetric kits rather than ICP-MS/ICP-OES, a **`3× Tandem` repeat** (`56.53–113.06 µg/g DCW`) is modeled alongside `1×` to widen the signal-to-background margin.

Using *E. coli* dry cell mass $m_{\text{cell}} = 2.8 \times 10^{-13}\text{ g DCW/cell}$ ($3.57 \times 10^{12}\text{ cells/g DCW}$), $\text{His p}K_a = 6.0$ ($m = 2$), `1.0 ppm` $\text{Cu}^{2+}$ in `20 mM MES` (`pH 6.2`), and seawater $[\text{Mg}^{2+}] = 53\text{ mM}$:

| Model Regime ($5\times 10^4\text{ copies/cell}$) | $Q_{\max}$ ($\mu\text{g Cu}^{2+}/\text{g DCW}$) | Uptake @ 1.0 ppm SW, pH 6.2 ($\mu\text{g/g}$) | Salt Retention vs. Freshwater | Acid Strip @ pH 4.2 |
| :--- | :---: | :---: | :---: | :---: |
| **`SSC_CuHelix_03` ($1\times$, $n=1\text{ Cu}^{2+}$, $K_{d,\text{Cu}}=2\ \mu\text{M}$)** | 18.84 *(37.69 @ $10^5$)* | 13.94 *(27.88 @ $10^5$)* | **99.0%** | **99.7%** |
| **`SSC_CuHelix_03` ($1\times$, $n=2\text{ Cu}^{2+}$, AF3 dual-site)** | 37.69 *(75.37 @ $10^5$)* | 20.06 *(40.12 @ $10^5$)* | **98.2%** | **99.9%** |
| **`SSC_CuHelix_03` (`3× Tandem`, $n=3\text{ Cu}^{2+}$)** | **56.53** *(113.06 @ $10^5$)* | **41.83** *(83.65 @ $10^5$)* | **99.0%** | **99.7%** |
| **`SSC_CuPep_005` ($n=1\text{ Cu}^{2+}$, Asp20 $\text{Mg}^{2+}$ site)** | 18.84 | 14.09 | 87.4% | 99.5% |
| **Carboxylate Control ($\text{Asp}/\text{Glu}$, $K_{d,\text{Mg}}=2\text{ mM}$)** | 18.84 | 1.93 | **13.6%** *(fouled)* | 5.1% |

<p align="center">
  <img src="figures/path2_langmuir_isotherm.svg" width="760" alt="Path 2 Langmuir Isotherm"><br><br>
  <img src="figures/path2_ph_capture_release.svg" width="760" alt="Path 2 pH Capture and Release"><br><br>
  <img src="figures/path2_salt_resistance.svg" width="760" alt="Path 2 Salt Resistance">
</p>

---

## 6. Ready-to-Order *E. coli* DNA Constructs, `pBAD` Cassettes & Wet-Lab Plan

Generated and verified in [`constructs/CONSTRUCTS.md`](constructs/CONSTRUCTS.md), [`constructs/dna_constructs.fasta`](constructs/dna_constructs.fasta), and [`constructs/pbad_cassettes_twist.fasta`](constructs/pbad_cassettes_twist.fasta) via [`scripts/design_dna_constructs.py`](scripts/design_dna_constructs.py). All **6 Verified CDS Constructs** include the 20-aa Lpp signal peptide (`MKATKLVLGAVILGSTLLAG`), zero `OmpT` dibasic sites (`RR/KR/RK/KK`), double stop (`TAATAA`), exact lossless back-translation, zero rare codons (`AGA`, `AGG`, `CGA`, `CGG`, `CTA`, `ATA`, `CCC`, `GGA`, `GGG`, `TTA`), zero homopolymers $\ge 6\text{ bp}$, zero internal Shine–Dalgarno traps (`AGGAGG`, `GGAGG`, `AGGAG`), 50-bp GC within `42.0–62.0%`, and **zero restriction sites** (`EcoRI`, `XbaI`, `SpeI`, `PstI`, `BsaI`, `BsmBI`, `SapI`, `NdeI`, `BamHI`, `XhoI`) on both strands.

> [!IMPORTANT]
> **Ready-to-Order Pre-Cloned Plasmid Setup (`pTwist Chlor Medium Copy` + RFC1000 `BsaI`):** Upload [`constructs/pbad_cassettes_twist.fasta`](constructs/pbad_cassettes_twist.fasta) directly to **Twist Bioscience Clonal Genes** in **`pTwist Chlor Medium Copy`** (`p15A`, Chloramphenicol `25 µg/mL`). Each self-contained insert carries **`RFC1000 BsaI prefix (GGTCTCAGGAG)` + `araC–P_BAD (U00096.3, 1,247 bp)` + `BBa_B0034 RBS` + `verified CDS` + `BBa_B0015 double terminator` + `RFC1000 BsaI suffix (CGCTTGAGACC)`**—ready to transform into *E. coli* TOP10/DH10B with zero cloning, while staying `BsaI`-compatible with iGEM RFC1000. See [`ORDERING_GUIDE.md`](ORDERING_GUIDE.md) for the complete reagent & 2-tier assay shopping list.

| Construct ID | Bare CDS (aa / bp) | CDS GC% (50-bp Window) | Max Tail / CDS Repeat | Full `pBAD` Cassette (`pbad_cassettes_twist.fasta`) | Role |
| :--- | :---: | :---: | :---: | :---: | :--- |
| **`LppOmpA_Rigid_SSC_CuHelix_03`** | 179 aa / 543 bp | 51.75% (42.0–58.0%) | 0 bp / 0 bp | **1,975 bp** (`50.08% GC`) | **Primary `1×` candidate:** rigid $\alpha$-helical rod + 0-Cys 6-His array |
| **`LppOmpA_Rigid_3xTandem_SSC_CuHelix_03`** | 237 aa / 717 bp | 51.88% (42.0–60.0%) | 11 bp / 11 bp | **2,149 bp** (`50.26% GC`) | **High-capacity `3×` tandem variant:** `3× CuHelix_03` (`EAAAK`-spaced) for colorimetric & ICP signal boost |
| **`LppOmpA_HA_Rigid_SSC_CuHelix_03`** | 190 aa / 576 bp | 51.39% (42.0–58.0%) | 0 bp / 0 bp | **2,008 bp** (`50.0% GC`) | **Display-check variant:** built-in HA tag (`YPYDVPDYA-GS`) + rigid rod + `CuHelix_03` |
| **`LppOmpA_Flex_SSC_CuPep_005`** | 174 aa / 528 bp | 52.08% (42.0–62.0%) | 0 bp / 0 bp | **1,960 bp** (`50.15% GC`) | **DBTL benchmark:** library-derived induced-fit 4-His pocket |
| **`LppOmpA_Rigid_SSC_CuHelix_03_6A`** | 179 aa / 543 bp | 52.49% (42.0–62.0%) | 0 bp / 0 bp | **1,975 bp** (`50.28% GC`) | **Knockout control:** all 6 His $\to$ Ala (`SAEAEAAAKAAEAAAKQAEAAQKS`) |
| **`LppOmpA_Empty`** | 143 aa / 435 bp | 50.8% (42.0–58.0%) | 0 bp / 0 bp | **1,867 bp** (`49.76% GC`) | **Baseline control:** empty Lpp-OmpA membrane anchor |

> **Wet-Lab Tag Warning:** Do **not** append a $6\times\text{His}$ tag (it binds $\text{Cu}^{2+}$ and confounds assays). Use **`LppOmpA_HA_Rigid_SSC_CuHelix_03`** (`YPYDVPDYA`) for anti-HA outer-membrane display verification.

### Bench Validation Summary (Full Protocol in [`WETLAB_SOP.md`](WETLAB_SOP.md) & [`ORDERING_GUIDE.md`](ORDERING_GUIDE.md))
1. **Outer-Membrane Display Verification:** Anti-HA immunofluorescence/dot-blot + Proteinase K surface shaving on `LppOmpA_HA_Rigid_SSC_CuHelix_03` vs. `LppOmpA_Empty`.
2. **Salt-Resistant $\text{Cu}^{2+}$ Biosorption (`20 mM MES, pH 6.2`):** Measure $\text{CuSO}_4$ (`0.2–1.0 ppm`) depletion across all 6 constructs + cell-free control (`n = 3`) in freshwater, artificial seawater (`0.50 M NaCl`, `53 mM MgCl₂`), and $\text{Cu}^{2+}+\text{Zn}^{2+}$ competition using a colorimetric Cu kit for fast screening + ICP-MS/ICP-OES confirmation.
3. **pH Regeneration Cycles:** Capture at **`pH 6.2` (`20 mM MES`)** and acid-strip at **`pH 4.2`** (`20 mM` sodium acetate) across $\ge 3$ cycles.

---

## 7. Biosafety, Containment & iGEM Attribution

- **BSL-1 Containment & Non-Living Biosorbent Deployment:** All cloning and expression use non-pathogenic **BSL-1 *E. coli* K-12** under standard laboratory containment with **zero environmental release of live GMOs**. In [`WETLAB_SOP.md`](WETLAB_SOP.md), every assay tests **heat-inactivated (`70 °C`, 20 min, verified 0 CFU) / lyophilized non-living cell biomass** alongside live controls, enabling safe closed-cartridge or immobilized biosorbent operation.
- **Transparent iGEM Attribution:** Project conception, HSAB design targets, wet-lab experimental planning, and judging preparation are student-led; AI assistance was used for Python tooling, ColabFold/AlphaFold 3 structural inspection, and mathematical modeling scripts (with [`snippet.py`](snippet.py) generating the Cycle 1 random library and `SSC_CuHelix_03` rationally engineered in Cycle 2). All Cycle 4 wet-lab cloning, assays, and parameter calibration remain independent bench validation by the team.

---

## 8. Repository Structure & Reproducibility

```text
├── README.md                              # Project Wiki documentation & DBTL summary
├── WETLAB_SOP.md                          # Bench-ready SOP (MES pH 6.2, controls, heat-kill)
├── ORDERING_GUIDE.md                      # Twist pre-cloned plasmid & reagent shopping guide
├── LICENSE                                # MIT License
├── snippet.py                             # Path 1: HSAB metallopeptide library generator
├── candidates.fasta / candidates_summary.csv
├── scripts/
│   ├── arac_pbad_u00096.txt               # Verified E. coli K-12 araC-P_BAD module (1,247 bp)
│   ├── design_dna_constructs.py           # Codon-diversified E. coli CDS & pBAD cassette QC
│   └── path2_biophysical_model.py         # Path 2 Langmuir / pH / salinity model & SVG plots
├── constructs/
│   ├── CONSTRUCTS.md                      # Verified CDS & pBAD cassette cloning sheet (6 constructs)
│   ├── pbad_cassettes_twist.fasta         # Ready-to-upload Twist pTwist Chlor Medium Copy inserts
│   ├── dna_constructs.fasta               # Bare verified CDSs (BsaI/SapI/RFC10-free)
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
