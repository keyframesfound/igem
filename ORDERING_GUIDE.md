# iGEM 2027 Pre-Cloned DNA & Wet-Lab Shopping Guide

> **Locked Setup:** Tunable **`pBAD` arabinose-inducible** expression + **pre-cloned plasmids** (Twist Bioscience `pTwist Chlor Medium Copy`, with RFC1000 `BsaI` compatibility) + **`3× Tandem`** high-capacity construct + **2-tier $\text{Cu}^{2+}$ quantification** (in-house colorimetric screening + ICP-OES/ICP-MS confirmation).

---

## 1. Pre-Cloned Plasmid Order (Twist Bioscience vs. GenScript)

### Option A (Fastest — Recommended): Twist Bioscience **Clonal Genes**
- **Vector:** **`pTwist Chlor Medium Copy`** (`p15A` medium-copy origin, Chloramphenicol resistance `25 µg/mL`).
- **What to Upload:** Upload all 6 sequences directly from [`constructs/pbad_cassettes_twist.fasta`](constructs/pbad_cassettes_twist.fasta).
- **What Is Inside Each Insert:** `RFC1000 BsaI prefix (GGTCTCAGGAG)` + `E. coli araC–P_BAD (U00096.3, 1,247 bp)` + `BBa_B0034 RBS` + `verified CDS` + `BBa_B0015 double terminator` + `RFC1000 BsaI suffix (CGCTTGAGACC)`.
- **Why This Saves Weeks:** They arrive **sequence-verified inside a replicating plasmid** — transform straight into *E. coli* with **zero PCR, zero Gibson, and zero Golden Gate cloning** required, while still remaining `BsaI`-compatible for iGEM RFC1000 part submission.

### Option B (Alternative): GenScript **Gene Synthesis + Custom Cloning**
- **Vector:** **`pBAD33`** (`p15A`, Chloramphenicol `25 µg/mL`, already carries `araC–P_BAD` on the backbone).
- **What to Upload:** Use the 6 bare CDS sequences in [`constructs/dna_constructs.fasta`](constructs/dna_constructs.fasta) with `AAAGAGGAGAAATACTAG` (`BBa_B0034` + spacer) prepended before `ATG`.
- **CRITICAL:** Never order `pBAD/His` or any backbone carrying a `6×His` tag (it binds $\text{Cu}^{2+}$ and ruins assays).

### All 6 Plasmids to Order

| # | Construct ID | Bare CDS | Full Twist `pBAD` Insert | Priority | Purpose in Assay |
| :---: | :--- | :---: | :---: | :---: | :--- |
| **1** | `LppOmpA_Rigid_SSC_CuHelix_03` | 543 bp | **1,975 bp** (`50.08% GC`) | **Core (MVP)** | Primary `1×` rigid $\alpha$-helical 6-His candidate |
| **2** | `LppOmpA_Rigid_3xTandem_SSC_CuHelix_03` | 717 bp | **2,149 bp** (`50.26% GC`) | **Core (Recommended)** | `3×` tandem `CuHelix_03` for `3×` stronger signal in colorimetric & ICP assays |
| **3** | `LppOmpA_HA_Rigid_SSC_CuHelix_03` | 576 bp | **2,008 bp** (`50.0% GC`) | **High (Display QC)** | Built-in `YPYDVPDYA` HA tag for anti-HA outer-membrane verification |
| **4** | `LppOmpA_Rigid_SSC_CuHelix_03_6A` | 543 bp | **1,975 bp** (`50.28% GC`) | **Core (MVP Control)** | `6×His→Ala` knockout control (proves binding is His-specific) |
| **5** | `LppOmpA_Empty` | 435 bp | **1,867 bp** (`49.76% GC`) | **Core (MVP Control)** | Empty `Lpp-OmpA` anchor (measures native *E. coli* background $Q_{\text{bg}}$) |
| **6** | `LppOmpA_Flex_SSC_CuPep_005` | 528 bp | **1,960 bp** (`50.15% GC`) | **DBTL Benchmark** | Cycle 1 induced-fit peptide (proves Cycle 2/3 rational design wins) |

*(If staging your budget, `#1, #2, #4, #5` form the minimum viable assay panel; adding `#3` proves surface display and `#6` completes the DBTL comparison.)*

---

## 2. BSL-1 Host Strain & Expression Reagents
- **Competent *E. coli* Strain:** **TOP10** or **DH10B** (`Δ(ara-leu)7697` — does not metabolize L-arabinose, giving clean dose-dependent `pBAD` induction; standard DH5α also works). **Avoid BL21(DE3) with T7.**
- **Antibiotic:** **Chloramphenicol** (`25 µg/mL` working concentration in LB broth & LB agar; prepare `25 mg/mL` stock in ethanol, store at `-20 °C`).
- **Inducer:** **L-(+)-Arabinose** (`20% w/v` sterile-filtered stock in water; test `0.02%` and `0.1%` final concentration at `25–30 °C`).
- **Growth Media:** Standard **LB broth** and **LB agar** plates.

---

## 3. Assay Buffers, Metals & Regeneration Chemicals (Read Carefully!)
- **Buffer:** **MES** (2-(N-morpholino)ethanesulfonic acid, free acid or monohydrate) + NaOH to make **`20 mM MES, pH 6.2`**.
  - **DO NOT buy or use PBS or Tris** for $\text{Cu}^{2+}$ binding assays!
- **Metal Salts:**
  - **$\text{CuSO}_4\cdot 5\text{H}_2\text{O}$** (prepare `1,000 ppm` or `10 mM` stock in deionized water, dilute into `20 mM MES, pH 6.2` to `0.2–1.0 ppm`).
  - **$\text{ZnSO}_4\cdot 7\text{H}_2\text{O}$** (for $\text{Cu}^{2+}/\text{Zn}^{2+}$ selectivity competition).
- **Artificial Seawater Salts:** **NaCl** (`0.50 M`) and **$\text{MgCl}_2\cdot 6\text{H}_2\text{O}$** (`53 mM`).
- **Acid-Strip Regeneration:** **Sodium acetate** (`20 mM, pH 4.2`) + optional **$\text{Na}_2\text{EDTA}$** (`10 mM`) positive strip control.

---

## 4. Outer-Membrane Display Verification Reagents (For Construct #3)
- **Primary Antibody:** Anti-HA tag antibody (**Alexa Fluor 488** conjugate for whole-cell fluorescence/microscopy/flow cytometry, **or** **anti-HA-HRP** + TMB/ECL substrate for whole-cell dot blot / Western blot).
- **Surface Shaving Control:** **Proteinase K** (`100 µg/mL` working) + **PMSF** (protease inhibitor to quench Proteinase K before lysis/blotting).

---

## 5. 2-Tier $\text{Cu}^{2+}$ Quantification Setup
1. **Tier 1 — In-House Colorimetric Screening (Fast Iteration):**
   - Order a **low-range copper assay kit (`0.05–5.0 ppm`)** based on **Bathocuproine (BCS)**, **Bicinchoninate (BCA-Cu)**, or **Zincon** (compatible with a 96-well plate reader, spectrophotometer, or portable colorimeter such as Hanna `HI702` / Hach copper reagents).
   - Pair primarily with **`LppOmpA_Rigid_3xTandem_SSC_CuHelix_03`** (`#2`) at `OD600 = 10–20` for clean absorbance separation above background.
2. **Tier 2 — External ICP-OES / ICP-MS Confirmation (Gold-Medal Data):**
   - Spin down cells (`10,000 × g`, 5 min), filter supernatant through a **`0.22 µm` syringe filter**, acidify with **trace-metal-grade `2% HNO₃`**, and submit `n = 3` replicates (plus cell-free `MES + CuSO₄` control) to a university analytical core or commercial water-testing lab for ppb-level **ICP-OES or ICP-MS**.

---

## 6. Quick Pre-Order Sanity Checklist
- [ ] All 6 sequences from [`constructs/pbad_cassettes_twist.fasta`](constructs/pbad_cassettes_twist.fasta) pass Twist's online synthesis complexity checker in **`pTwist Chlor Medium Copy`**.
- [ ] Stocked **`25 µg/mL` Chloramphenicol** (matching `pTwist Chlor Medium Copy` / `pBAD33` resistance).
- [ ] Confirmed **BSL-1 *E. coli* K-12** approval with teacher/PI and heat-kill verification (`70 °C`, 20 min, 0 CFU) per [`WETLAB_SOP.md`](WETLAB_SOP.md).
