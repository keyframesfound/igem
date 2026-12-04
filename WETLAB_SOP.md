# iGEM 2027 Wet-Lab Validation SOP: Salt-Resistant $\text{Cu}^{2+}$ Biosorption

> **Safety Level:** BSL-1 *E. coli* K-12 (e.g., DH5α / MG1655 / BL21; **never release live GMO cells** into environmental water—test heat-killed/lyophilized biomass alongside live controls).

---

## 1. Strains & Matched Control Panel (6 Pre-Cloned `pBAD` Plasmids)
Order all 6 self-contained `pBAD` cassettes from [`constructs/pbad_cassettes_twist.fasta`](constructs/pbad_cassettes_twist.fasta) as **Twist Clonal Genes** in **`pTwist Chlor Medium Copy`** (`p15A` origin, **Chloramphenicol `25 µg/mL`**; see [`ORDERING_GUIDE.md`](ORDERING_GUIDE.md)), and transform into **BSL-1 *E. coli* TOP10 or DH10B** (`Δ(ara-leu)` for clean arabinose titration; avoid strong T7):
1. `LppOmpA_Rigid_SSC_CuHelix_03` — **Primary `1×` candidate** (`1,975 bp` cassette)
2. `LppOmpA_Rigid_3xTandem_SSC_CuHelix_03` — **High-capacity `3×` tandem candidate** (`2,149 bp` cassette; best signal for colorimetric kits)
3. `LppOmpA_HA_Rigid_SSC_CuHelix_03` — **HA-tagged display check** (`2,008 bp` cassette; no `6×His` tag!)
4. `LppOmpA_Flex_SSC_CuPep_005` — **Library DBTL benchmark** (`1,960 bp` cassette)
5. `LppOmpA_Rigid_SSC_CuHelix_03_6A` — **`6×His→Ala` knockout control** (`1,975 bp` cassette)
6. `LppOmpA_Empty` — **Empty anchor background control** (`1,867 bp` cassette)

---

## 2. Gentle Expression & Heat-Killed Biosorbent Prep
1. Inoculate 50 mL LB + **`25 µg/mL` Chloramphenicol** from sequence-verified colonies; grow at 37 °C to $\text{OD}_{600} \approx 0.4$.
2. Shift to **25–30 °C** and induce gently (`0.02%–0.1% L-arabinose` for `pBAD`, 4 h) to maximize outer-membrane folding without lysis.
3. Wash cells $2\times$ in **`20 mM MES` buffer (`pH 6.2`)** and resuspend to normalized **`OD600 = 10–20`** ($\approx 3.5\text{–}7.0\text{ g DCW/L}$).
4. *(Biosafety branch)* Split an aliquot and **heat-inactivate at 70 °C for 20 min** (confirm zero CFU on LB agar).

---

## 3. Outer-Membrane Display Verification
- **Anti-HA Whole-Cell Immunofluorescence / Dot Blot:** Probe intact `LppOmpA_HA_Rigid_SSC_CuHelix_03` vs. `LppOmpA_Empty` cells with anti-HA antibody.
- **Proteinase K Shaving Control:** Incubate intact cells with `100 µg/mL` Proteinase K (30 min, 37 °C), quench with PMSF, and verify loss of the surface HA signal while an intracellular control remains intact.

---

## 4. Critical Buffer & Precipitation Rules (READ BEFORE MAKING SOLUTIONS!)
> [!CAUTION]
> - **DO NOT use PBS** ($\text{Cu}_3(\text{PO}_4)_2$ precipitates immediately).
> - **DO NOT use Tris** (Tris amines chelate $\text{Cu}^{2+}$ and mask peptide binding).
> - **DO NOT assay $\ge 1\text{ ppm Cu}^{2+}$ above pH 6.5** ($\text{Cu(OH)}_2$ $K_{sp} \approx 2.2\times 10^{-20}$ caps dissolved $\text{Cu}^{2+}$ at `1.40 ppm` at pH 6.5 and `0.022 ppm` at pH 7.4—precipitates spin down with cells and cause 100% false positives!).

- **Required Buffer:** **`20 mM MES` (`pH 6.0–6.2`)** (dissolved $\text{Cu}^{2+}$ limit `~5.57 ppm` at pH 6.2).
- **Mandatory Control:** Always include a **cell-free buffer + $\text{CuSO}_4$ tube** spun in parallel at the exact same speed/time to confirm `0%` background precipitation.

---

## 5. $\text{Cu}^{2+}$ Capture, Salt-Resistance & Regeneration Assays ($n = 3$ replicates)
1. **Freshwater vs. Seawater Isotherm (`pH 6.2`):**
   - Incubate cells (`OD600 = 10–20`, 30 min, 25 °C, gentle rotation) with **`0.2, 0.5, 1.0 ppm CuSO4`** (`3.1–15.7 µM`) in:
     - **Freshwater:** `20 mM MES, pH 6.2`
     - **Artificial Seawater:** `20 mM MES, pH 6.2 + 0.50 M NaCl + 53 mM MgCl2`
   - Pellet cells (`10,000 × g`, 5 min) and quantify remaining supernatant $\text{Cu}^{2+}$ by **ICP-MS / ICP-OES** (preferred for ppb–1 ppm resolution) or high-sensitivity colorimetric assay (BCA-Cu / Zincon).
   - Subtract `LppOmpA_Empty` / `6×Ala` background from `SSC_CuHelix_03` to isolate peptide-specific uptake ($\Delta Q$).
2. **Competing Heavy-Metal Test (`Zn²⁺`):**
   - Repeat at `0.5 ppm Cu²⁺` + equimolar or `5×` `ZnSO4` in `20 mM MES, pH 6.2` to measure empirical $\text{Cu}^{2+}/\text{Zn}^{2+}$ selectivity.
3. **pH Acid-Strip Regeneration (3 Cycles):**
   - Wash Cu-loaded pellet with **`20 mM sodium acetate, pH 4.2`** (or `10 mM EDTA` comparison), quantify released $\text{Cu}^{2+}$ in the eluate, re-equilibrate in `20 mM MES, pH 6.2`, and repeat for 3 cycles.

---

## 6. Data Handoff Back to Dry Lab (Closing Cycle 4)
Record for every sample (`n = 3`, mean ± SD): `OD600`, `g DCW/L`, `[Cu]_initial (ppm)`, `[Cu]_supernatant (ppm)`, `[Cu]_cell_free_ctrl (ppm)`, and `pH_final`. Plug these directly into `scripts/path2_biophysical_model.py` to fit empirical $K_{d,\text{Cu}}$, $Q_{\max}$, and cell-wall background $Q_{\text{bg}}$.
