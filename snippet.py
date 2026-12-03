#!/usr/bin/env python3
"""
iGEM 2027 - Path 1 (Week 2): Salt-Resistant Cu2+ Metallopeptide Generator
Generates 15-35 aa candidate sequences enriched in metal-coordinating motifs
(Cys, His, Asp, Glu), filters out aggregation/instability hazards, and exports
ranked FASTA + CSV files for 3D folding (Week 3) and biophysical modeling (Path 2).

License: MIT (OSI-approved for iGEM Best Software Tool)
Usage:   python peptide_generator.py --count 30 --seed 42
"""

import argparse
import csv
import random
import re
from typing import Dict, List, Tuple

# Kyte-Doolittle hydropathy index (positive = hydrophobic, negative = hydrophilic)
KYTE_DOOLITTLE: Dict[str, float] = {
    "A": 1.8,  "R": -4.5, "N": -3.5, "D": -3.5, "C": 2.5,
    "Q": -3.5, "E": -3.5, "G": -0.4, "H": -3.2, "I": 4.5,
    "L": 3.8,  "K": -3.9, "M": 1.9,  "F": 2.8,  "P": -1.6,
    "S": -0.8, "T": -0.7, "W": -0.9, "Y": -1.3, "V": 4.2,
}

# Motifs known to coordinate borderline/soft Cu2+ selectively over hard Na+/Mg2+
CU_MOTIFS: List[str] = ["HGGH", "HSGH", "HSSH", "CGHC", "CSGC", "CGGH", "HGSC", "HGDH"]

# Weighted amino acid pool for flexible, soluble linker/flanking regions
SPACER_POOL: str = "GGGSSSSTTTAAANNQQDDDEEEHH"

# Chemical instability & outer-membrane protease cleavage motifs to avoid
FORBIDDEN_MOTIFS: List[str] = [
    "NG", "DG",   # Asn/Asp deamidation & isomerization hotspots
    "DP",         # Acid-labile peptide bond
    "PP",         # Rigid diproline kinks that disrupt flexible loops
    "RR", "KR", "RK", "KK",  # Dibasic protease cleavage sites (e.g., OmpT)
]

HYDROPHOBIC_SET = set("ILVFMWY")


def calc_gravy(seq: str) -> float:
    """Return Grand Average of Hydropathy (GRAVY). Lower = more soluble."""
    return sum(KYTE_DOOLITTLE[aa] for aa in seq) / len(seq)


def calc_net_charge_ph7(seq: str) -> float:
    """Estimate net peptide charge at neutral assay pH (7.0)."""
    pos = seq.count("K") + seq.count("R") + 0.1 * seq.count("H")
    neg = seq.count("D") + seq.count("E")
    return round(pos - neg, 2)


def has_hydrophobic_patch(seq: str, window: int = 5, max_hydrophobic: int = 3) -> bool:
    """Reject local hydrophobic patches that trigger aggregation on Lpp-OmpA."""
    for i in range(len(seq) - window + 1):
        sub = seq[i : i + window]
        if sum(1 for aa in sub if aa in HYDROPHOBIC_SET) >= max_hydrophobic:
            return True
        if calc_gravy(sub) > 1.2:
            return True
    return False


def passes_filters(seq: str) -> Tuple[bool, str]:
    """Apply length, composition, solubility, and stability filters."""
    length = len(seq)
    if not (15 <= length <= 35):
        return False, "length_out_of_range"

    # 1. Reject 3+ identical consecutive residues (prevents clumping & IDT synthesis issues)
    if re.search(r"(.)\1{2,}", seq):
        return False, "homopolymer_run"

    # 2. Reject known instability or protease-cleavage motifs
    for motif in FORBIDDEN_MOTIFS:
        if motif in seq:
            return False, f"forbidden_motif_{motif}"

    # 3. Require meaningful metal-coordinating content (Cys + His + Asp + Glu)
    coord_frac = sum(seq.count(aa) for aa in "CHDE") / length
    if not (0.25 <= coord_frac <= 0.60):
        return False, "coord_fraction_out_of_range"

    # 4. Require at least 2 His or Cys for soft/borderline Cu2+ selectivity
    if (seq.count("H") + seq.count("C")) < 2:
        return False, "insufficient_his_cys"

    # 5. Cap Cysteine count (even count 0, 2, or 4) to prevent misfolded disulfide aggregates
    cys_count = seq.count("C")
    if cys_count > 4 or (cys_count % 2 != 0):
        return False, "unpaired_or_excess_cys"

    # 6. Solubility & anti-aggregation checks
    if calc_gravy(seq) > -0.4:
        return False, "too_hydrophobic"
    if has_hydrophobic_patch(seq):
        return False, "hydrophobic_patch"

    # 7. Keep net charge moderate to avoid non-specific electrostatic Na+/Mg2+ fouling
    net_charge = calc_net_charge_ph7(seq)
    if not (-4.0 <= net_charge <= 2.0):
        return False, "extreme_net_charge"

    return True, "pass"


def score_salt_selectivity(seq: str) -> float:
    """
    Heuristic HSAB pre-score (higher = better predicted Cu2+ vs Na+/Mg2+ selectivity).
    Path 2 will refine top candidates with 3D folding & docking/isotherm modeling.
    """
    # Count canonical chelation pocket patterns (HxxH, CxxC, CxxH, HxxC)
    pocket_hits = len(re.findall(r"(?=([HC].[A-Z][HC]))", seq))
    his_cys_ratio = (seq.count("H") + 1.2 * seq.count("C")) / len(seq)
    hard_acid_ratio = (seq.count("D") + seq.count("E")) / len(seq)
    gravy = calc_gravy(seq)

    # Reward Cu2+-preferring pockets & good solubility; penalize excess hard D/E
    solubility_bonus = max(0.0, 1.0 - abs(gravy - (-1.0)))
    score = (
        2.5 * pocket_hits
        + 10.0 * his_cys_ratio
        - 4.0 * max(0.0, hard_acid_ratio - 0.20)
        + 1.5 * solubility_bonus
    )
    return round(score, 3)


def build_candidate(rng: random.Random) -> str:
    """Assemble a 15-35 aa sequence by embedding 1-2 Cu2+ motifs into soluble spacers."""
    target_len = rng.randint(15, 35)
    n_motifs = rng.choice([1, 2]) if target_len >= 20 else 1
    motifs = [rng.choice(CU_MOTIFS) for _ in range(n_motifs)]
    motif_len = sum(len(m) for m in motifs)
    spacer_needed = target_len - motif_len

    # Split spacers before, between, and after motifs
    cuts = sorted(rng.randint(0, spacer_needed) for _ in range(n_motifs))
    parts: List[str] = []
    prev = 0
    for idx, cut in enumerate(cuts):
        seg_len = cut - prev
        parts.append("".join(rng.choices(SPACER_POOL, k=seg_len)))
        parts.append(motifs[idx])
        prev = cut
    parts.append("".join(rng.choices(SPACER_POOL, k=spacer_needed - prev)))
    return "".join(parts)


def generate_library(n_target: int, seed: int, max_attempts: int = 50000) -> List[Dict]:
    """Generate unique, filtered, ranked peptide candidates."""
    rng = random.Random(seed)
    seen = set()
    results: List[Dict] = []

    for _ in range(max_attempts):
        if len(results) >= n_target:
            break
        seq = build_candidate(rng)
        if seq in seen:
            continue
        ok, _ = passes_filters(seq)
        if not ok:
            continue
        seen.add(seq)
        results.append({
            "sequence": seq,
            "length": len(seq),
            "gravy": round(calc_gravy(seq), 3),
            "net_charge_ph7": calc_net_charge_ph7(seq),
            "cys_count": seq.count("C"),
            "his_count": seq.count("H"),
            "asp_glu_count": seq.count("D") + seq.count("E"),
            "hsab_score": score_salt_selectivity(seq),
        })

    # Rank highest HSAB selectivity score first and assign clean IDs
    results.sort(key=lambda r: r["hsab_score"], reverse=True)
    for idx, row in enumerate(results, start=1):
        row["id"] = f"SSC_CuPep_{idx:03d}"
    return results


def export_outputs(candidates: List[Dict], fasta_path: str, csv_path: str) -> None:
    """Write FASTA (for ESMFold/ColabFold) and CSV (for Path 2 Modeling)."""
    with open(fasta_path, "w", encoding="utf-8") as f_out:
        for c in candidates:
            f_out.write(
                f">{c['id']} | len={c['length']} | score={c['hsab_score']} | gravy={c['gravy']}\n"
                f"{c['sequence']}\n"
            )

    fieldnames = [
        "id", "sequence", "length", "hsab_score", "gravy",
        "net_charge_ph7", "cys_count", "his_count", "asp_glu_count",
    ]
    with open(csv_path, "w", newline="", encoding="utf-8") as c_out:
        writer = csv.DictWriter(c_out, fieldnames=fieldnames)
        writer.writeheader()
        writer.writerows(candidates)


def main() -> None:
    parser = argparse.ArgumentParser(description="Generate salt-resistant Cu2+ metallopeptides.")
    parser.add_argument("--count", type=int, default=30, help="Number of candidates to generate")
    parser.add_argument("--seed", type=int, default=42, help="Random seed for reproducibility")
    parser.add_argument("--fasta", default="candidates.fasta", help="Output FASTA file")
    parser.add_argument("--csv", default="candidates_summary.csv", help="Output CSV file")
    args = parser.parse_args()

    candidates = generate_library(n_target=args.count, seed=args.seed)
    export_outputs(candidates, args.fasta, args.csv)

    print(f"Generated {len(candidates)} filtered candidates -> {args.fasta}, {args.csv}")
    print("\nTop 5 Candidates:")
    for c in candidates[:5]:
        print(
            f"  {c['id']} | Score={c['hsab_score']:<6} | GRAVY={c['gravy']:<6} "
            f"| Charge={c['net_charge_ph7']:<5} | {c['sequence']}"
        )


if __name__ == "__main__":
    main()
