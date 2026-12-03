#!/usr/bin/env python3
"""
iGEM 2027 - Codon-Diversified E. coli DNA Construct Generator
Generates synthesis-ready, restriction-site-free, repeat-minimized DNA coding
sequences for Lpp-OmpA surface-displayed Cu2+-binding metallopeptides and
matched negative controls.

License: MIT
"""

import csv
import random
import re
from pathlib import Path
from typing import Dict, List, Tuple

ROOT = Path(__file__).resolve().parent.parent
CONSTRUCTS_DIR = ROOT / "constructs"

LPP_SIGNAL = "MKATKLVLGAVILGSTLLAG"          # 20 aa (UniProt P69776, 1-20)
LPP_MATURE = "CSSNAKIDQ"                     # 9 aa  (UniProt P69776, 21-29)
OMPA_46_159 = (
    "NPYVGFEMGYDWLGRMPYKGSVENGAYKAQGVQLTAKLGYPITDDLDIYTRLGGMVWRADT"
    "KSNVYGKNHDTGVSPVFAGGVEYAITPEIATRLEYQWTNNIGDAHTIGTRPDN"
)                                            # 114 aa (UniProt P0A910, mature 46-159)

CONSTRUCT_SPECS: List[Dict[str, str]] = [
    {
        "id": "LppOmpA_Rigid_SSC_CuHelix_03",
        "linker": "AEAAAKEAAAKA",
        "peptide": "SAEHEAHAKAHEAHAKQHEAHQKS",
        "role": "Primary candidate: rigid alpha-helical rod + 0-Cys 6-His Cu2+ array",
    },
    {
        "id": "LppOmpA_Flex_SSC_CuPep_005",
        "linker": "GGGGSGGGGS",
        "peptide": "ANHGDHHATHANNQEHGGHDE",
        "role": "DBTL benchmark: library-derived 0-Cys induced-fit 4-His pocket",
    },
    {
        "id": "LppOmpA_Rigid_SSC_CuHelix_03_6A",
        "linker": "AEAAAKEAAAKA",
        "peptide": "SAEAEAAAKAAEAAAKQAEAAQKS",
        "role": "Knockout control: all 6 His mutated to Ala (6xHis->Ala)",
    },
    {
        "id": "LppOmpA_Empty",
        "linker": "",
        "peptide": "",
        "role": "Baseline control: empty Lpp-OmpA anchor without peptide",
    },
]

# Preferred E. coli K-12 high-usage codons (excluding rare AGA, AGG, CTA, ATA, CCC, CGG)
ECOLI_CODONS: Dict[str, List[str]] = {
    "A": ["GCG", "GCC", "GCA", "GCT"],
    "C": ["TGC", "TGT"],
    "D": ["GAT", "GAC"],
    "E": ["GAA", "GAG"],
    "F": ["TTT", "TTC"],
    "G": ["GGC", "GGT", "GGA", "GGG"],
    "H": ["CAT", "CAC"],
    "I": ["ATT", "ATC"],
    "K": ["AAA", "AAG"],
    "L": ["CTG", "TTA", "TTG", "CTT", "CTC"],
    "M": ["ATG"],
    "N": ["AAC", "AAT"],
    "P": ["CCG", "CCA", "CCT"],
    "Q": ["CAG", "CAA"],
    "R": ["CGT", "CGC", "CGA"],
    "S": ["AGC", "TCT", "TCC", "AGT", "TCG", "TCA"],
    "T": ["ACC", "ACG", "ACT", "ACA"],
    "V": ["GTG", "GTT", "GTC", "GTA"],
    "W": ["TGG"],
    "Y": ["TAT", "TAC"],
}

CODON_TABLE: Dict[str, str] = {
    "TTT": "F", "TTC": "F", "TTA": "L", "TTG": "L",
    "CTT": "L", "CTC": "L", "CTA": "L", "CTG": "L",
    "ATT": "I", "ATC": "I", "ATA": "I", "ATG": "M",
    "GTT": "V", "GTC": "V", "GTA": "V", "GTG": "V",
    "TCT": "S", "TCC": "S", "TCA": "S", "TCG": "S",
    "CCT": "P", "CCC": "P", "CCA": "P", "CCG": "P",
    "ACT": "T", "ACC": "T", "ACA": "T", "ACG": "T",
    "GCT": "A", "GCC": "A", "GCA": "A", "GCG": "A",
    "TAT": "Y", "TAC": "Y", "TAA": "*", "TAG": "*",
    "CAT": "H", "CAC": "H", "CAA": "Q", "CAG": "Q",
    "AAT": "N", "AAC": "N", "AAA": "K", "AAG": "K",
    "GAT": "D", "GAC": "D", "GAA": "E", "GAG": "E",
    "TGT": "C", "TGC": "C", "TGA": "*", "TGG": "W",
    "CGT": "R", "CGC": "R", "CGA": "R", "CGG": "R",
    "AGT": "S", "AGC": "S", "AGA": "R", "AGG": "R",
    "GGT": "G", "GGC": "G", "GGA": "G", "GGG": "G",
}

FORBIDDEN_DNA_SITES: Dict[str, str] = {
    "EcoRI": "GAATTC",
    "XbaI": "TCTAGA",
    "SpeI": "ACTAGT",
    "PstI": "CTGCAG",
    "BsaI_F": "GGTCTC",
    "BsaI_R": "GAGACC",
    "BsmBI_F": "CGTCTC",
    "BsmBI_R": "GAGACG",
    "SapI_F": "GCTCTTC",
    "SapI_R": "GAAGAGC",
    "NdeI": "CATATG",
    "BamHI": "GGATCC",
    "XhoI": "CTCGAG",
    "Internal_SD": "AGGAGG",
}


def revcomp(seq: str) -> str:
    comp = str.maketrans("ACGT", "TGCA")
    return seq.translate(comp)[::-1]


def translate(dna: str) -> str:
    assert len(dna) % 3 == 0, "DNA length must be a multiple of 3"
    return "".join(CODON_TABLE[dna[i : i + 3]] for i in range(0, len(dna), 3))


def gc_percent(dna: str) -> float:
    return 100.0 * (dna.count("G") + dna.count("C")) / len(dna)


def window_gc_range(dna: str, width: int = 50) -> Tuple[float, float]:
    vals = [gc_percent(dna[i : i + width]) for i in range(len(dna) - width + 1)]
    return min(vals), max(vals)


def max_homopolymer(dna: str) -> int:
    return max(len(m.group(0)) for m in re.finditer(r"(.)\1*", dna))


def max_direct_repeat_len(dna: str, min_len: int = 10) -> int:
    n = len(dna)
    best = 0
    for length in range(min_len, n // 2 + 1):
        seen = {}
        found = False
        for i in range(n - length + 1):
            sub = dna[i : i + length]
            if sub in seen and (i - seen[sub]) >= length:
                best = length
                found = True
                break
            seen.setdefault(sub, i)
        if not found:
            break
    return best


def find_forbidden_hits(dna: str) -> List[str]:
    hits = []
    rc = revcomp(dna)
    for name, site in FORBIDDEN_DNA_SITES.items():
        if site in dna or site in rc:
            hits.append(name)
    return hits


def optimize_dna(protein_seq: str, seed: int = 42, trials: int = 6000) -> str:
    """Diversify synonymous E. coli codons to eliminate restriction sites & repeats."""
    rng = random.Random(seed)
    best_dna = None
    best_score = 1e9

    for _ in range(trials):
        codons: List[str] = []
        recent: List[str] = []
        for aa in protein_seq:
            choices = ECOLI_CODONS[aa]
            if len(choices) == 1:
                chosen = choices[0]
            else:
                # Prefer codons not used in the last 3 positions for the same aa
                filtered = [c for c in choices if c not in recent[-4:]]
                pool = filtered if filtered else choices
                chosen = rng.choice(pool)
            codons.append(chosen)
            recent.append(chosen)

        dna = "".join(codons) + "TAATAA"
        if find_forbidden_hits(dna):
            continue
        if max_homopolymer(dna) >= 6:
            continue
        gc = gc_percent(dna)
        wmin, wmax = window_gc_range(dna, 50)
        if not (45.0 <= gc <= 60.0) or wmin < 35.0 or wmax > 68.0:
            continue

        tail_dna = dna[143 * 3 :] if len(protein_seq) > 143 else dna
        rep_all = max_direct_repeat_len(dna, 10)
        rep_tail = max_direct_repeat_len(tail_dna, 9)
        if rep_tail >= 12:
            continue

        score = 10.0 * rep_tail + 2.0 * rep_all + abs(gc - 52.5) + 0.1 * (wmax - wmin)
        if score < best_score:
            best_score = score
            best_dna = dna

    if best_dna is None:
        raise RuntimeError(f"Failed to optimize DNA for sequence of length {len(protein_seq)}")
    assert translate(best_dna) == protein_seq + "**"
    return best_dna


def main() -> None:
    CONSTRUCTS_DIR.mkdir(parents=True, exist_ok=True)
    anchor_aa = LPP_SIGNAL + LPP_MATURE + OMPA_46_159  # 143 aa

    # Optimize shared anchor once so all 4 constructs share identical anchor DNA
    anchor_dna_with_stop = optimize_dna(anchor_aa, seed=42, trials=4000)
    anchor_dna = anchor_dna_with_stop[:-6]

    rows: List[Dict[str, object]] = []
    for idx, spec in enumerate(CONSTRUCT_SPECS):
        tail_aa = spec["linker"] + spec["peptide"]
        full_aa = anchor_aa + tail_aa

        if tail_aa:
            # Optimize tail while checking full-CDS junction constraints
            best_full = None
            best_score = 1e9
            rng = random.Random(100 + idx)
            for _ in range(8000):
                tail_codons = []
                for pos, aa in enumerate(tail_aa):
                    choices = ECOLI_CODONS[aa]
                    if len(choices) == 1:
                        tail_codons.append(choices[0])
                    else:
                        # Rotate away from recently used codon at same aa
                        prev_same = [
                            tail_codons[j]
                            for j in range(len(tail_codons))
                            if tail_aa[j] == aa
                        ]
                        avail = [c for c in choices if c not in prev_same[-2:]]
                        tail_codons.append(rng.choice(avail if avail else choices))
                tail_dna = "".join(tail_codons) + "TAATAA"
                full_dna = anchor_dna + tail_dna
                if find_forbidden_hits(full_dna):
                    continue
                if max_homopolymer(full_dna) >= 6:
                    continue
                gc = gc_percent(full_dna)
                wmin, wmax = window_gc_range(full_dna, 50)
                if not (45.0 <= gc <= 60.0) or wmin < 35.0 or wmax > 68.0:
                    continue
                rep_tail = max_direct_repeat_len(tail_dna, 9)
                rep_all = max_direct_repeat_len(full_dna, 10)
                if rep_tail >= 12:
                    continue
                sc = 10.0 * rep_tail + 2.0 * rep_all + abs(gc - 52.5)
                if sc < best_score:
                    best_score = sc
                    best_full = full_dna
            if best_full is None:
                raise RuntimeError(f"Could not optimize {spec['id']}")
            dna_seq = best_full
        else:
            dna_seq = anchor_dna + "TAATAA"

        assert translate(dna_seq) == full_aa + "**"
        assert not find_forbidden_hits(dna_seq)

        gc = round(gc_percent(dna_seq), 2)
        wmin, wmax = window_gc_range(dna_seq, 50)
        tail_dna_only = dna_seq[len(anchor_dna) : -6] if tail_aa else ""
        max_rep_tail = max_direct_repeat_len(tail_dna_only, 8) if tail_dna_only else 0
        max_rep_cds = max_direct_repeat_len(dna_seq, 9)

        rows.append({
            "id": spec["id"],
            "role": spec["role"],
            "aa_length": len(full_aa),
            "dna_length_bp": len(dna_seq),
            "gc_percent": gc,
            "gc_50bp_min": round(wmin, 1),
            "gc_50bp_max": round(wmax, 1),
            "max_homopolymer_bp": max_homopolymer(dna_seq),
            "max_tail_repeat_bp": max_rep_tail,
            "max_cds_repeat_bp": max_rep_cds,
            "forbidden_sites": "NONE",
            "protein_seq": full_aa,
            "dna_seq": dna_seq,
        })

    # Write FASTA
    fasta_path = CONSTRUCTS_DIR / "dna_constructs.fasta"
    with fasta_path.open("w", encoding="utf-8") as f:
        for r in rows:
            f.write(
                f">{r['id']} | aa={r['aa_length']} | bp={r['dna_length_bp']} "
                f"| GC={r['gc_percent']}% | {r['role']}\n{r['dna_seq']}\n"
            )

    # Write CSV
    csv_path = CONSTRUCTS_DIR / "dna_constructs.csv"
    with csv_path.open("w", newline="", encoding="utf-8") as f:
        writer = csv.DictWriter(f, fieldnames=list(rows[0].keys()))
        writer.writeheader()
        writer.writerows(rows)

    # Write CONSTRUCTS.md
    md_lines = [
        "# Wet-Lab Cloning & Synthesis Constructs (`E. coli` K-12 Codon-Diversified)",
        "",
        "All 4 matched constructs share the identical codon-optimized **Lpp(1–29)–OmpA(46–159)** outer-membrane display anchor (including the 20-aa Lpp signal peptide `MKATKLVLGAVILGSTLLAG` for Sec/LspA export) and terminate with a double stop (`TAATAA`).",
        "",
        "> [!IMPORTANT]",
        "> **Do NOT append a 6×His purification tag** to these constructs—a 6×His tag binds Cu²⁺ and confounds biosorption assays. If you want an epitope tag for anti-body surface verification, insert an **HA tag (`YPYDVPDYA`)** or **Strep-tag II (`WSHPQFEK`)** instead of FLAG (whose 5 Asp residues can weakly chelate cations).",
        "",
        "## Construct Summary & Synthesis QC",
        "",
        "| Construct ID | Length (aa / bp) | GC% (50-bp Window) | Max Homopolymer | Max Tail Repeat | Max CDS Repeat | Restricted Sites | Role |",
        "| :--- | :---: | :---: | :---: | :---: | :---: | :---: | :--- |",
    ]
    for r in rows:
        md_lines.append(
            f"| `{r['id']}` | {r['aa_length']} aa / {r['dna_length_bp']} bp | "
            f"{r['gc_percent']}% ({r['gc_50bp_min']}–{r['gc_50bp_max']}%) | "
            f"{r['max_homopolymer_bp']} bp | {r['max_tail_repeat_bp']} bp | {r['max_cds_repeat_bp']} bp | "
            f"{r['forbidden_sites']} | {r['role']} |"
        )

    md_lines.extend([
        "",
        "Checked and cleared on both strands: `EcoRI`, `XbaI`, `SpeI`, `PstI` (iGEM RFC10), `BsaI`, `BsmBI`, `SapI` (Golden Gate / Type IIS), `NdeI`, `BamHI`, `XhoI` (pET MCS), homopolymers `>= 6 bp`, and internal Shine–Dalgarno (`AGGAGG`). Every DNA sequence was verified by exact in-silico back-translation (`translate(dna) == protein + '**'`).",
        "",
        "## Sequences",
        "",
    ])
    for r in rows:
        md_lines.extend([
            f"### `{r['id']}`",
            f"- **Role:** {r['role']}",
            f"- **Protein ({r['aa_length']} aa):**",
            f"```text\n{r['protein_seq']}\n```",
            f"- **Codon-Diversified DNA CDS ({r['dna_length_bp']} bp, incl. `TAATAA`):**",
            f"```text\n{r['dna_seq']}\n```",
            "",
        ])

    (CONSTRUCTS_DIR / "CONSTRUCTS.md").write_text("\n".join(md_lines), encoding="utf-8")

    print(f"Exported {len(rows)} verified DNA constructs to {CONSTRUCTS_DIR}")
    for r in rows:
        print(
            f"  {r['id']:34s} | {r['aa_length']} aa / {r['dna_length_bp']} bp | "
            f"GC={r['gc_percent']}% | tail_rep={r['max_tail_repeat_bp']}bp | "
            f"cds_rep={r['max_cds_repeat_bp']}bp | sites={r['forbidden_sites']}"
        )


if __name__ == "__main__":
    main()
