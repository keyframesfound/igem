#!/usr/bin/env python3
"""
iGEM 2027 - Codon-Diversified E. coli Pre-Flank CDS Generator & QC Tool
Generates high-CAI, rare-codon-free, restriction-site-free, repeat-minimized
coding sequences (CDS) for Lpp-OmpA surface-displayed Cu2+-binding peptides,
an HA-tagged display-verification construct, and matched knockout/empty controls.

NOTE: These are Pre-Flank Verified CDS sequences. Before ordering from IDT/Twist,
prepend your lab's regulated promoter (e.g., pBAD or J23106) + RBS, append a
double terminator (e.g., BBa_B0015), and add cloning overhangs (Gibson / BsaI / RFC10).

License: MIT
"""

import csv
import hashlib
import random
import re
from pathlib import Path
from typing import Dict, List, Tuple

ROOT = Path(__file__).resolve().parent.parent
CONSTRUCTS_DIR = ROOT / "constructs"
ARAC_PBAD_FILE = Path(__file__).resolve().parent / "arac_pbad_u00096.txt"

RFC1000_PREFIX = "GGTCTCAGGAG"     # Inward BsaI site + GGAG promoter overhang
SCAR_PR = "TACTAGAG"               # Standard BioBrick promoter-RBS scar
RBS_B0034 = "AAAGAGGAGAAA"         # BBa_B0034 strong RBS
SCAR_RC = "TACTAG"                 # Canonical 6-bp B0034-ATG spacer
SCAR_CT = "TACTAGAG"               # Standard CDS-terminator scar
TERM_B0015 = (
    "CCAGGCATCAAATAAAACGAAAGGCTCAGTCGAAAGACTGGGCCTTTCGTTTTATCTGTTGTTTGTCGGTGAACGCTCT"
    "CTACTAGAGTCACACTGGCTCACCTTCGGGTGGGCCTTTCTGCGTTTATA"
)                                  # BBa_B0015 double terminator (129 bp)
RFC1000_SUFFIX = "CGCTTGAGACC"     # CGCT terminator overhang + inward BsaI site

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
        "id": "LppOmpA_Rigid_3xTandem_SSC_CuHelix_03",
        "linker": "AEAAAKEAAAKA",
        "peptide": (
            "SAEHEAHAKAHEAHAKQHEAHQKSEAAAK"
            "SAEHEAHAKAHEAHAKQHEAHQKSEAAAK"
            "SAEHEAHAKAHEAHAKQHEAHQKS"
        ),
        "role": "High-capacity 3x tandem variant: 3x CuHelix_03 (EAAAK-spaced) for colorimetric & ICP signal boost",
    },
    {
        "id": "LppOmpA_HA_Rigid_SSC_CuHelix_03",
        "linker": "YPYDVPDYAGSAEAAAKEAAAKA",
        "peptide": "SAEHEAHAKAHEAHAKQHEAHQKS",
        "role": "Display-check variant: HA epitope (YPYDVPDYA-GS) before rigid rod + CuHelix_03",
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

# Preferred E. coli K-12 high-usage codons (excluding rare AGA, AGG, CGA, CGG, CTA, ATA, CCC, GGA, GGG, TTA)
ECOLI_CODONS: Dict[str, List[str]] = {
    "A": ["GCG", "GCC", "GCA", "GCT"],
    "C": ["TGC", "TGT"],
    "D": ["GAT", "GAC"],
    "E": ["GAA", "GAG"],
    "F": ["TTT", "TTC"],
    "G": ["GGC", "GGT"],
    "H": ["CAT", "CAC"],
    "I": ["ATT", "ATC"],
    "K": ["AAA", "AAG"],
    "L": ["CTG", "CTC", "CTT", "TTG"],
    "M": ["ATG"],
    "N": ["AAC", "AAT"],
    "P": ["CCG", "CCA", "CCT"],
    "Q": ["CAG", "CAA"],
    "R": ["CGT", "CGC"],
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

RESTRICTION_SITES: Dict[str, str] = {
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
}

FORWARD_TRAPS: Dict[str, str] = {
    "SD_GGAGG": "GGAGG",
    "SD_AGGAG": "AGGAG",
}


def revcomp(seq: str) -> str:
    return seq.translate(str.maketrans("ACGT", "TGCA"))[::-1]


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


def max_direct_repeat_len(dna: str, min_len: int = 9) -> int:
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
    for name, site in RESTRICTION_SITES.items():
        if site in dna or site in rc:
            hits.append(name)
    for name, motif in FORWARD_TRAPS.items():
        if motif in dna:
            hits.append(name)
    return hits


def optimize_anchor(anchor_aa: str, seed: int = 42, trials: int = 12000) -> str:
    rng = random.Random(seed)
    best_dna = None
    best_score = 1e9
    for _ in range(trials):
        codons = []
        for aa in anchor_aa:
            choices = ECOLI_CODONS[aa]
            codons.append(choices[0] if len(choices) == 1 else rng.choice(choices))
        dna = "".join(codons)
        if find_forbidden_hits(dna) or max_homopolymer(dna) >= 6:
            continue
        gc = gc_percent(dna)
        wmin, wmax = window_gc_range(dna, 50)
        if not (45.0 <= gc <= 58.0) or wmin < 38.0 or wmax > 62.0:
            continue
        rep_all = max_direct_repeat_len(dna, 9)
        tail_gc = gc_percent(dna[-50:])
        score = 5.0 * rep_all + 2.0 * max(0.0, wmax - 58.0) + 2.0 * max(0.0, tail_gc - 52.0) + abs(gc - 51.5)
        if score < best_score:
            best_score = score
            best_dna = dna
    if best_dna is None:
        raise RuntimeError("Failed to optimize shared anchor within <= 62% 50-bp GC window")
    return best_dna


def load_verified_arac_pbad() -> str:
    arac_pbad = ARAC_PBAD_FILE.read_text(encoding="utf-8").strip().upper()
    assert len(arac_pbad) == 1247, f"Expected 1247 bp araC-P_BAD, got {len(arac_pbad)}"
    sha = hashlib.sha256(arac_pbad.encode("utf-8")).hexdigest()[:16]
    assert sha == "7157bf475eeaa602", f"Unexpected araC-P_BAD checksum {sha}"
    arac_prot = translate(revcomp(arac_pbad[45:924]))
    assert len(arac_prot) == 293 and arac_prot.startswith("MAEAQNDPLL") and arac_prot.endswith("VNDVAVKLS*"), (
        "AraC protein verification failed"
    )
    return arac_pbad


def main() -> None:
    CONSTRUCTS_DIR.mkdir(parents=True, exist_ok=True)
    arac_pbad = load_verified_arac_pbad()
    anchor_aa = LPP_SIGNAL + LPP_MATURE + OMPA_46_159  # 143 aa
    anchor_dna = optimize_anchor(anchor_aa, seed=42)

    rows: List[Dict[str, object]] = []
    cassettes: List[Tuple[str, str, str]] = []
    for idx, spec in enumerate(CONSTRUCT_SPECS):
        tail_aa = spec["linker"] + spec["peptide"]
        ompt_hits = [site for site in ("RR", "KR", "RK", "KK") if site in tail_aa]
        assert not ompt_hits, f"OmpT dibasic cleavage site(s) {ompt_hits} found in {spec['id']}"
        full_aa = anchor_aa + tail_aa

        if tail_aa:
            best_full = None
            best_score = 1e9
            rng = random.Random(200 + idx)
            trials = 40000 if len(tail_aa) > 60 else 25000
            max_rep_limit = 11 if len(tail_aa) > 60 else 10
            for _ in range(trials):
                tail_codons = [
                    ECOLI_CODONS[aa][0] if len(ECOLI_CODONS[aa]) == 1 else rng.choice(ECOLI_CODONS[aa])
                    for aa in tail_aa
                ]
                tail_dna = "".join(tail_codons) + "TAATAA"
                full_dna = anchor_dna + tail_dna
                if find_forbidden_hits(full_dna) or max_homopolymer(full_dna) >= 6:
                    continue
                gc = gc_percent(full_dna)
                wmin, wmax = window_gc_range(full_dna, 50)
                if not (45.0 <= gc <= 58.0) or wmin < 38.0 or wmax > 62.0:
                    continue
                rep_tail = max_direct_repeat_len(tail_dna[:-6], 8)
                rep_all = max_direct_repeat_len(full_dna, 9)
                if rep_tail > max_rep_limit:
                    continue
                sc = 12.0 * rep_tail + 3.0 * rep_all + 2.0 * max(0.0, wmax - 58.0) + abs(gc - 52.0)
                if sc < best_score:
                    best_score = sc
                    best_full = full_dna
            if best_full is None:
                raise RuntimeError(f"Could not optimize {spec['id']} within <= 62% GC window")
            dna_seq = best_full
        else:
            dna_seq = anchor_dna + "TAATAA"
            assert not find_forbidden_hits(dna_seq)
            wmin, wmax = window_gc_range(dna_seq, 50)
            assert wmin >= 38.0 and wmax <= 62.0

        assert translate(dna_seq) == full_aa + "**"
        assert not find_forbidden_hits(dna_seq)
        inframe_codons = {dna_seq[i : i + 3] for i in range(0, len(dna_seq) - 6, 3)}
        rare_set = {"AGA", "AGG", "CGA", "CGG", "CTA", "ATA", "CCC", "GGA", "GGG", "TTA"}
        assert not (inframe_codons & rare_set), f"Rare in-frame codons found: {inframe_codons & rare_set}"

        # Assemble self-contained RFC1000 BsaI-flanked pBAD expression cassette
        cassette = (
            RFC1000_PREFIX
            + arac_pbad
            + SCAR_PR
            + RBS_B0034
            + SCAR_RC
            + dna_seq
            + SCAR_CT
            + TERM_B0015
            + RFC1000_SUFFIX
        )
        interior = cassette[11:-11]
        for site_name in ("BsaI_F", "BsaI_R", "EcoRI", "XbaI", "SpeI", "PstI"):
            pat = RESTRICTION_SITES[site_name]
            assert pat not in interior, f"Unexpected {site_name} inside cassette for {spec['id']}"
        assert cassette.count("GGTCTC") == 1 and cassette.startswith("GGTCTC"), f"BsaI_F check failed for {spec['id']}"
        assert cassette.count("GAGACC") == 1 and cassette.endswith("GAGACC"), f"BsaI_R check failed for {spec['id']}"
        cas_gc = round(gc_percent(cassette), 2)
        assert 45.0 <= cas_gc <= 58.0, f"Cassette GC {cas_gc}% out of bounds for {spec['id']}"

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
            "cassette_length_bp": len(cassette),
            "cassette_gc_percent": cas_gc,
            "protein_seq": full_aa,
            "dna_seq": dna_seq,
        })
        cassettes.append((spec["id"], spec["role"], cassette))

    fasta_path = CONSTRUCTS_DIR / "dna_constructs.fasta"
    with fasta_path.open("w", encoding="utf-8") as f:
        for r in rows:
            f.write(
                f">{r['id']} | aa={r['aa_length']} | bp={r['dna_length_bp']} "
                f"| GC={r['gc_percent']}% | {r['role']}\n{r['dna_seq']}\n"
            )

    twist_path = CONSTRUCTS_DIR / "pbad_cassettes_twist.fasta"
    with twist_path.open("w", encoding="utf-8") as f:
        for cid, role, cas_seq in cassettes:
            cas_gc = round(gc_percent(cas_seq), 2)
            f.write(
                f">{cid}_pBAD_RFC1000 | bp={len(cas_seq)} | GC={cas_gc}% "
                f"| pTwist_Chlor_Medium_Copy | {role}\n{cas_seq}\n"
            )

    csv_path = CONSTRUCTS_DIR / "dna_constructs.csv"
    with csv_path.open("w", newline="", encoding="utf-8") as f:
        writer = csv.DictWriter(f, fieldnames=list(rows[0].keys()))
        writer.writeheader()
        writer.writerows(rows)

    md_lines = [
        "# Verified *E. coli* Cloning CDS & Ready-to-Order `pBAD` Expression Cassettes",
        "",
        "All **6 matched constructs** share the identical codon-optimized **Lpp(1–29)–OmpA(46–159)** outer-membrane display anchor (including the 20-aa Lpp signal peptide `MKATKLVLGAVILGSTLLAG` for Sec/LspA export), zero `OmpT` dibasic cleavage sites (`RR/KR/RK/KK`), and a double stop (`TAATAA`).",
        "",
        "> [!IMPORTANT]",
        "> **Ready-to-Order Twist Workflow (`pTwist Chlor Medium Copy`):** Upload [`pbad_cassettes_twist.fasta`](pbad_cassettes_twist.fasta) directly as **Clonal Genes** into **`pTwist Chlor Medium Copy`** (`p15A`, Chloramphenicol `25 µg/mL`). Each insert contains **`RFC1000 BsaI prefix (GGTCTCAGGAG)` + `araC–P_BAD (U00096.3, 1,247 bp)` + `BBa_B0034 RBS` + `verified CDS` + `BBa_B0015 double terminator` + `RFC1000 BsaI suffix (CGCTTGAGACC)`**, so it works immediately upon *E. coli* transformation **and** drops cleanly into iGEM Type IIS Golden Gate (`BsaI`) backbones.",
        ">",
        "> **Alternative (GenScript `pBAD33` or Registry Basic Parts):** Use [`dna_constructs.fasta`](dna_constructs.fasta) (bare CDSs with **0** `BsaI` and **0** `SapI` sites). Note openly that the native `araC–P_BAD` intergenic region in the full cassette retains its wild-type `SapI` site (`GCTCTTC` at bp 1006) to avoid altering `P_C`/`araO1` regulation, while every coding sequence and cassette interior is 100% `BsaI`- and RFC10-free.",
        ">",
        "> **Tag Warning:** Do **not** append a `6×His` tag (binds Cu²⁺). Use `LppOmpA_HA_Rigid_SSC_CuHelix_03` (built-in **HA tag `YPYDVPDYA`**) for anti-HA outer-membrane display verification.",
        "",
        "## Construct Summary & Synthesis QC",
        "",
        "| Construct ID | Bare CDS (aa / bp) | CDS GC% (50-bp Window) | Homopolymer / Tail / CDS Repeat | CDS Sites | Full `pBAD` Cassette (`pbad_cassettes_twist.fasta`) | Role |",
        "| :--- | :---: | :---: | :---: | :---: | :---: | :--- |",
    ]
    for r in rows:
        md_lines.append(
            f"| `{r['id']}` | {r['aa_length']} aa / {r['dna_length_bp']} bp | "
            f"{r['gc_percent']}% ({r['gc_50bp_min']}–{r['gc_50bp_max']}%) | "
            f"{r['max_homopolymer_bp']} / {r['max_tail_repeat_bp']} / {r['max_cds_repeat_bp']} bp | "
            f"{r['forbidden_sites']} | {r['cassette_length_bp']} bp ({r['cassette_gc_percent']}% GC) | {r['role']} |"
        )

    md_lines.extend([
        "",
        "Bare CDS QC verified: `EcoRI`, `XbaI`, `SpeI`, `PstI`, `BsaI`, `BsmBI`, `SapI`, `NdeI`, `BamHI`, `XhoI` (both strands), internal Shine–Dalgarno (`AGGAGG`, `GGAGG`, `AGGAG`), homopolymers `>= 6 bp`, rare codons (`AGA`, `AGG`, `CGA`, `CGG`, `CTA`, `ATA`, `CCC`, `GGA`, `GGG`, `TTA`), 50-bp GC bounds `38–62%`, `OmpT` dibasic cleavage (`RR/KR/RK/KK`), and lossless in-silico translation (`translate(dna) == protein + '**'`).",
        "",
        "## Bare CDS Sequences (`dna_constructs.fasta`)",
        "",
    ])
    for r in rows:
        md_lines.extend([
            f"### `{r['id']}`",
            f"- **Role:** {r['role']}",
            f"- **Full `pBAD` Cassette Length:** {r['cassette_length_bp']} bp (`{r['cassette_gc_percent']}%` GC, in `pbad_cassettes_twist.fasta`)",
            f"- **Protein ({r['aa_length']} aa):**",
            f"```text\n{r['protein_seq']}\n```",
            f"- **Codon-Diversified DNA CDS ({r['dna_length_bp']} bp, incl. `TAATAA`):**",
            f"```text\n{r['dna_seq']}\n```",
            "",
        ])

    (CONSTRUCTS_DIR / "CONSTRUCTS.md").write_text("\n".join(md_lines), encoding="utf-8")

    print(f"Exported {len(rows)} verified CDSs + self-contained pBAD Twist cassettes to {CONSTRUCTS_DIR}")
    for r in rows:
        print(
            f"  {r['id']:40s} | {r['aa_length']} aa / {r['dna_length_bp']} bp | "
            f"GC={r['gc_percent']}% ({r['gc_50bp_min']}-{r['gc_50bp_max']}%) | "
            f"tail_rep={r['max_tail_repeat_bp']}bp | cassette={r['cassette_length_bp']}bp ({r['cassette_gc_percent']}%)"
        )


if __name__ == "__main__":
    main()
