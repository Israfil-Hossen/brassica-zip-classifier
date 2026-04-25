"""
BST classifier: a thin wrapper around verified Phase B reference data.

Strategy:
- For known reference sequences (AtZIPs, BnZIPs, BbZIP), return the
  verified classification directly from bundled Phase B tables.
- For novel sequences, align to AtIRT1 within the bundled MAFFT alignment
  using BLOSUM62 pairwise alignment, then extract residues at AtIRT1
  positions (numbering as in BST_residue_table).

Reference framework: Rogers (2000) + Zhang (2017), calibrated on 14
functional Arabidopsis thaliana ZIPs in Phase B of this project.
"""

from dataclasses import dataclass, field
from pathlib import Path
from typing import Dict, Iterator, Tuple, Optional

import pandas as pd

DATA_DIR = Path(__file__).parent / "data"

# Position numbers as used in our Phase B BST table
# (these are AtIRT1-based positions in the MAFFT alignment)
ROGERS_POSITIONS = [96, 100, 103, 109, 136, 197, 198, 224, 228, 295, 300, 305]

ESSENTIAL_POSITIONS = [96, 197, 198, 224, 228]
SELECTIVITY_POSITIONS = [100, 103, 136]
NEUTRAL_POSITIONS = [109, 295, 300, 305]

STRICTLY_INVARIANT = {96: "H", 198: "S", 224: "H", 295: "Y"}
TOLERATED = {197: set("HQ"), 228: set("EA")}

PROPERTY_GROUPS = {
    "carboxylate":    set("DE"),
    "amide":          set("NQ"),
    "histidine":      set("H"),
    "cysteine":       set("C"),
    "hydroxyl":       set("STY"),
    "basic":          set("KR"),
    "small_nonpolar": set("GAVLI"),
    "aromatic":       set("FWY"),
    "other":          set("MP"),
    "gap":            set("-"),
}


def get_property(aa: str) -> str:
    for prop, residues in PROPERTY_GROUPS.items():
        if aa in residues:
            return prop
    return "unknown"


# ----------------------------------------------------------------------
# Reference data loaders (bundled Phase B outputs)
# ----------------------------------------------------------------------
def load_reference_classification() -> pd.DataFrame:
    """Load the verified Phase B classification table for 38 BnZIPs."""
    path = DATA_DIR / "reference_classification.tsv"
    return pd.read_csv(path, sep="\t")


def load_bst_calibration() -> pd.DataFrame:
    """Load the residue table for all 55 reference sequences."""
    path = DATA_DIR / "bst_calibration.tsv"
    return pd.read_csv(path, sep="\t")


def load_reference_alignment() -> Dict[str, str]:
    """Load the bundled MAFFT alignment (55 sequences)."""
    path = DATA_DIR / "reference_alignment.fasta"
    seqs = {}
    name = None
    chunks = []
    with open(path, "r", encoding="utf-8") as f:
        for line in f:
            line = line.rstrip()
            if line.startswith(">"):
                if name is not None:
                    seqs[name] = "".join(chunks)
                name = line[1:].split()[0]
                chunks = []
            elif line:
                chunks.append(line)
        if name is not None:
            seqs[name] = "".join(chunks)
    return seqs


# ----------------------------------------------------------------------
# Lookup mode: return verified classification for known sequences
# ----------------------------------------------------------------------
@dataclass
class ZipClassification:
    sequence_id: str
    length: int
    residues: Dict[int, str] = field(default_factory=dict)
    bst_classification: str = ""
    transceptor_classification: str = ""
    final_category: str = ""
    notes: str = ""

    def to_dict(self) -> dict:
        out = {
            "sequence_id": self.sequence_id,
            "length": self.length,
            "bst_classification": self.bst_classification,
            "transceptor_classification": self.transceptor_classification,
            "final_category": self.final_category,
            "notes": self.notes,
        }
        for pos in ROGERS_POSITIONS:
            out["R" + str(pos)] = self.residues.get(pos, "?")
        return out


def lookup_classification(sequence_id: str) -> Optional[ZipClassification]:
    """
    Return the verified Phase B classification for a known sequence ID.
    Returns None if the ID is not in the reference set.
    """
    classif_df = load_reference_classification()
    bst_df = load_bst_calibration()

    classif_row = classif_df[classif_df["BnZIP"] == sequence_id]
    bst_row = bst_df[bst_df["Sequence"] == sequence_id]

    residues = {}
    if not bst_row.empty:
        for pos in ROGERS_POSITIONS:
            col = "R" + str(pos)
            if col in bst_row.columns:
                residues[pos] = str(bst_row.iloc[0][col])

    if classif_row.empty and bst_row.empty:
        return None

    if not classif_row.empty:
        row = classif_row.iloc[0]
        return ZipClassification(
            sequence_id=sequence_id,
            length=int(row["Length_aa"]) if pd.notna(row["Length_aa"]) else 0,
            residues=residues,
            bst_classification=str(row["BST_Classification"]),
            transceptor_classification=str(row["Transceptor_Classification"]),
            final_category=str(row["Final_Category"]),
            notes="Verified Phase B classification (bundled reference)",
        )

    # Sequence in BST table only (e.g. AtZIPs, BbZIP)
    return ZipClassification(
        sequence_id=sequence_id,
        length=0,
        residues=residues,
        bst_classification="REFERENCE_CALIBRATION",
        transceptor_classification="N/A",
        final_category="REFERENCE",
        notes="Calibration set member; see BST table for residues",
    )


def list_reference_ids() -> list[str]:
    """List all sequence IDs available in the bundled reference data."""
    bst_df = load_bst_calibration()
    return list(bst_df["Sequence"].unique())


# ----------------------------------------------------------------------
# Classification logic (works on residues from any source)
# ----------------------------------------------------------------------
def _classify_from_residues(residues: Dict[int, str]) -> Tuple[str, str]:
    """
    Apply Rogers/Zhang rules to a residue dictionary.
    Returns (bst_classification, notes).
    """
    # Essential residue check
    for pos, required in STRICTLY_INVARIANT.items():
        observed = residues.get(pos, "?")
        if observed == "-" or observed == "?":
            return ("DIVERGENT_OR_INCOMPLETE",
                    "Gap or unknown residue at strictly invariant position R" + str(pos))
        if observed != required:
            return ("DIVERGENT_OR_NON_METAL",
                    "Strictly invariant R" + str(pos) + " altered: expected " +
                    required + ", observed " + observed)

    for pos, allowed_set in TOLERATED.items():
        observed = residues.get(pos, "?")
        if observed not in allowed_set:
            return ("DIVERGENT_OR_NON_METAL",
                    "Tolerated position R" + str(pos) + " has unexpected " + observed)

    # Selectivity
    r100 = residues.get(100, "?")
    r103 = residues.get(103, "?")
    r136 = residues.get(136, "?")

    can_fe_mn = (r100 in "DE") and (r136 in "DE")
    can_zn = r103 in "DE"

    if can_fe_mn and can_zn:
        return ("BROAD_Fe_Mn_Zn", "")
    elif can_fe_mn:
        return ("Fe_Mn_selective", "Carboxylate at R100 and R136 only")
    elif can_zn:
        return ("Zn_selective", "Carboxylate at R103 only")
    else:
        return ("ATYPICAL", "No canonical selectivity signature")


# ----------------------------------------------------------------------
# Novel sequence classification (pairwise to AtIRT1 in alignment)
# ----------------------------------------------------------------------
def _atirt1_aligned() -> str:
    """Return the AtIRT1 row from the bundled MAFFT alignment."""
    aln = load_reference_alignment()
    if "AtIRT1" not in aln:
        raise KeyError("AtIRT1 not found in bundled reference alignment.")
    return aln["AtIRT1"]


def _atirt1_ungapped() -> str:
    return _atirt1_aligned().replace("-", "")


# Embedded BLOSUM62 (small, dependency-free)
_BLOSUM62_RAW = """
   A  R  N  D  C  Q  E  G  H  I  L  K  M  F  P  S  T  W  Y  V
A  4 -1 -2 -2  0 -1 -1  0 -2 -1 -1 -1 -1 -2 -1  1  0 -3 -2  0
R -1  5  0 -2 -3  1  0 -2  0 -3 -2  2 -1 -3 -2 -1 -1 -3 -2 -3
N -2  0  6  1 -3  0  0  0  1 -3 -3  0 -2 -3 -2  1  0 -4 -2 -3
D -2 -2  1  6 -3  0  2 -1 -1 -3 -4 -1 -3 -3 -1  0 -1 -4 -3 -3
C  0 -3 -3 -3  9 -3 -4 -3 -3 -1 -1 -3 -1 -2 -3 -1 -1 -2 -2 -1
Q -1  1  0  0 -3  5  2 -2  0 -3 -2  1  0 -3 -1  0 -1 -2 -1 -2
E -1  0  0  2 -4  2  5 -2  0 -3 -3  1 -2 -3 -1  0 -1 -3 -2 -2
G  0 -2  0 -1 -3 -2 -2  6 -2 -4 -4 -2 -3 -3 -2  0 -2 -2 -3 -3
H -2  0  1 -1 -3  0  0 -2  8 -3 -3 -1 -2 -1 -2 -1 -2 -2  2 -3
I -1 -3 -3 -3 -1 -3 -3 -4 -3  4  2 -3  1  0 -3 -2 -1 -3 -1  3
L -1 -2 -3 -4 -1 -2 -3 -4 -3  2  4 -2  2  0 -3 -2 -1 -2 -1  1
K -1  2  0 -1 -3  1  1 -2 -1 -3 -2  5 -1 -3 -1  0 -1 -3 -2 -2
M -1 -1 -2 -3 -1  0 -2 -3 -2  1  2 -1  5  0 -2 -1 -1 -1 -1  1
F -2 -3 -3 -3 -2 -3 -3 -3 -1  0  0 -3  0  6 -4 -2 -2  1  3 -1
P -1 -2 -2 -1 -3 -1 -1 -2 -2 -3 -3 -1 -2 -4  7 -1 -1 -4 -3 -2
S  1 -1  1  0 -1  0  0  0 -1 -2 -2  0 -1 -2 -1  4  1 -3 -2 -2
T  0 -1  0 -1 -1 -1 -1 -2 -2 -1 -1 -1 -1 -2 -1  1  5 -2 -2  0
W -3 -3 -4 -4 -2 -2 -3 -2 -2 -3 -2 -3 -1  1 -4 -3 -2 11  2 -3
Y -2 -2 -2 -3 -2 -1 -2 -3  2 -1 -1 -2 -1  3 -3 -2 -2  2  7 -1
V  0 -3 -3 -3 -1 -2 -2 -3 -3  3  1 -2  1 -1 -2 -2  0 -3 -1  4
"""


def _parse_blosum62():
    lines = [ln.strip() for ln in _BLOSUM62_RAW.strip().splitlines() if ln.strip()]
    header = lines[0].split()
    matrix = {}
    for line in lines[1:]:
        parts = line.split()
        row = parts[0]
        for col, val in zip(header, parts[1:]):
            matrix[(row, col)] = int(val)
    return matrix


BLOSUM62 = _parse_blosum62()


def _score(a: str, b: str) -> int:
    if a == "-" or b == "-":
        return 0
    return BLOSUM62.get((a, b), -4)


def needleman_wunsch(seq_a: str, seq_b: str,
                     gap_open: int = -10, gap_extend: int = -1):
    n, m = len(seq_a), len(seq_b)
    score = [[0] * (m + 1) for _ in range(n + 1)]
    trace = [[0] * (m + 1) for _ in range(n + 1)]
    for i in range(1, n + 1):
        score[i][0] = gap_open + (i - 1) * gap_extend
        trace[i][0] = 1
    for j in range(1, m + 1):
        score[0][j] = gap_open + (j - 1) * gap_extend
        trace[0][j] = 2
    for i in range(1, n + 1):
        for j in range(1, m + 1):
            diag = score[i-1][j-1] + _score(seq_a[i-1], seq_b[j-1])
            up = score[i-1][j] + (gap_open if trace[i-1][j] != 1 else gap_extend)
            left = score[i][j-1] + (gap_open if trace[i][j-1] != 2 else gap_extend)
            best, t = diag, 0
            if up > best:
                best, t = up, 1
            if left > best:
                best, t = left, 2
            score[i][j] = best
            trace[i][j] = t
    aln_a, aln_b = [], []
    i, j = n, m
    while i > 0 or j > 0:
        if i > 0 and j > 0 and trace[i][j] == 0:
            aln_a.append(seq_a[i-1]); aln_b.append(seq_b[j-1]); i -= 1; j -= 1
        elif i > 0 and (j == 0 or trace[i][j] == 1):
            aln_a.append(seq_a[i-1]); aln_b.append("-"); i -= 1
        else:
            aln_a.append("-"); aln_b.append(seq_b[j-1]); j -= 1
    return "".join(reversed(aln_a)), "".join(reversed(aln_b)), score[n][m]


def _atirt1_alignment_position_map() -> Dict[int, int]:
    """
    Map AtIRT1 1-indexed ungapped positions to columns in the bundled
    MAFFT alignment.
    """
    aligned = _atirt1_aligned()
    pos_to_col = {}
    counter = 0
    for col, aa in enumerate(aligned):
        if aa != "-":
            counter += 1
            pos_to_col[counter] = col
    return pos_to_col


def parse_fasta(path) -> Iterator[Tuple[str, str]]:
    name = None
    chunks = []
    with open(path, "r", encoding="utf-8") as f:
        for line in f:
            line = line.rstrip()
            if line.startswith(">"):
                if name is not None:
                    yield name, "".join(chunks)
                name = line[1:].split()[0]
                chunks = []
            elif line:
                chunks.append(line)
        if name is not None:
            yield name, "".join(chunks)


def classify_novel(sequence: str, sequence_id: str = "query") -> ZipClassification:
    """
    Classify a novel sequence by aligning to AtIRT1 (ungapped) and reading
    residues at the BST positions in AtIRT1 numbering.
    """
    seq = sequence.upper().replace("*", "")
    length = len(seq)
    if length < 200:
        return ZipClassification(
            sequence_id=sequence_id,
            length=length,
            bst_classification="PSEUDOGENE_OR_FRAGMENT",
            transceptor_classification="N/A",
            final_category="EXCLUDED",
            notes="Sequence length " + str(length) + " aa < 200 aa threshold",
        )

    atirt1 = _atirt1_ungapped()
    aln_ref, aln_query, _ = needleman_wunsch(atirt1, seq)

    # Map AtIRT1 positions through the local pairwise alignment
    ungapped_to_col = {}
    counter = 0
    for col, aa in enumerate(aln_ref):
        if aa != "-":
            counter += 1
            ungapped_to_col[counter] = col

    residues = {}
    for pos in ROGERS_POSITIONS:
        col = ungapped_to_col.get(pos)
        residues[pos] = "?" if col is None else aln_query[col]

    bst_class, notes = _classify_from_residues(residues)
    return ZipClassification(
        sequence_id=sequence_id,
        length=length,
        residues=residues,
        bst_classification=bst_class,
        transceptor_classification="not_assessed_for_novel_sequences",
        final_category="NOVEL",
        notes=notes if notes else "Classified by pairwise alignment to AtIRT1",
    )


def classify_sequence(sequence: str, sequence_id: str = "query") -> ZipClassification:
    """
    Public entry point: classifies a novel sequence (alias for classify_novel).
    """
    return classify_novel(sequence, sequence_id)


def classify_fasta(input_path) -> pd.DataFrame:
    """Classify every sequence in a FASTA file."""
    rows = []
    for header, seq in parse_fasta(input_path):
        # First check if it's in our reference set
        existing = lookup_classification(header)
        if existing is not None:
            rows.append(existing.to_dict())
        else:
            result = classify_novel(seq, sequence_id=header)
            rows.append(result.to_dict())
    return pd.DataFrame(rows)