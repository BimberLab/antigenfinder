"""
Enumerate candidate peptides from the process-vcf output.

The AA_Seq column uses these conventions:
  - lowercase residue: altered by a variant
  - '-': residue deleted by a variant
  - '*': stop codon
  - '~', '?', 'X', ' ': unknown sequence
"""
import csv
from dataclasses import dataclass, field

import pandas as pd

DEFAULT_LENGTHS = [8, 9, 10, 11]
SEQUENCE_COLUMN = 'AA_Seq'
CONTEXT_COLUMNS = ['SampleName', 'TranscriptId', 'GeneName', 'Chrom', 'NT_Pos', 'NT_Change', 'Category', 'AA_Changes']

_BREAK_CHARS = {'~', '?', 'X', ' '}
_VALID_AA = set('ACDEFGHIKLMNPQRSTVWY')


@dataclass
class _Segment:
    residues: list[str] = field(default_factory=list)
    mutated: list[bool] = field(default_factory=list)
    # junction[i] is True when a deletion sits between residues i-1 and i
    junction: list[bool] = field(default_factory=list)


def _parse_positions(aa_pos: str | None, region_start: str | None) -> set[int]:
    if not aa_pos or not region_start:
        return set()

    try:
        start = int(region_start)
    except ValueError:
        return set()

    ret = set()
    for p in str(aa_pos).split(';'):
        p = p.strip()
        if p.isdigit():
            ret.add(int(p) - start)

    return ret


def _segments(seq: str, altered_offsets: set[int]) -> list[_Segment]:
    segments = [_Segment()]
    pending_junction = False
    for idx, aa in enumerate(seq):
        seg = segments[-1]
        if aa == '*':
            break
        elif aa in _BREAK_CHARS:
            segments.append(_Segment())
            pending_junction = False
        elif aa == '-':
            if seg.residues:
                pending_junction = True
        elif aa.upper() in _VALID_AA:
            seg.residues.append(aa.upper())
            seg.mutated.append(aa.islower() or idx in altered_offsets)
            seg.junction.append(pending_junction)
            pending_junction = False
        else:
            segments.append(_Segment())
            pending_junction = False

    return [s for s in segments if s.residues]


def peptides_from_sequence(seq: str, lengths=DEFAULT_LENGTHS, altered_offsets: set[int] | None = None) -> list[str]:
    """Return unique peptides that overlap an altered residue or deletion junction."""
    altered_offsets = altered_offsets or set()
    seen = {}
    for seg in _segments(seq, altered_offsets):
        n = len(seg.residues)
        for k in lengths:
            for start in range(0, n - k + 1):
                end = start + k
                hit = any(seg.mutated[start:end]) or any(seg.junction[start + 1:end])
                if hit:
                    seen.setdefault(''.join(seg.residues[start:end]), None)

    return list(seen.keys())


def read_process_vcf_output(path: str) -> pd.DataFrame:
    return pd.read_csv(path, sep='\t', dtype=str, keep_default_na=False, quoting=csv.QUOTE_NONE)


def enumerate_peptides(df: pd.DataFrame, lengths=DEFAULT_LENGTHS, sequence_column: str = SEQUENCE_COLUMN) -> pd.DataFrame:
    """
    Build a long table mapping each candidate peptide back to its source rows.
    """
    if sequence_column not in df.columns:
        raise ValueError('Column not found in input: {}'.format(sequence_column))

    context_cols = [c for c in CONTEXT_COLUMNS if c in df.columns]
    rows = []
    for idx, row in df.iterrows():
        seq = row[sequence_column]
        if not seq:
            continue

        altered = _parse_positions(row.get('AA_Pos'), row.get('RegionStart'))
        for pep in peptides_from_sequence(seq, lengths=lengths, altered_offsets=altered):
            r = {'peptide': pep, 'length': len(pep), 'source_row': idx}
            for c in context_cols:
                r[c] = row[c]
            rows.append(r)

    return pd.DataFrame(rows, columns=['peptide', 'length', 'source_row'] + context_cols)
