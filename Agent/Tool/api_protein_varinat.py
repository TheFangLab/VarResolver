import json
import re
from typing import Dict, List, Optional, Union
from dataclasses import dataclass, asdict, field
from enum import Enum


class VariantType(Enum):
    DELETION = "del"
    DUPLICATION = "dup"
    INSERTION = "ins"
    DELINS = "delins"
    SUBSTITUTION = "sub"
    FRAMESHIFT = "fs"  # New frameshift mutation type
    SYNONYMOUS = "synonymous"  # New synonymous mutation type


@dataclass
class ProteinVariant:
    variant_type: VariantType
    original_string: str
    start_position: Optional[int] = None
    end_position: Optional[int] = None
    reference_aas: List[str] = None
    inserted_aas: List[str] = None
    # New fields for frameshift mutation
    altered_amino_acid: Optional[str] = None  # Mutated amino acid (e.g., Arg in Glu152ArgfsX17)
    termination_position: Optional[int] = None  # Number after X (e.g., 17 in Glu152ArgfsX17)
    # New fields for synonymous mutation
    is_synonymous: bool = False  # Flag for synonymous mutation

    def __post_init__(self):
        if self.reference_aas is None:
            self.reference_aas = []
        if self.inserted_aas is None:
            self.inserted_aas = []

    def to_dict(self):
        result = asdict(self)
        result['variant_type'] = self.variant_type.value
        return result


import re
from dataclasses import dataclass, asdict
from enum import Enum
from typing import List, Optional, Dict


class VariantType(Enum):
    DELETION = "deletion"
    DUPLICATION = "duplication"
    INSERTION = "insertion"
    DELINS = "delins"
    FRAMESHIFT = "frameshift"
    SYNONYMOUS = "synonymous"


@dataclass
class ProteinVariant:
    variant_type: VariantType
    original_string: str
    start_position: Optional[int] = None
    end_position: Optional[int] = None
    reference_aas: List[str] = None
    inserted_aas: List[str] = None
    # New fields for frameshift mutation
    altered_amino_acid: Optional[str] = None  # Mutated amino acid (e.g., Arg in Glu152ArgfsX17)
    termination_position: Optional[int] = None  # Number after X (e.g., 17 in Glu152ArgfsX17)
    # New fields for synonymous mutation
    is_synonymous: bool = False  # Flag for synonymous mutation

    def __post_init__(self):
        if self.reference_aas is None:
            self.reference_aas = []
        if self.inserted_aas is None:
            self.inserted_aas = []

    def to_dict(self):
        result = asdict(self)
        result['variant_type'] = self.variant_type.value
        return result


class ProteinVariantParser:
    """Protein variant parser

    New feature: Parses single amino acid insertions like `p.Gln480ins`, `Gln480ins` (inserts the amino acid after the specified residue), and predicts the corresponding cDNA form (e.g., c.1440_1441insCAA / c.1440_1441insCAG).
    """

    def __init__(self, chrom):
        # Single-letter to three-letter amino acid mapping
        self.aa_map = {
            'A': 'Ala', 'R': 'Arg', 'N': 'Asn', 'D': 'Asp', 'C': 'Cys',
            'Q': 'Gln', 'E': 'Glu', 'G': 'Gly', 'H': 'His', 'I': 'Ile',
            'L': 'Leu', 'K': 'Lys', 'M': 'Met', 'F': 'Phe', 'P': 'Pro',
            'S': 'Ser', 'T': 'Thr', 'W': 'Trp', 'Y': 'Tyr', 'V': 'Val',
            '*': 'Ter', 'X': 'Ter', 'Ter': 'Ter'
        }

        # Three-letter to single-letter reverse mapping
        self.aa_reverse_map = {v: k for k, v in self.aa_map.items()}
        if chrom != "MT":
            # Three-letter amino acid to codon mapping (standard genetic code)
            self.aa_to_codons = {
                'Ala': ['GCT', 'GCC', 'GCA', 'GCG'],
                'Arg': ['CGT', 'CGC', 'CGA', 'CGG', 'AGA', 'AGG'],
                'Asn': ['AAT', 'AAC'],
                'Asp': ['GAT', 'GAC'],
                'Cys': ['TGT', 'TGC'],
                'Gln': ['CAA', 'CAG'],
                'Glu': ['GAA', 'GAG'],
                'Gly': ['GGT', 'GGC', 'GGA', 'GGG'],
                'His': ['CAT', 'CAC'],
                'Ile': ['ATT', 'ATC', 'ATA'],
                'Leu': ['TTA', 'TTG', 'CTT', 'CTC', 'CTA', 'CTG'],
                'Lys': ['AAA', 'AAG'],
                'Met': ['ATG'],
                'Phe': ['TTT', 'TTC'],
                'Pro': ['CCT', 'CCC', 'CCA', 'CCG'],
                'Ser': ['TCT', 'TCC', 'TCA', 'TCG', 'AGT', 'AGC'],
                'Thr': ['ACT', 'ACC', 'ACA', 'ACG'],
                'Trp': ['TGG'],
                'Tyr': ['TAT', 'TAC'],
                'Val': ['GTT', 'GTC', 'GTA', 'GTG'],
                'Ter': ['TAA', 'TAG', 'TGA']
            }
        else:
            # Keep original behavior (use user's original mapping), do not change here
            self.aa_to_codons = {
    'A': ['GCT', 'GCC', 'GCA', 'GCG'],                   # Ala
    'R': ['CGT', 'CGC', 'CGA', 'CGG'],                   # Arg (note: AGA/AGG are stop in mitochondria, not Arg)
    'N': ['AAT', 'AAC'],                                 # Asn
    'D': ['GAT', 'GAC'],                                 # Asp
    'C': ['TGT', 'TGC'],                                 # Cys
    'E': ['GAA', 'GAG'],                                 # Glu
    'Q': ['CAA', 'CAG'],                                 # Gln
    'G': ['GGT', 'GGC', 'GGA', 'GGG'],                   # Gly
    'H': ['CAT', 'CAC'],                                 # His
    'I': ['ATT', 'ATC'],                                 # Ile (mitochondria ATA→Met, not Ile)
    'L': ['TTA', 'TTG', 'CTT', 'CTC', 'CTA', 'CTG'],     # Leu
    'K': ['AAA', 'AAG'],                                 # Lys
    'M': ['ATG', 'ATA'],                                 # Met (mitochondria ATA→Met)
    'F': ['TTT', 'TTC'],                                 # Phe
    'P': ['CCT', 'CCC', 'CCA', 'CCG'],                   # Pro
    'S': ['TCT', 'TCC', 'TCA', 'TCG', 'AGT', 'AGC'],     # Ser
    'T': ['ACT', 'ACC', 'ACA', 'ACG'],                   # Thr
    'W': ['TGG', 'TGA'],                                 # Trp (mitochondria TGA→Trp)
    'Y': ['TAT', 'TAC'],                                 # Tyr
    'V': ['GTT', 'GTC', 'GTA', 'GTG'],                   # Val
    '*': ['TAA', 'TAG', 'AGA', 'AGG'],                   # Mitochondria stop (note: TGA is Trp, not stop)
}

        # Compile regex patterns
        self._compile_patterns()

    def _compile_patterns(self):
        """Compile all regex patterns"""
        # Amino acid pattern (three-letter or single-letter)
        # Three-letter: uppercase+2lowercase or uppercase+2uppercase
        # Single-letter: single uppercase letter or *
        aa_pattern = r'[A-Z][a-z]{2}|[A-Z][A-Z]{2}|[A-Z*]'

        # Position pattern: optional amino acid + number
        pos_pattern_with_aa = rf'({aa_pattern})(\d+)'
        pos_pattern_wo_aa = rf'(\d+)'

        # Range pattern: two positions
        range_pattern_with_aa = rf'{pos_pattern_with_aa}_{pos_pattern_with_aa}'
        range_pattern_mixed1 = rf'{pos_pattern_with_aa}_{pos_pattern_wo_aa}'
        range_pattern_mixed2 = rf'{pos_pattern_wo_aa}_{pos_pattern_with_aa}'
        range_pattern_wo_aa = rf'{pos_pattern_wo_aa}_{pos_pattern_wo_aa}'

        # Insertion sequence pattern - match any amino acid sequence
        ins_seq_pattern = r'([A-Za-z*]+)'

        # Frameshift mutation patterns
        # Pattern 1: reference amino acid, mutated amino acid, and termination position (e.g., Glu152ArgfsX17)
        fs_pattern_full = rf'^({aa_pattern})(\d+)({aa_pattern})fs(?:X|Ter)(\d+)$'
        # Pattern 2: reference and mutated amino acids, no termination position (e.g., Glu152Argfs)
        fs_pattern_no_ter = rf'^({aa_pattern})(\d+)({aa_pattern})fs$'
        # Pattern 3: only reference amino acid and termination position (e.g., Lys13642fs)
        fs_pattern_ref_only = rf'^({aa_pattern})(\d+)fs(?:X|Ter)?(\d*)$'
        # Pattern 4: only position (e.g., 45fs or G45fs)
        fs_pattern_pos_only = rf'^({aa_pattern})?(\d+)fs$'

        # Synonymous mutation patterns
        # Pattern 1: three-letter amino acid + position + =
        synonymous_pattern_with_aa = rf'^({aa_pattern})(\d+)=$'
        # Pattern 2: single-letter amino acid + position + =
        synonymous_pattern_single_letter = rf'^([A-Z])(\d+)=$'

        # New: single amino acid insertion pattern (e.g., Gln480ins or 480ins)
        single_ins_with_aa = rf'^({aa_pattern})(\d+)ins$'
        single_ins_wo_aa = rf'^(\d+)ins$'

        # Build all possible patterns
        self.patterns = {
            # Single deletion (with amino acid)
            'single_del_with_aa': re.compile(rf'^{pos_pattern_with_aa}del$'),
            # Single deletion (without amino acid)
            'single_del_wo_aa': re.compile(rf'^{pos_pattern_wo_aa}del$'),
            # Range deletion (both with amino acid)
            'range_del_with_aa': re.compile(rf'^{range_pattern_with_aa}del$'),
            # Range deletion (mixed)
            'range_del_mixed1': re.compile(rf'^{range_pattern_mixed1}del$'),
            'range_del_mixed2': re.compile(rf'^{range_pattern_mixed2}del$'),
            # Range deletion (both without amino acid)
            'range_del_wo_aa': re.compile(rf'^{range_pattern_wo_aa}del$'),

            # Single duplication (with amino acid)
            'single_dup_with_aa': re.compile(rf'^{pos_pattern_with_aa}dup$'),
            # Single duplication (without amino acid)
            'single_dup_wo_aa': re.compile(rf'^{pos_pattern_wo_aa}dup$'),
            # Range duplication (both with amino acid)
            'range_dup_with_aa': re.compile(rf'^{range_pattern_with_aa}dup$'),
            # Range duplication (mixed)
            'range_dup_mixed1': re.compile(rf'^{range_pattern_mixed1}dup$'),
            'range_dup_mixed2': re.compile(rf'^{range_pattern_mixed2}dup$'),
            # Range duplication (both without amino acid)
            'range_dup_wo_aa': re.compile(rf'^{range_pattern_wo_aa}dup$'),

            # Insertion (both with amino acid)
            'ins_with_aa': re.compile(rf'^{range_pattern_with_aa}ins{ins_seq_pattern}$'),
            # Insertion (mixed)
            'ins_mixed1': re.compile(rf'^{range_pattern_mixed1}ins{ins_seq_pattern}$'),
            'ins_mixed2': re.compile(rf'^{range_pattern_mixed2}ins{ins_seq_pattern}$'),
            # Insertion (both without amino acid)
            'ins_wo_aa': re.compile(rf'^{range_pattern_wo_aa}ins{ins_seq_pattern}$'),

            # New: single amino acid insertion
            'single_ins_with_aa': re.compile(single_ins_with_aa),
            'single_ins_wo_aa': re.compile(single_ins_wo_aa),

            # Delins - single (with amino acid)
            'single_delins_with_aa': re.compile(rf'^{pos_pattern_with_aa}delins{ins_seq_pattern}$'),
            # Delins - single (without amino acid)
            'single_delins_wo_aa': re.compile(rf'^{pos_pattern_wo_aa}delins{ins_seq_pattern}$'),
            # Delins - range (both with amino acid)
            'range_delins_with_aa': re.compile(rf'^{range_pattern_with_aa}delins{ins_seq_pattern}$'),
            # Delins - range (mixed)
            'range_delins_mixed1': re.compile(rf'^{range_pattern_mixed1}delins{ins_seq_pattern}$'),
            'range_delins_mixed2': re.compile(rf'^{range_pattern_mixed2}delins{ins_seq_pattern}$'),
            # Delins - range (both without amino acid)
            'range_delins_wo_aa': re.compile(rf'^{range_pattern_wo_aa}delins{ins_seq_pattern}$'),

            # Frameshift mutation patterns
            'fs_full': re.compile(fs_pattern_full),
            'fs_no_ter': re.compile(fs_pattern_no_ter),
            'fs_ref_only': re.compile(fs_pattern_ref_only),
            'fs_pos_only': re.compile(fs_pattern_pos_only),

            # Synonymous mutation patterns
            'synonymous_with_aa': re.compile(synonymous_pattern_with_aa),
            'synonymous_single_letter': re.compile(synonymous_pattern_single_letter),
        }

    def convert_to_three_letter(self, aa_str: str) -> str:
        """Convert amino acid representation to three-letter format"""
        if not aa_str:
            return None

        # If it is a stop codon
        if aa_str == '*' or aa_str.upper() == 'TER':
            return 'Ter'

        # If single-letter
        if len(aa_str) == 1 and aa_str.isalpha():
            return self.aa_map.get(aa_str.upper(), aa_str)

        # If all uppercase, could be three-letter abbreviation
        if len(aa_str) == 3 and aa_str.isupper():
            # Try to convert to standard format
            for key, value in self.aa_map.items():
                if value.upper() == aa_str.upper():
                    return value
            # If not found, keep original but adjust case
            return aa_str[0].upper() + aa_str[1:].lower()

        # If standard three-letter format (first letter uppercase, rest lowercase)
        if len(aa_str) == 3 and aa_str[0].isupper() and aa_str[1:].islower():
            return aa_str

        # Default return original string
        return aa_str

    def extract_position_info(self, match, pattern_name: str) -> tuple:
        """Extract position information from match"""
        groups = [g for g in match.groups() if g is not None]

        # Determine how to parse based on pattern name
        if 'single' in pattern_name and 'ins' not in pattern_name:
            # Single pattern: (aa?, pos) or (aa, pos)
            if 'with_aa' in pattern_name:
                aa, pos = groups[0], groups[1]
                return int(pos), int(pos), [self.convert_to_three_letter(aa)]
            else:  # wo_aa
                pos = groups[0]
                return int(pos), int(pos), [None]

        elif 'range' in pattern_name or 'ins' in pattern_name or 'delins' in pattern_name:
            # Range pattern
            if 'with_aa' in pattern_name:
                aa1, pos1, aa2, pos2 = groups[0], groups[1], groups[2], groups[3]
                start_pos = int(pos1)
                end_pos = int(pos2)
                ref_aas = [
                    self.convert_to_three_letter(aa1) if aa1 else None,
                    self.convert_to_three_letter(aa2) if aa2 else None
                ]
                return start_pos, end_pos, ref_aas

            elif 'mixed1' in pattern_name:
                aa1, pos1, pos2 = groups[0], groups[1], groups[2]
                start_pos = int(pos1)
                end_pos = int(pos2)
                ref_aas = [self.convert_to_three_letter(aa1), None]
                return start_pos, end_pos, ref_aas

            elif 'mixed2' in pattern_name:
                pos1, aa2, pos2 = groups[0], groups[1], groups[2]
                start_pos = int(pos1)
                end_pos = int(pos2)
                ref_aas = [None, self.convert_to_three_letter(aa2)]
                return start_pos, end_pos, ref_aas

            else:  # wo_aa
                pos1, pos2 = groups[0], groups[1]
                start_pos = int(pos1)
                end_pos = int(pos2)
                return start_pos, end_pos, [None, None]

        return None, None, []

    def parse_inserted_sequence(self, seq_str: str) -> List[str]:
        """Parse inserted amino acid sequence"""
        result = []

        # Special handling: if all uppercase and length is multiple of 3, may be three-letter abbreviations
        if seq_str.isupper() and len(seq_str) % 3 == 0:
            for i in range(0, len(seq_str), 3):
                result.append(self.convert_to_three_letter(seq_str[i:i + 3]))
            return result

        # Otherwise try mixed parsing
        i = 0
        while i < len(seq_str):
            # Try matching three-letter amino acid (standard format: uppercase+2lowercase)
            if i + 3 <= len(seq_str) and seq_str[i].isupper() and seq_str[i + 1:i + 3].islower():
                result.append(self.convert_to_three_letter(seq_str[i:i + 3]))
                i += 3
            # Try matching all-uppercase three-letter
            elif i + 3 <= len(seq_str) and seq_str[i:i + 3].isupper():
                result.append(self.convert_to_three_letter(seq_str[i:i + 3]))
                i += 3
            # Try matching single letter
            elif seq_str[i].isalpha() or seq_str[i] == '*':
                result.append(self.convert_to_three_letter(seq_str[i]))
                i += 1
            else:
                # Skip unrecognized characters
                i += 1

        return result

    def parse_variant(self, variant_str: str) -> ProteinVariant:
        """Parse protein variant string"""
        variant_str = variant_str.strip()

        # Allow input with "p." prefix, strip it for regex processing (keep original string record)
        if variant_str.startswith('p.'):
            raw = variant_str
            variant_str = variant_str[2:]
        else:
            raw = variant_str

        # First try matching synonymous mutation pattern (match first due to simple = sign)
        syn_result = self._try_parse_synonymous(variant_str)
        if syn_result:
            syn_result.original_string = raw
            return syn_result

        # Then try matching frameshift mutation pattern
        fs_result = self._try_parse_frameshift(variant_str)
        if fs_result:
            fs_result.original_string = raw
            return fs_result

        # New: prioritize single amino acid insertion detection (e.g., Gln480ins)
        for single_ins_name in ['single_ins_with_aa', 'single_ins_wo_aa']:
            pattern = self.patterns.get(single_ins_name)
            if pattern:
                m = pattern.match(variant_str)
                if m:
                    parsed = self._parse_single_insertion(variant_str, m, single_ins_name)
                    parsed.original_string = raw
                    return parsed

        # Then try matching other patterns
        for pattern_name, pattern in self.patterns.items():
            # Skip already processed patterns
            if 'fs' in pattern_name or 'synonymous' in pattern_name or pattern_name.startswith('single_ins'):
                continue

            match = pattern.match(variant_str)
            if match:
                if 'delins' in pattern_name:
                    pv = self._parse_delins(variant_str, match, pattern_name)
                    pv.original_string = raw
                    return pv
                elif 'ins' in pattern_name and 'delins' not in pattern_name:
                    pv = self._parse_insertion(variant_str, match, pattern_name)
                    pv.original_string = raw
                    return pv
                elif 'del' in pattern_name and 'delins' not in pattern_name:
                    pv = self._parse_deletion(variant_str, match, pattern_name)
                    pv.original_string = raw
                    return pv
                elif 'dup' in pattern_name:
                    pv = self._parse_duplication(variant_str, match, pattern_name)
                    pv.original_string = raw
                    return pv

        raise ValueError(f"Cannot parse variant string: {variant_str}")

    def _try_parse_synonymous(self, variant_str: str) -> Optional[ProteinVariant]:
        """Try to parse synonymous mutation"""
        # First try matching three-letter amino acid format
        match = self.patterns['synonymous_with_aa'].match(variant_str)
        if match:
            aa, pos = match.groups()
            start_pos = int(pos)

            return ProteinVariant(
                variant_type=VariantType.SYNONYMOUS,
                original_string=variant_str,
                start_position=start_pos,
                end_position=start_pos,
                reference_aas=[self.convert_to_three_letter(aa)],
                is_synonymous=True
            )

        # Then try matching single-letter amino acid format
        match = self.patterns['synonymous_single_letter'].match(variant_str)
        if match:
            aa, pos = match.groups()
            start_pos = int(pos)

            return ProteinVariant(
                variant_type=VariantType.SYNONYMOUS,
                original_string=variant_str,
                start_position=start_pos,
                end_position=start_pos,
                reference_aas=[self.convert_to_three_letter(aa)],
                is_synonymous=True
            )

        return None

    def _try_parse_frameshift(self, variant_str: str) -> Optional[ProteinVariant]:
        """Try to parse frameshift mutation"""
        # Try matching various frameshift mutation patterns
        for pattern_name in ['fs_full', 'fs_no_ter', 'fs_ref_only', 'fs_pos_only']:
            pattern = self.patterns[pattern_name]
            match = pattern.match(variant_str)
            if match:
                return self._parse_frameshift(variant_str, match, pattern_name)
        return None

    def _parse_frameshift(self, variant_str: str, match, pattern_name: str) -> ProteinVariant:
        """Parse frameshift mutation"""
        groups = [g for g in match.groups() if g is not None]

        # Parse based on different patterns
        if pattern_name == 'fs_full':
            # Glu152ArgfsX17 format
            ref_aa, pos, alt_aa, ter_pos = groups[0], groups[1], groups[2], groups[3]
            start_pos = int(pos)
            termination_pos = int(ter_pos) if ter_pos else None

            return ProteinVariant(
                variant_type=VariantType.FRAMESHIFT,
                original_string=variant_str,
                start_position=start_pos,
                end_position=start_pos,
                reference_aas=[self.convert_to_three_letter(ref_aa)],
                altered_amino_acid=self.convert_to_three_letter(alt_aa),
                termination_position=termination_pos
            )

        elif pattern_name == 'fs_no_ter':
            # Glu152Argfs format
            ref_aa, pos, alt_aa = groups[0], groups[1], groups[2]
            start_pos = int(pos)

            return ProteinVariant(
                variant_type=VariantType.FRAMESHIFT,
                original_string=variant_str,
                start_position=start_pos,
                end_position=start_pos,
                reference_aas=[self.convert_to_three_letter(ref_aa)],
                altered_amino_acid=self.convert_to_three_letter(alt_aa)
            )

        elif pattern_name == 'fs_ref_only':
            # Lys13642fs or Lys13642fsX12 format
            ref_aa, pos = groups[0], groups[1]
            ter_pos = groups[2] if len(groups) > 2 else None
            start_pos = int(pos)
            termination_pos = int(ter_pos) if ter_pos else None

            return ProteinVariant(
                variant_type=VariantType.FRAMESHIFT,
                original_string=variant_str,
                start_position=start_pos,
                end_position=start_pos,
                reference_aas=[self.convert_to_three_letter(ref_aa)],
                termination_position=termination_pos
            )

        elif pattern_name == 'fs_pos_only':
            # 45fs or G45fs format
            ref_aa = groups[0] if len(groups) > 1 and groups[0] else None
            pos = groups[1] if len(groups) > 1 else groups[0]
            start_pos = int(pos)

            ref_aas = [self.convert_to_three_letter(ref_aa)] if ref_aa else []

            return ProteinVariant(
                variant_type=VariantType.FRAMESHIFT,
                original_string=variant_str,
                start_position=start_pos,
                end_position=start_pos,
                reference_aas=ref_aas
            )

        raise ValueError(f"Cannot parse frameshift mutation: {variant_str}")

    def _parse_deletion(self, variant_str: str, match, pattern_name: str) -> ProteinVariant:
        """Parse deletion variant"""
        start_pos, end_pos, ref_aas = self.extract_position_info(match, pattern_name)

        return ProteinVariant(
            variant_type=VariantType.DELETION,
            original_string=variant_str,
            start_position=start_pos,
            end_position=end_pos,
            reference_aas=ref_aas
        )

    def _parse_duplication(self, variant_str: str, match, pattern_name: str) -> ProteinVariant:
        """Parse duplication variant"""
        start_pos, end_pos, ref_aas = self.extract_position_info(match, pattern_name)

        return ProteinVariant(
            variant_type=VariantType.DUPLICATION,
            original_string=variant_str,
            start_position=start_pos,
            end_position=end_pos,
            reference_aas=ref_aas
        )

    def _parse_insertion(self, variant_str: str, match, pattern_name: str) -> ProteinVariant:
        """Parse insertion variant (range insertion, with insertion sequence)"""
        groups = [g for g in match.groups() if g is not None]

        # Extract position information
        start_pos, end_pos, ref_aas = self.extract_position_info(match, pattern_name)

        # Extract insertion sequence (always the last group)
        inserted_seq = groups[-1]
        inserted_aas = self.parse_inserted_sequence(inserted_seq)

        return ProteinVariant(
            variant_type=VariantType.INSERTION,
            original_string=variant_str,
            start_position=start_pos,
            end_position=end_pos,
            reference_aas=ref_aas,
            inserted_aas=inserted_aas
        )

    def _parse_single_insertion(self, variant_str: str, match, pattern_name: str) -> ProteinVariant:
        """Parse single amino acid insertion (e.g., Gln480ins or 480ins)

        Convention:
        - If pattern is single_ins_with_aa, group 1 is the inserted amino acid, group 2 is the position.
        - If pattern is single_ins_wo_aa, group 1 is the position, inserted amino acid is unknown.
        """
        groups = [g for g in match.groups() if g is not None]

        if pattern_name == 'single_ins_with_aa':
            aa, pos = groups[0], groups[1]
            start_pos = int(pos)
            inserted = [self.convert_to_three_letter(aa)]

            return ProteinVariant(
                variant_type=VariantType.INSERTION,
                original_string=variant_str,
                start_position=start_pos,
                end_position=start_pos,
                inserted_aas=inserted,
                reference_aas=[]
            )
        else:  # 'single_ins_wo_aa', only position, e.g., 480ins (inserted aa unknown)
            pos = groups[0]
            start_pos = int(pos)
            return ProteinVariant(
                variant_type=VariantType.INSERTION,
                original_string=variant_str,
                start_position=start_pos,
                end_position=start_pos,
                inserted_aas=[],
                reference_aas=[]
            )

    def _parse_delins(self, variant_str: str, match, pattern_name: str) -> ProteinVariant:
        """Parse deletion-insertion variant"""
        groups = [g for g in match.groups() if g is not None]

        # Extract position information
        start_pos, end_pos, ref_aas = self.extract_position_info(match, pattern_name)

        # Extract insertion sequence (always the last group)
        inserted_seq = groups[-1]
        inserted_aas = self.parse_inserted_sequence(inserted_seq)

        return ProteinVariant(
            variant_type=VariantType.DELINS,
            original_string=variant_str,
            start_position=start_pos,
            end_position=end_pos,
            reference_aas=ref_aas,
            inserted_aas=inserted_aas
        )

    def get_aa_codon_mapping(self, aa_three: str) -> List[str]:
        """Get possible codons for an amino acid"""
        if not aa_three:
            return []

        aa_three = self.convert_to_three_letter(aa_three)
        return self.aa_to_codons.get(aa_three, [])

    def predict_cdna_variants(self, protein_variant: ProteinVariant) -> List[Dict]:
        """Predict possible cDNA variants based on protein variant"""

        if protein_variant.variant_type == VariantType.DELETION:
            return self._predict_del_cdna(protein_variant)
        elif protein_variant.variant_type == VariantType.DUPLICATION:
            return self._predict_dup_cdna(protein_variant)
        elif protein_variant.variant_type == VariantType.INSERTION:
            return self._predict_ins_cdna(protein_variant)
        elif protein_variant.variant_type == VariantType.DELINS:
            return self._predict_delins_cdna(protein_variant)
        elif protein_variant.variant_type == VariantType.FRAMESHIFT:
            return self._predict_frameshift_cdna(protein_variant)
        elif protein_variant.variant_type == VariantType.SYNONYMOUS:
            return self._predict_synonymous_cdna(protein_variant)
        else:
            return []

    def _predict_del_cdna(self, variant: ProteinVariant) -> List[Dict]:
        """Predict cDNA form for deletion variant"""
        cdna_variants = []

        start_pos = variant.start_position
        end_pos = variant.end_position

        # Calculate cDNA positions (protein position × 3)
        cdna_start = (start_pos - 1) * 3 + 1
        cdna_end = end_pos * 3

        # Calculate deleted base count
        deleted_length = cdna_end - cdna_start + 1

        cdna_variants.append({
            'type': 'deletion',
            'start_position': cdna_start,
            'end_position': cdna_end,
            'deleted_length': deleted_length,
            'description': f"c.{cdna_start}_{cdna_end}del"
        })

        return cdna_variants

    def _predict_dup_cdna(self, variant: ProteinVariant) -> List[Dict]:
        """Predict cDNA form for duplication variant"""
        cdna_variants = []

        start_pos = variant.start_position
        end_pos = variant.end_position

        # Calculate cDNA positions
        cdna_start = (start_pos - 1) * 3 + 1
        cdna_end = end_pos * 3

        # Calculate duplicated base count
        duplicated_length = cdna_end - cdna_start + 1

        cdna_variants.append({
            'type': 'duplication',
            'start_position': cdna_start,
            'end_position': cdna_end,
            'duplicated_length': duplicated_length,
            'description': f"c.{cdna_start}_{cdna_end}dup"
        })

        return cdna_variants

    def _predict_ins_cdna(self, variant: ProteinVariant) -> List[Dict]:
        """Predict cDNA form for insertion variant"""
        cdna_variants = []

        # If no inserted amino acids specified, cannot predict specific codons, but can still give position form
        if not variant.inserted_aas:
            insertion_pos = variant.end_position * 3
            cdna_variants.append({
                'type': 'insertion_unknown_aa',
                'position': insertion_pos,
                'description': f"c.{insertion_pos}_{insertion_pos + 1}ins<aa> (inserted amino acids unknown)"
            })
            return cdna_variants

        # Get all possible codon combinations
        codon_combinations = self._get_all_codon_combinations(variant.inserted_aas)

        for codon_seq in codon_combinations:
            inserted_bases = ''.join(codon_seq)

            # Insertion position is between two codons (insert after residue end_position)
            insertion_pos = variant.end_position * 3  # Insert after end_position

            # Include both amino acid three-letter and corresponding codons
            aa_label = ''.join(variant.inserted_aas)

            cdna_variants.append({
                'type': 'insertion',
                'position': insertion_pos,
                'inserted_bases': inserted_bases,
                'inserted_length': len(inserted_bases),
                'aa_label': aa_label,
                'description': f"c.{insertion_pos}_{insertion_pos + 1}ins{inserted_bases}",
                'hgvs': f"c.{insertion_pos}_{insertion_pos + 1}ins{inserted_bases}"
            })

        return cdna_variants

    def _predict_delins_cdna(self, variant: ProteinVariant) -> List[Dict]:
        """Predict cDNA form for deletion-insertion variant"""
        if not variant.inserted_aas:
            return []

        cdna_variants = []

        # Calculate cDNA positions
        cdna_start = (variant.start_position - 1) * 3 + 1
        cdna_end = variant.end_position * 3

        # Calculate deleted base count
        deleted_length = cdna_end - cdna_start + 1

        # Get all possible codon combinations
        codon_combinations = self._get_all_codon_combinations(variant.inserted_aas)

        for codon_seq in codon_combinations:
            inserted_bases = ''.join(codon_seq)

            cdna_variants.append({
                'type': 'delins',
                'start_position': cdna_start,
                'end_position': cdna_end,
                'deleted_length': deleted_length,
                'inserted_bases': inserted_bases,
                'inserted_length': len(inserted_bases),
                'description': f"c.{cdna_start}_{cdna_end}delins{inserted_bases}"
            })

        return cdna_variants

    def _predict_frameshift_cdna(self, variant: ProteinVariant) -> List[Dict]:
        """Predict cDNA form for frameshift mutation"""
        cdna_variants = []

        # Frameshift mutation is usually caused by single base insertion or deletion
        # Calculate cDNA start position
        cdna_position = (variant.start_position - 1) * 3 + 1

        # Frameshift mutations are usually described as 1-2 base insertion or deletion at a specific position
        # Since we don't know the exact type, provide several possibilities

        # Possibility 1: Single base deletion
        cdna_variants.append({
            'type': 'frameshift_deletion',
            'position': cdna_position,
            'deleted_length': 1,
            'description': f"c.{cdna_position}del (frameshift, single base deletion)"
        })

        # Possibility 2: Two base deletion
        cdna_variants.append({
            'type': 'frameshift_deletion',
            'position': cdna_position,
            'deleted_length': 2,
            'description': f"c.{cdna_position}_{cdna_position + 1}del (frameshift, double base deletion)"
        })

        # Possibility 3: Single base insertion
        cdna_variants.append({
            'type': 'frameshift_insertion',
            'position': cdna_position,
            'inserted_length': 1,
            'description': f"c.{cdna_position}_{cdna_position + 1}insN (frameshift, single base insertion)"
        })

        return cdna_variants

    def _predict_synonymous_cdna(self, variant: ProteinVariant) -> List[Dict]:
        """Predict cDNA form for synonymous mutation"""
        cdna_variants = []

        if not variant.reference_aas or not variant.reference_aas[0]:
            return cdna_variants

        # Calculate cDNA position range
        cdna_start_position = (variant.start_position - 1) * 3 + 1
        reference_aa = variant.reference_aas[0]

        # Get all possible codons for this amino acid
        all_codons = self.get_aa_codon_mapping(reference_aa)

        if len(all_codons) <= 1:
            # If only one codon, cannot produce synonymous mutation
            cdna_variants.append({
                'type': 'synonymous_no_change',
                'description': f"Synonymous mutation, but {reference_aa} has only one codon, cannot produce silent mutation"
            })
            return cdna_variants

        # Based on the example of Tyrosine (Tyr/Y), generate possible cDNA changes
        # Tyr codons: TAT, TAC
        # For Tyr1139, cDNA position: 3415-3417 (if 1139 is the amino acid position)
        # Possible synonymous mutation: c.3417T>C (TAT>TAC)

        # For the given amino acid, generate all possible single-base synonymous substitutions
        for original_codon in all_codons:
            # For each codon position, try all possible base changes
            for pos in range(3):
                original_base = original_codon[pos]
                cdna_position = cdna_start_position + pos

                # Possible base changes
                for new_base in ['A', 'T', 'C', 'G']:
                    if new_base == original_base:
                        continue

                    # Build new codon
                    new_codon = original_codon[:pos] + new_base + original_codon[pos + 1:]

                    # Check if new codon encodes the same amino acid
                    if any(new_codon in codons for aa, codons in self.aa_to_codons.items() if aa == reference_aa):
                        # Generate HGVS standard format: c.position reference_base>new_base
                        hgvs_format = f"c.{cdna_position}{original_base}>{new_base}"

                        cdna_variants.append({
                            'type': 'synonymous_snv',
                            'position': cdna_position,
                            'original_base': original_base,
                            'new_base': new_base,
                            'original_codon': original_codon,
                            'new_codon': new_codon,
                            'description': hgvs_format,
                            'hgvs_standard': hgvs_format
                        })

        # Deduplicate (based on position and base change)
        unique_variants = []
        seen = set()
        for var in cdna_variants:
            key = (var['position'], var['original_base'], var['new_base'])
            if key not in seen:
                seen.add(key)
                unique_variants.append(var)

        # Limit number of results if too many
        max_variants = 20
        if len(unique_variants) > max_variants:
            unique_variants = unique_variants[:max_variants]
            unique_variants.append({
                'type': 'info',
                'description': f"More possibilities not shown (total {len(cdna_variants)})"
            })

        return unique_variants

    def _get_all_codon_combinations(self, amino_acids: List[str]) -> List[List[str]]:
        """Get all possible codon combinations for an amino acid sequence"""
        if not amino_acids:
            return []

        # Initialize combination list
        combinations = [[]]

        for aa in amino_acids:
            aa_three = self.convert_to_three_letter(aa)
            codons = self.aa_to_codons.get(aa_three, ['???'])

            new_combinations = []
            for combo in combinations:
                for codon in codons:
                    new_combinations.append(combo + [codon])

            combinations = new_combinations

        return combinations

    def process_variants_to_json(self, variant_strings: List[str]) -> List[Dict]:
        """Process multiple variant strings and save as JSON file"""
        results = []

        for variant_str in variant_strings:
            try:
                parsed = self.parse_variant(variant_str)

                # Convert to dictionary format
                variant_dict = parsed.to_dict()

                # Add cDNA predictions
                cdna_predictions = self.predict_cdna_variants(parsed)
                variant_dict['cdna_predictions'] = cdna_predictions

                results.append(variant_dict)
                print(f"\u2713 Successfully parsed: {variant_str}")

            except Exception as e:
                print(f"\u2717 Failed to parse {variant_str}: {str(e)}")
                results.append({
                    'original_string': variant_str,
                    'error': str(e),
                    'parsed': False
                })


        return results



# Usage example
def main():
    parser = ProteinVariantParser()

    # Test variant strings
    test_variants = [
        # Test synonymous mutation
        # "Tyr1139=",
        # "T1139=",
        # # More test cases
        # "Val7del",
        # "Lys23_Val25del",
        # "M757_G760del",
        # "Val7dup",
        # "Lys23_Val25dup",
        # "M757_G760dup",
        # "Pro46_Asn47insSerSerTer",
        # "P46_A47insSST",
        # "Asn47delinsSerSerTer",
        # "Glu125_Ala132delinsGlyLeuHisArgPheIleValLeu",
        # "Cys123del",
        # "R456_G789del",
        # "Ala9dup",
        # "Met1_Ser5dup",
        # "Gln23_Gln25insHis",
        # "T45_V47insKKK",
        # "Ser88delinsCys",
        # "Lys13642fs",
        # # More synonymous mutation tests
        # "Ala100=",
        # "A100=",
        # "Met1=",
        "Ter123=",
    ]

    # Process all variants and save as JSON
    results = parser.process_variants_to_json(test_variants, 'protein_variants.json')

    # Example: Get amino acid to codon mapping
    print("\nAmino acid to codon mapping example:")
    test_aas = ['Ala', 'Val', 'Ter', 'S', 'Ser', 'A', 'Cys']
    for aa in test_aas:
        codons = parser.get_aa_codon_mapping(aa)
        print(f"{aa}: {codons}")

    # Example: Parse single variant and predict cDNA form
    print("\nSingle variant parsing example (synonymous mutation):")
    test_variant = "Tyr1139="
    try:
        parsed = parser.parse_variant(test_variant)
        print(f"Original: {test_variant}")
        print(f"Parse result:")
        print(json.dumps(parsed.to_dict(), indent=2, ensure_ascii=False))

        cdna_predictions = parser.predict_cdna_variants(parsed)
        print(f"\ncDNA predictions (first 5):")
        for i, pred in enumerate(cdna_predictions[:5]):
            print(f"  {i + 1}. {pred.get('description', 'N/A')}")

        if len(cdna_predictions) > 5:
            print(f"  ... {len(cdna_predictions) - 5} more possibilities")
    except Exception as e:
        print(f"Parse failed: {str(e)}")

    # Show complete JSON structure of first result
    if results and results[0].get('parsed', True):
        print(f"\nComplete JSON structure of first result:")
        print(json.dumps(results[0], indent=2, ensure_ascii=False))

    # Show summary of all parsed results
    print("\nVariant parsing summary:")
    for i, result in enumerate(results):
        if result.get('parsed', True):
            var_type = result.get('variant_type', 'unknown')
            original = result.get('original_string', 'N/A')
            is_syn = result.get('is_synonymous', False)
            syn_info = " (synonymous)" if is_syn else ""
            print(f"{i + 1}. {original} -> {var_type}{syn_info}")


if __name__ == "__main__":
    main()
