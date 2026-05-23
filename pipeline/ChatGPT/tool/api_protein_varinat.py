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
    FRAMESHIFT = "fs"  # 新增移码突变类型
    SYNONYMOUS = "synonymous"  # 新增同义突变类型


@dataclass
class ProteinVariant:
    variant_type: VariantType
    original_string: str
    start_position: Optional[int] = None
    end_position: Optional[int] = None
    reference_aas: List[str] = None
    inserted_aas: List[str] = None
    # 新增字段用于移码突变
    altered_amino_acid: Optional[str] = None  # 突变后的氨基酸 (如 Arg in Glu152ArgfsX17)
    termination_position: Optional[int] = None  # X后面的数字 (如 17 in Glu152ArgfsX17)
    # 新增字段用于同义突变
    is_synonymous: bool = False  # 标记是否为同义突变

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
    # 新增字段用于移码突变
    altered_amino_acid: Optional[str] = None  # 突变后的氨基酸 (如 Arg in Glu152ArgfsX17)
    termination_position: Optional[int] = None  # X后面的数字 (如 17 in Glu152ArgfsX17)
    # 新增字段用于同义突变
    is_synonymous: bool = False  # 标记是否为同义突变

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
    """蛋白质变异解析器

    新增功能：解析像 `p.Gln480ins`、`Gln480ins` 这种单个氨基酸插入（在指定残基后插入该氨基酸），并可预测对应的 cDNA 形式（例如 c.1440_1441insCAA / c.1440_1441insCAG）。
    """

    def __init__(self, chrom):
        # 单字母到三字母氨基酸映射
        self.aa_map = {
            'A': 'Ala', 'R': 'Arg', 'N': 'Asn', 'D': 'Asp', 'C': 'Cys',
            'Q': 'Gln', 'E': 'Glu', 'G': 'Gly', 'H': 'His', 'I': 'Ile',
            'L': 'Leu', 'K': 'Lys', 'M': 'Met', 'F': 'Phe', 'P': 'Pro',
            'S': 'Ser', 'T': 'Thr', 'W': 'Trp', 'Y': 'Tyr', 'V': 'Val',
            '*': 'Ter', 'X': 'Ter', 'Ter': 'Ter'
        }

        # 三字母到单字母反向映射
        self.aa_reverse_map = {v: k for k, v in self.aa_map.items()}
        if chrom != "MT":
            # 三字母氨基酸到密码子映射 (标准遗传密码)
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
            # 保持原始行为（使用用户原始映射），不在此更改
            self.aa_to_codons = {
    'A': ['GCT', 'GCC', 'GCA', 'GCG'],                   # Ala
    'R': ['CGT', 'CGC', 'CGA', 'CGG'],                   # Arg（注意：线粒体中 AGA/AGG 是终止，不属于 Arg）
    'N': ['AAT', 'AAC'],                                 # Asn
    'D': ['GAT', 'GAC'],                                 # Asp
    'C': ['TGT', 'TGC'],                                 # Cys
    'E': ['GAA', 'GAG'],                                 # Glu
    'Q': ['CAA', 'CAG'],                                 # Gln
    'G': ['GGT', 'GGC', 'GGA', 'GGG'],                   # Gly
    'H': ['CAT', 'CAC'],                                 # His
    'I': ['ATT', 'ATC'],                                 # Ile（线粒体 ATA→Met，不属于 Ile）
    'L': ['TTA', 'TTG', 'CTT', 'CTC', 'CTA', 'CTG'],     # Leu
    'K': ['AAA', 'AAG'],                                 # Lys
    'M': ['ATG', 'ATA'],                                 # Met（线粒体 ATA→Met）
    'F': ['TTT', 'TTC'],                                 # Phe
    'P': ['CCT', 'CCC', 'CCA', 'CCG'],                   # Pro
    'S': ['TCT', 'TCC', 'TCA', 'TCG', 'AGT', 'AGC'],     # Ser
    'T': ['ACT', 'ACC', 'ACA', 'ACG'],                   # Thr
    'W': ['TGG', 'TGA'],                                 # Trp（线粒体 TGA→Trp）
    'Y': ['TAT', 'TAC'],                                 # Tyr
    'V': ['GTT', 'GTC', 'GTA', 'GTG'],                   # Val
    '*': ['TAA', 'TAG', 'AGA', 'AGG'],                   # 线粒体终止（注意：TGA 属于 Trp，不是终止）
}

        # 编译正则表达式模式
        self._compile_patterns()

    def _compile_patterns(self):
        """编译所有正则表达式模式"""
        # 氨基酸模式 (三字母或单字母)
        # 三字母: 大写+2小写 或 大写+2大写
        # 单字母: 单个大写字母或*
        aa_pattern = r'[A-Z][a-z]{2}|[A-Z][A-Z]{2}|[A-Z*]'

        # 位置模式: 可选氨基酸 + 数字
        pos_pattern_with_aa = rf'({aa_pattern})(\d+)'
        pos_pattern_wo_aa = rf'(\d+)'

        # 范围模式: 两个位置
        range_pattern_with_aa = rf'{pos_pattern_with_aa}_{pos_pattern_with_aa}'
        range_pattern_mixed1 = rf'{pos_pattern_with_aa}_{pos_pattern_wo_aa}'
        range_pattern_mixed2 = rf'{pos_pattern_wo_aa}_{pos_pattern_with_aa}'
        range_pattern_wo_aa = rf'{pos_pattern_wo_aa}_{pos_pattern_wo_aa}'

        # 插入序列模式 - 匹配任意氨基酸序列
        ins_seq_pattern = r'([A-Za-z*]+)'

        # 移码突变模式
        # 模式1: 有参考氨基酸、突变氨基酸和终止位置 (如 Glu152ArgfsX17)
        fs_pattern_full = rf'^({aa_pattern})(\d+)({aa_pattern})fs(?:X|Ter)(\d+)$'
        # 模式2: 有参考氨基酸和突变氨基酸，但没有终止位置 (如 Glu152Argfs)
        fs_pattern_no_ter = rf'^({aa_pattern})(\d+)({aa_pattern})fs$'
        # 模式3: 只有参考氨基酸和终止位置 (如 Lys13642fs)
        fs_pattern_ref_only = rf'^({aa_pattern})(\d+)fs(?:X|Ter)?(\d*)$'
        # 模式4: 只有位置 (如 45fs 或 G45fs)
        fs_pattern_pos_only = rf'^({aa_pattern})?(\d+)fs$'

        # 同义突变模式
        # 模式1: 三字母氨基酸 + 位置 + =
        synonymous_pattern_with_aa = rf'^({aa_pattern})(\d+)=$'
        # 模式2: 单字母氨基酸 + 位置 + =
        synonymous_pattern_single_letter = rf'^([A-Z])(\d+)=$'

        # 新增：单个氨基酸插入模式（如 Gln480ins 或 480ins）
        single_ins_with_aa = rf'^({aa_pattern})(\d+)ins$'
        single_ins_wo_aa = rf'^(\d+)ins$'

        # 构建所有可能的模式
        self.patterns = {
            # 单点删除 (有氨基酸)
            'single_del_with_aa': re.compile(rf'^{pos_pattern_with_aa}del$'),
            # 单点删除 (无氨基酸)
            'single_del_wo_aa': re.compile(rf'^{pos_pattern_wo_aa}del$'),
            # 范围删除 (都有氨基酸)
            'range_del_with_aa': re.compile(rf'^{range_pattern_with_aa}del$'),
            # 范围删除 (混合)
            'range_del_mixed1': re.compile(rf'^{range_pattern_mixed1}del$'),
            'range_del_mixed2': re.compile(rf'^{range_pattern_mixed2}del$'),
            # 范围删除 (都无氨基酸)
            'range_del_wo_aa': re.compile(rf'^{range_pattern_wo_aa}del$'),

            # 单点重复 (有氨基酸)
            'single_dup_with_aa': re.compile(rf'^{pos_pattern_with_aa}dup$'),
            # 单点重复 (无氨基酸)
            'single_dup_wo_aa': re.compile(rf'^{pos_pattern_wo_aa}dup$'),
            # 范围重复 (都有氨基酸)
            'range_dup_with_aa': re.compile(rf'^{range_pattern_with_aa}dup$'),
            # 范围重复 (混合)
            'range_dup_mixed1': re.compile(rf'^{range_pattern_mixed1}dup$'),
            'range_dup_mixed2': re.compile(rf'^{range_pattern_mixed2}dup$'),
            # 范围重复 (都无氨基酸)
            'range_dup_wo_aa': re.compile(rf'^{range_pattern_wo_aa}dup$'),

            # 插入 (都有氨基酸)
            'ins_with_aa': re.compile(rf'^{range_pattern_with_aa}ins{ins_seq_pattern}$'),
            # 插入 (混合)
            'ins_mixed1': re.compile(rf'^{range_pattern_mixed1}ins{ins_seq_pattern}$'),
            'ins_mixed2': re.compile(rf'^{range_pattern_mixed2}ins{ins_seq_pattern}$'),
            # 插入 (都无氨基酸)
            'ins_wo_aa': re.compile(rf'^{range_pattern_wo_aa}ins{ins_seq_pattern}$'),

            # 新增：单个氨基酸插入
            'single_ins_with_aa': re.compile(single_ins_with_aa),
            'single_ins_wo_aa': re.compile(single_ins_wo_aa),

            # 删除插入 - 单点 (有氨基酸)
            'single_delins_with_aa': re.compile(rf'^{pos_pattern_with_aa}delins{ins_seq_pattern}$'),
            # 删除插入 - 单点 (无氨基酸)
            'single_delins_wo_aa': re.compile(rf'^{pos_pattern_wo_aa}delins{ins_seq_pattern}$'),
            # 删除插入 - 范围 (都有氨基酸)
            'range_delins_with_aa': re.compile(rf'^{range_pattern_with_aa}delins{ins_seq_pattern}$'),
            # 删除插入 - 范围 (混合)
            'range_delins_mixed1': re.compile(rf'^{range_pattern_mixed1}delins{ins_seq_pattern}$'),
            'range_delins_mixed2': re.compile(rf'^{range_pattern_mixed2}delins{ins_seq_pattern}$'),
            # 删除插入 - 范围 (都无氨基酸)
            'range_delins_wo_aa': re.compile(rf'^{range_pattern_wo_aa}delins{ins_seq_pattern}$'),

            # 移码突变模式
            'fs_full': re.compile(fs_pattern_full),
            'fs_no_ter': re.compile(fs_pattern_no_ter),
            'fs_ref_only': re.compile(fs_pattern_ref_only),
            'fs_pos_only': re.compile(fs_pattern_pos_only),

            # 同义突变模式
            'synonymous_with_aa': re.compile(synonymous_pattern_with_aa),
            'synonymous_single_letter': re.compile(synonymous_pattern_single_letter),
        }

    def convert_to_three_letter(self, aa_str: str) -> str:
        """将氨基酸表示转换为三字母格式"""
        if not aa_str:
            return None

        # 如果是终止密码子
        if aa_str == '*' or aa_str.upper() == 'TER':
            return 'Ter'

        # 如果是单字母
        if len(aa_str) == 1 and aa_str.isalpha():
            return self.aa_map.get(aa_str.upper(), aa_str)

        # 如果全部大写，可能是三字母缩写
        if len(aa_str) == 3 and aa_str.isupper():
            # 尝试转换为标准格式
            for key, value in self.aa_map.items():
                if value.upper() == aa_str.upper():
                    return value
            # 如果没找到，保持原样但调整大小写
            return aa_str[0].upper() + aa_str[1:].lower()

        # 如果是标准三字母格式 (首字母大写，后两个小写)
        if len(aa_str) == 3 and aa_str[0].isupper() and aa_str[1:].islower():
            return aa_str

        # 默认返回原字符串
        return aa_str

    def extract_position_info(self, match, pattern_name: str) -> tuple:
        """从匹配中提取位置信息"""
        groups = [g for g in match.groups() if g is not None]

        # 根据模式名称确定如何解析
        if 'single' in pattern_name and 'ins' not in pattern_name:
            # 单点模式: (aa?, pos) 或 (aa, pos)
            if 'with_aa' in pattern_name:
                aa, pos = groups[0], groups[1]
                return int(pos), int(pos), [self.convert_to_three_letter(aa)]
            else:  # wo_aa
                pos = groups[0]
                return int(pos), int(pos), [None]

        elif 'range' in pattern_name or 'ins' in pattern_name or 'delins' in pattern_name:
            # 范围模式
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
        """解析插入的氨基酸序列"""
        result = []

        # 特殊处理：如果是全部大写且长度为3的倍数，可能是三字母缩写
        if seq_str.isupper() and len(seq_str) % 3 == 0:
            for i in range(0, len(seq_str), 3):
                result.append(self.convert_to_three_letter(seq_str[i:i + 3]))
            return result

        # 否则尝试混合解析
        i = 0
        while i < len(seq_str):
            # 尝试匹配三字母氨基酸 (标准格式: 大写+2小写)
            if i + 3 <= len(seq_str) and seq_str[i].isupper() and seq_str[i + 1:i + 3].islower():
                result.append(self.convert_to_three_letter(seq_str[i:i + 3]))
                i += 3
            # 尝试匹配三字母全部大写
            elif i + 3 <= len(seq_str) and seq_str[i:i + 3].isupper():
                result.append(self.convert_to_three_letter(seq_str[i:i + 3]))
                i += 3
            # 尝试匹配单字母
            elif seq_str[i].isalpha() or seq_str[i] == '*':
                result.append(self.convert_to_three_letter(seq_str[i]))
                i += 1
            else:
                # 跳过无法识别的字符
                i += 1

        return result

    def parse_variant(self, variant_str: str) -> ProteinVariant:
        """解析蛋白质变异字符串"""
        variant_str = variant_str.strip()

        # 允许输入带 "p." 前缀，去掉它以便正则处理（保持对原始字符串记录）
        if variant_str.startswith('p.'):
            raw = variant_str
            variant_str = variant_str[2:]
        else:
            raw = variant_str

        # 首先尝试匹配同义突变模式（由于等号比较简单，先匹配）
        syn_result = self._try_parse_synonymous(variant_str)
        if syn_result:
            syn_result.original_string = raw
            return syn_result

        # 然后尝试匹配移码突变模式
        fs_result = self._try_parse_frameshift(variant_str)
        if fs_result:
            fs_result.original_string = raw
            return fs_result

        # 新增：优先检测单个氨基酸插入（如 Gln480ins）
        for single_ins_name in ['single_ins_with_aa', 'single_ins_wo_aa']:
            pattern = self.patterns.get(single_ins_name)
            if pattern:
                m = pattern.match(variant_str)
                if m:
                    parsed = self._parse_single_insertion(variant_str, m, single_ins_name)
                    parsed.original_string = raw
                    return parsed

        # 然后尝试匹配其他模式
        for pattern_name, pattern in self.patterns.items():
            # 跳过已经处理过的模式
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

        raise ValueError(f"无法解析变异字符串: {variant_str}")

    def _try_parse_synonymous(self, variant_str: str) -> Optional[ProteinVariant]:
        """尝试解析同义突变"""
        # 首先尝试匹配三字母氨基酸格式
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

        # 然后尝试匹配单字母氨基酸格式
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
        """尝试解析移码突变"""
        # 尝试匹配各种移码突变模式
        for pattern_name in ['fs_full', 'fs_no_ter', 'fs_ref_only', 'fs_pos_only']:
            pattern = self.patterns[pattern_name]
            match = pattern.match(variant_str)
            if match:
                return self._parse_frameshift(variant_str, match, pattern_name)
        return None

    def _parse_frameshift(self, variant_str: str, match, pattern_name: str) -> ProteinVariant:
        """解析移码突变"""
        groups = [g for g in match.groups() if g is not None]

        # 根据不同的模式解析
        if pattern_name == 'fs_full':
            # Glu152ArgfsX17 格式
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
            # Glu152Argfs 格式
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
            # Lys13642fs 或 Lys13642fsX12 格式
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
            # 45fs 或 G45fs 格式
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

        raise ValueError(f"无法解析移码突变: {variant_str}")

    def _parse_deletion(self, variant_str: str, match, pattern_name: str) -> ProteinVariant:
        """解析缺失变异"""
        start_pos, end_pos, ref_aas = self.extract_position_info(match, pattern_name)

        return ProteinVariant(
            variant_type=VariantType.DELETION,
            original_string=variant_str,
            start_position=start_pos,
            end_position=end_pos,
            reference_aas=ref_aas
        )

    def _parse_duplication(self, variant_str: str, match, pattern_name: str) -> ProteinVariant:
        """解析重复变异"""
        start_pos, end_pos, ref_aas = self.extract_position_info(match, pattern_name)

        return ProteinVariant(
            variant_type=VariantType.DUPLICATION,
            original_string=variant_str,
            start_position=start_pos,
            end_position=end_pos,
            reference_aas=ref_aas
        )

    def _parse_insertion(self, variant_str: str, match, pattern_name: str) -> ProteinVariant:
        """解析插入变异（范围插入，带插入序列）"""
        groups = [g for g in match.groups() if g is not None]

        # 提取位置信息
        start_pos, end_pos, ref_aas = self.extract_position_info(match, pattern_name)

        # 提取插入序列 (总是最后一个组)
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
        """解析单个氨基酸插入（如 Gln480ins 或 480ins）

        约定：
        - 如果模式为 single_ins_with_aa，则第 1 组是插入的氨基酸（可能是三字母或单字母表示），第 2 组是位置。
        - 如果模式为 single_ins_wo_aa，则第 1 组是位置，插入氨基酸未知（通常不常见，但支持）。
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
        else:  # 'single_ins_wo_aa'，只有位置，如 480ins（插入的aa未知）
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
        """解析缺失并插入变异"""
        groups = [g for g in match.groups() if g is not None]

        # 提取位置信息
        start_pos, end_pos, ref_aas = self.extract_position_info(match, pattern_name)

        # 提取插入序列 (总是最后一个组)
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
        """获取氨基酸对应的可能密码子"""
        if not aa_three:
            return []

        aa_three = self.convert_to_three_letter(aa_three)
        return self.aa_to_codons.get(aa_three, [])

    def predict_cdna_variants(self, protein_variant: ProteinVariant) -> List[Dict]:
        """基于蛋白质变异预测可能的cDNA变异"""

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
        """预测缺失变异的cDNA形式"""
        cdna_variants = []

        start_pos = variant.start_position
        end_pos = variant.end_position

        # 计算cDNA位置 (蛋白质位置 × 3)
        cdna_start = (start_pos - 1) * 3 + 1
        cdna_end = end_pos * 3

        # 计算缺失的碱基数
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
        """预测重复变异的cDNA形式"""
        cdna_variants = []

        start_pos = variant.start_position
        end_pos = variant.end_position

        # 计算cDNA位置
        cdna_start = (start_pos - 1) * 3 + 1
        cdna_end = end_pos * 3

        # 计算重复的碱基数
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
        """预测插入变异的cDNA形式"""
        cdna_variants = []

        # 如果没有指定插入的氨基酸，无法预测具体密码子，但仍可给出位置形式
        if not variant.inserted_aas:
            insertion_pos = variant.end_position * 3
            cdna_variants.append({
                'type': 'insertion_unknown_aa',
                'position': insertion_pos,
                'description': f"c.{insertion_pos}_{insertion_pos + 1}ins<aa> (插入的氨基酸未知)"
            })
            return cdna_variants

        # 获取所有可能的密码子组合
        codon_combinations = self._get_all_codon_combinations(variant.inserted_aas)

        for codon_seq in codon_combinations:
            inserted_bases = ''.join(codon_seq)

            # 插入位置在两个密码子之间（在残基 end_position 之后插入）
            insertion_pos = variant.end_position * 3  # 在 end_position 之后插入

            # 描述中同时包含氨基酸三字母和对应密码子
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
        """预测缺失并插入变异的cDNA形式"""
        if not variant.inserted_aas:
            return []

        cdna_variants = []

        # 计算cDNA位置
        cdna_start = (variant.start_position - 1) * 3 + 1
        cdna_end = variant.end_position * 3

        # 计算缺失的碱基数
        deleted_length = cdna_end - cdna_start + 1

        # 获取所有可能的密码子组合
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
        """预测移码突变的cDNA形式"""
        cdna_variants = []

        # 移码突变通常由单个碱基的插入或缺失引起
        # 计算cDNA起始位置
        cdna_position = (variant.start_position - 1) * 3 + 1

        # 移码突变通常描述为在特定位置插入或删除1-2个碱基
        # 由于我们不知道具体是哪种，我们提供几种可能性

        # 可能性1: 单个碱基缺失
        cdna_variants.append({
            'type': 'frameshift_deletion',
            'position': cdna_position,
            'deleted_length': 1,
            'description': f"c.{cdna_position}del (移码突变，单碱基缺失)"
        })

        # 可能性2: 两个碱基缺失
        cdna_variants.append({
            'type': 'frameshift_deletion',
            'position': cdna_position,
            'deleted_length': 2,
            'description': f"c.{cdna_position}_{cdna_position + 1}del (移码突变，双碱基缺失)"
        })

        # 可能性3: 单个碱基插入
        cdna_variants.append({
            'type': 'frameshift_insertion',
            'position': cdna_position,
            'inserted_length': 1,
            'description': f"c.{cdna_position}_{cdna_position + 1}insN (移码突变，单碱基插入)"
        })

        return cdna_variants

    def _predict_synonymous_cdna(self, variant: ProteinVariant) -> List[Dict]:
        """预测同义突变的cDNA形式"""
        cdna_variants = []

        if not variant.reference_aas or not variant.reference_aas[0]:
            return cdna_variants

        # 计算cDNA位置范围
        cdna_start_position = (variant.start_position - 1) * 3 + 1
        reference_aa = variant.reference_aas[0]

        # 获取该氨基酸的所有可能密码子
        all_codons = self.get_aa_codon_mapping(reference_aa)

        if len(all_codons) <= 1:
            # 如果只有一个密码子，不能产生同义突变
            cdna_variants.append({
                'type': 'synonymous_no_change',
                'description': f"同义突变，但{reference_aa}只有一个密码子，无法产生沉默突变"
            })
            return cdna_variants

        # 基于Tyrosine (Tyr/Y) 的例子生成可能的cDNA变化
        # Tyr的密码子: TAT, TAC
        # 对于Tyr1139，cDNA位置: 3415-3417 (如果1139是氨基酸位置)
        # 可能的同义突变: c.3417T>C (TAT>TAC)

        # 对于给定的氨基酸，生成所有可能的单碱基同义替换
        for original_codon in all_codons:
            # 对每个密码子位置，尝试所有可能的碱基变化
            for pos in range(3):
                original_base = original_codon[pos]
                cdna_position = cdna_start_position + pos

                # 可能的碱基变化
                for new_base in ['A', 'T', 'C', 'G']:
                    if new_base == original_base:
                        continue

                    # 构建新密码子
                    new_codon = original_codon[:pos] + new_base + original_codon[pos + 1:]

                    # 检查新密码子是否编码同一氨基酸
                    if any(new_codon in codons for aa, codons in self.aa_to_codons.items() if aa == reference_aa):
                        # 生成HGVS标准格式: c.位置参考碱基>新碱基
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

        # 去重（基于位置和碱基变化）
        unique_variants = []
        seen = set()
        for var in cdna_variants:
            key = (var['position'], var['original_base'], var['new_base'])
            if key not in seen:
                seen.add(key)
                unique_variants.append(var)

        # 如果太多结果，限制数量
        max_variants = 20
        if len(unique_variants) > max_variants:
            unique_variants = unique_variants[:max_variants]
            unique_variants.append({
                'type': 'info',
                'description': f"更多可能性未显示（共{len(cdna_variants)}种）"
            })

        return unique_variants

    def _get_all_codon_combinations(self, amino_acids: List[str]) -> List[List[str]]:
        """获取氨基酸序列所有可能的密码子组合"""
        if not amino_acids:
            return []

        # 初始化组合列表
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
        """处理多个变异字符串并保存为JSON文件"""
        results = []

        for variant_str in variant_strings:
            try:
                parsed = self.parse_variant(variant_str)

                # 转换为字典格式
                variant_dict = parsed.to_dict()

                # 添加cDNA预测
                cdna_predictions = self.predict_cdna_variants(parsed)
                variant_dict['cdna_predictions'] = cdna_predictions

                results.append(variant_dict)
                print(f"✓ 成功解析: {variant_str}")

            except Exception as e:
                print(f"✗ 解析失败 {variant_str}: {str(e)}")
                results.append({
                    'original_string': variant_str,
                    'error': str(e),
                    'parsed': False
                })


        return results



# 使用示例
def main():
    parser = ProteinVariantParser()

    # 测试变异字符串
    test_variants = [
        # 测试同义突变
        # "Tyr1139=",
        # "T1139=",
        # # 更多测试用例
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
        # # 更多同义突变测试
        # "Ala100=",
        # "A100=",
        # "Met1=",
        "Ter123=",
    ]

    # 处理所有变异并保存为JSON
    results = parser.process_variants_to_json(test_variants, 'protein_variants.json')

    # 示例：获取氨基酸到密码子的映射
    print("\n氨基酸到密码子映射示例:")
    test_aas = ['Ala', 'Val', 'Ter', 'S', 'Ser', 'A', 'Cys']
    for aa in test_aas:
        codons = parser.get_aa_codon_mapping(aa)
        print(f"{aa}: {codons}")

    # 示例：解析单个变异并预测cDNA形式
    print("\n单个变异解析示例 (同义突变):")
    test_variant = "Tyr1139="
    try:
        parsed = parser.parse_variant(test_variant)
        print(f"原始: {test_variant}")
        print(f"解析结果:")
        print(json.dumps(parsed.to_dict(), indent=2, ensure_ascii=False))

        cdna_predictions = parser.predict_cdna_variants(parsed)
        print(f"\ncDNA预测 (前5个):")
        for i, pred in enumerate(cdna_predictions[:5]):
            print(f"  {i + 1}. {pred.get('description', 'N/A')}")

        if len(cdna_predictions) > 5:
            print(f"  ... 还有 {len(cdna_predictions) - 5} 个可能性")
    except Exception as e:
        print(f"解析失败: {str(e)}")

    # 显示第一个结果的完整结构
    if results and results[0].get('parsed', True):
        print(f"\n第一个结果的完整JSON结构:")
        print(json.dumps(results[0], indent=2, ensure_ascii=False))

    # 显示所有成功解析的结果摘要
    print("\n所有变异解析摘要:")
    for i, result in enumerate(results):
        if result.get('parsed', True):
            var_type = result.get('variant_type', 'unknown')
            original = result.get('original_string', 'N/A')
            is_syn = result.get('is_synonymous', False)
            syn_info = " (同义)" if is_syn else ""
            print(f"{i + 1}. {original} -> {var_type}{syn_info}")


if __name__ == "__main__":
    main()