import re
import json


def parse_position_token(pos_str):
    """
    解析单个位置 token，支持复杂的UTR和内含子组合：
      '123'       -> cds N=123
      '123+4'     -> intron anchored at c.123 offset +4
      '123-2'     -> intron anchored at c.123 offset -2
      '-5'        -> 5' UTR position upstream of c.1
      '-5+10'     -> 5' UTR with intronic offset
      '-5-10'     -> 5' UTR with intronic offset
      '*10'       -> 3' UTR position downstream of stop codon
      '*10+5'     -> 3' UTR with intronic offset
      '*10-5'     -> 3' UTR with intronic offset
      '-39-393'   -> 5' UTR with large negative offset

    返回一个 dict：
      {
        'raw': original string,
        'is_star': bool,   # True if *N
        'is_5prime': bool, # True if -N
        'base': int or None, # the main number (N)
        'offset_sign': '+'/'-'/None,
        'offset': int or None,
        'is_intron': bool, # True if offset present
        'region': one of ('5_prime','3_prime','intron','cds'),
        'has_utr_offset': bool  # True for patterns like -123+45, -123-45, *123+45, *123-45
      }
    """
    s = pos_str.strip()
    out = {
        'raw': s,
        'is_star': False,
        'is_5prime': False,
        'base': None,
        'offset_sign': None,
        'offset': None,
        'is_intron': False,
        'region': 'cds',
        'has_utr_offset': False
    }

    # 1. 处理带偏移的3' UTR: *123+45, *123-45
    m = re.match(r'^\*(\d+)([+\-])(\d+)$', s)
    if m:
        out['is_star'] = True
        out['base'] = int(m.group(1))
        out['offset_sign'] = m.group(2)
        out['offset'] = int(m.group(3))
        out['is_intron'] = True
        out['region'] = '3_prime'
        out['has_utr_offset'] = True
        return out

    # 2. 处理带偏移的5' UTR: -123+45, -123-45
    m = re.match(r'^-(\d+)([+\-])(\d+)$', s)
    if m:
        out['is_5prime'] = True
        out['base'] = int(m.group(1))
        out['offset_sign'] = m.group(2)
        out['offset'] = int(m.group(3))
        out['is_intron'] = True
        out['region'] = '5_prime'
        out['has_utr_offset'] = True
        return out

    # 3. 处理简单的3' UTR: *123
    m = re.match(r'^\*(\d+)$', s)
    if m:
        out['is_star'] = True
        out['base'] = int(m.group(1))
        out['region'] = '3_prime'
        return out

    # 4. 处理简单的5' UTR: -123
    m = re.match(r'^-(\d+)$', s)
    if m:
        out['is_5prime'] = True
        out['base'] = int(m.group(1))
        out['region'] = '5_prime'
        return out

    # 5. 处理CDS位置带偏移: 123+45, 123-45
    m = re.match(r'^(\d+)([+\-])(\d+)$', s)
    if m:
        out['base'] = int(m.group(1))
        out['offset_sign'] = m.group(2)
        out['offset'] = int(m.group(3))
        out['is_intron'] = True
        out['region'] = 'intron'
        return out

    # 6. 处理简单的CDS位置: 123
    m = re.match(r'^(\d+)$', s)
    if m:
        out['base'] = int(m.group(1))
        out['region'] = 'cds'
        return out

    # fallback: cannot parse
    out['region'] = 'unknown'
    return out


def split_range_token(range_str):
    """
    处理可能的区间 token，比如：
      '123_456', '-5_*10', '123+1_123+10', '-123+11_45+67'
    如果没有下划线，返回 (token, None)
    返回 (left_token_str, right_token_str or None)
    """
    if '_' in range_str:
        left, right = range_str.split('_', 1)
        return left.strip(), right.strip()
    else:
        return range_str.strip(), None


def detect_variant_operator(s):
    """
    在 cDNA 表达式主体中识别变异类型及 operator token。
    返回 (op, op_match_obj, rest_after_op)
      op in ('delins','del','dup','ins','substitution','unknown')
    对 substitution，op 为 'substitution'，match_obj 指向 '>' 位置
    """
    # 优先查找 delins
    if 'delins' in s:
        idx = s.find('delins')
        return 'delins', re.match(r'.*delins', s), s[idx + len('delins'):]
    # del / dup / ins / dup可以出现在很多位置
    for kw in ('del', 'dup', 'ins'):
        # 使用 find 而不是 regex 以获得后续内容
        pos = s.find(kw)
        if pos != -1:
            return kw, re.match(r'.*' + re.escape(kw), s), s[pos + len(kw):]
    # substitution by '>'
    if '>' in s:
        pos = s.find('>')
        return 'substitution', None, s  # remainder not trimmed here; will parse ref/alt separately
    return 'unknown', None, ''


def parse_cdna(cdna):
    """
    主解析函数。输入举例：
      c.123A>C
      c.123+1A>G
      c.-5A>C
      c.*10A>C
      c.-39-393G>A
      c.-40+21C>T
      c.100+21C>T
      c.-123+11_45+67dup
      c.-123-11_45+67dup
      c.-123+11_45-67dup
      c.-123-11_45-67dup
      c.-123-11_-121-12dup
      c.123_125del
      c.123_125dup
      c.123_125insATG
      c.123_124delinsATG
      c.-5_123+1dup
      c.*5_*10dup
      c.1173+54822_1173ATTCT[10_32]  # 新增：串联重复
      c.411CCCGGG[3]                 # 新增：串联重复
      c.4416-77CTCTT[13]             # 新增：串联重复
      c.1636+234CTTTT[3]             # 新增：串联重复
      c.*173AG[1]                    # 新增：串联重复
      c.113+40TTGGGG[4]              # 新增：串联重复
      c.102538_102539inv             # 新增：倒位
      c.111_112inv                   # 新增：倒位
      c.424-18_424-17inv             # 新增：倒位
    返回一个字典结构，包含解析后的信息
    """
    orig = cdna.strip()
    out = {
        'raw': orig,
        'class': None,
        'op': None,
        'left_raw': None,
        'right_raw': None,
        'left': None,
        'right': None,
        'ref': None,
        'alt': None,
        'inserted_seq': None,
        'note': '',
        # 新增字段用于串联重复和倒位
        'repeat_seq': None,
        'repeat_count': None,
        'repeat_count_min': None,
        'repeat_count_max': None,
        'is_inversion': False
    }

    # strip optional "c." prefix (大小写不敏感)
    body = orig
    if body.lower().startswith('c.'):
        body = body[2:]

    # 1. 首先检查是否是倒位 (inv)
    if body.endswith('inv'):
        # 提取倒位位置部分
        pospart = body[:-3].rstrip()
        left_raw, right_raw = split_range_token(pospart)
        out['class'] = 'sequence_variant'
        out['op'] = 'inv'
        out['is_inversion'] = True
        out['left_raw'] = left_raw
        out['right_raw'] = right_raw
        out['left'] = parse_position_token(left_raw) if left_raw else None
        out['right'] = parse_position_token(right_raw) if right_raw else None
        return out

    # 2. 检查是否是串联重复 (pattern: ...SEQ[N] or ...SEQ[MIN_MAX])
    m = re.match(r'^(.+?)([ACGT]+)\[(\d+)(?:_(\d+))?\]$', body, re.IGNORECASE)
    if m:
        pospart = m.group(1)
        repeat_seq = m.group(2).upper()
        repeat_count_min = int(m.group(3))
        repeat_count_max = int(m.group(4)) if m.group(4) else repeat_count_min

        out['class'] = 'tandem_repeat'
        out['op'] = '[]'
        out['repeat_seq'] = repeat_seq
        out['repeat_count'] = repeat_count_min  # 向后兼容
        out['repeat_count_min'] = repeat_count_min
        out['repeat_count_max'] = repeat_count_max

        # 解析位置部分
        left_raw, right_raw = split_range_token(pospart)
        out['left_raw'] = left_raw
        out['right_raw'] = right_raw
        out['left'] = parse_position_token(left_raw) if left_raw else None
        out['right'] = parse_position_token(right_raw) if right_raw else None
        return out

    # 3. 处理替换变异 (substitution)
    if '>' in body:
        # 改进的正则表达式，更好地处理复杂的UTR位置
        m = re.match(r'^(.+?)([A-Za-z])>([A-Za-z])$', body)
        if m:
            pospart = m.group(1)
            ref = m.group(2)
            alt = m.group(3)
            left_raw, right_raw = split_range_token(pospart)
            out['class'] = 'substitution'
            out['op'] = '>'
            out['ref'] = ref
            out['alt'] = alt
            out['left_raw'] = left_raw
            out['right_raw'] = right_raw
            out['left'] = parse_position_token(left_raw) if left_raw else None
            out['right'] = parse_position_token(right_raw) if right_raw else None
            return out
        else:
            # fallback: 尝试从任意位置提取ref和alt
            gt_pos = body.rfind('>')
            if gt_pos > 0 and gt_pos < len(body) - 1:
                ref = body[gt_pos - 1]
                alt = body[gt_pos + 1]
                pospart = body[:gt_pos - 1]
                left_raw, right_raw = split_range_token(pospart)
                out.update({
                    'class': 'substitution',
                    'op': '>',
                    'ref': ref,
                    'alt': alt,
                    'left_raw': left_raw,
                    'right_raw': right_raw,
                    'left': parse_position_token(left_raw) if left_raw else None,
                    'right': parse_position_token(right_raw) if right_raw else None
                })
                return out
            out['note'] = 'could not parse substitution format'
            out['class'] = 'substitution'
            out['op'] = '>'
            return out

    # 4. 处理序列变异 (del/dup/ins/delins)
    m = re.match(r'^(.+?)(delins|del|dup|ins)(.*)$', body)
    if m:
        pospart = m.group(1)
        op = m.group(2)
        rest = m.group(3)
        out['class'] = 'sequence_variant'
        out['op'] = op
        left_raw, right_raw = split_range_token(pospart)
        out['left_raw'] = left_raw
        out['right_raw'] = right_raw
        out['left'] = parse_position_token(left_raw) if left_raw else None
        out['right'] = parse_position_token(right_raw) if right_raw else None

        # 处理插入序列
        if op in ('ins', 'delins'):
            seq_m = re.match(r'^[\s:]*([A-Za-z]+)', rest)
            if seq_m:
                out['inserted_seq'] = seq_m.group(1)
        return out

    # 无法识别的格式
    left_raw, right_raw = split_range_token(body)
    out['left_raw'] = left_raw
    out['right_raw'] = right_raw
    out['left'] = parse_position_token(left_raw) if left_raw else None
    out['right'] = parse_position_token(right_raw) if right_raw else None
    out['class'] = 'unknown'
    out['op'] = None
    out['note'] = 'operator not identified (no >, del, dup, ins, delins found)'
    return out


# 测试代码
if __name__ == "__main__":
    examples = [
        "c.76A>C",
        "c.123-1A>G",
        "c.-5A>C",
        "c.*10A>C",
        "c.-39-393G>A",
        "c.-40+21C>T",
        "c.100+21C>T",
        "c.999dup",
        "c.123_125del",
        "c.123_125dup",
        "c.123_125insATG",
        "c.123_124delinsATG",
        "c.-5_123+1dup",
        "c.*5_*10dup",
        "c.-123+11_45+67dup",
        "c.-123-11_45+67dup",
        "c.-123+11_45-67dup",
        "c.-123-11_45-67dup",
        "c.-123-11_-121-12dup",
        "c.-123+11_-121+12dup",
        "c.3839_3855del",
        # 新增测试用例
        "c.1173+54822_1173ATTCT[10_32]",
        "c.411CCCGGG[3]",
        "c.4416-77CTCTT[13]",
        "c.1636+234CTTTT[3]",
        "c.*173AG[1]",
        "c.113+40TTGGGG[4]",
        "c.102538_102539inv",
        "c.111_112inv",
        "c.424-18_424-17inv"
    ]

    for e in examples:
        print("=" * 60)
        print("INPUT:", e)
        parsed = parse_cdna(e)
        print(json.dumps(parsed, indent=2, ensure_ascii=False))