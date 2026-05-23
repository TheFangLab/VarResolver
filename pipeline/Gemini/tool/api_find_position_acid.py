import os
import re
import pandas as pd
class FastaReader:
    def __init__(self, chromosome_dir):
        """
        初始化FASTA阅读器

        Args:
            chromosome_dir: 染色体FASTA文件目录路径
        """
        self.chromosome_dir = chromosome_dir
        self.chromosome_files = {}
        self.current_chromosome = None
        self.current_sequence = None

        # 染色体编号映射
        self.chr_mapping = {
            '1': '1', '2': '2', '3': '3', '4': '4', '5': '5',
            '6': '6', '7': '7', '8': '8', '9': '9', '10': '10',
            '11': '11', '12': '12', '13': '13', '14': '14', '15': '15',
            '16': '16', '17': '17', '18': '18', '19': '19', '20': '20',
            '21': '21', '22': '22', '23': 'X', '24': 'Y', '25': 'M',
            'X': 'X', 'Y': 'Y', 'M': 'M'
        }

    def _get_chromosome_file(self, chromosome):
        """
        获取染色体对应的文件名

        Args:
            chromosome: 染色体编号

        Returns:
            str: 对应的文件名
        """
        # 标准化染色体编号
        chr_num = self.chr_mapping.get(str(chromosome))
        if not chr_num:
            raise ValueError(f"不支持的染色体编号: {chromosome}")

        return f"chr{chr_num}.fa"

    def _load_chromosome_sequence(self, chromosome):
        """
        加载染色体序列到内存

        Args:
            chromosome: 染色体编号
        """
        if self.current_chromosome == chromosome:
            return  # 已经加载过了

        filename = self._get_chromosome_file(chromosome)
        filepath = os.path.join(self.chromosome_dir, filename)

        if not os.path.exists(filepath):
            raise FileNotFoundError(f"染色体文件不存在: {filepath}")

        # 读取FASTA文件
        sequence = []
        with open(filepath, 'r') as f:
            for line in f:
                line = line.strip()
                if line and not line.startswith('>'):  # 跳过头部行
                    sequence.append(line.upper())

        # 合并所有序列行
        self.current_sequence = ''.join(sequence)
        self.current_chromosome = chromosome

    def _validate_position(self, position, start=None, end=None):
        """
        验证坐标位置是否有效

        Args:
            position: 位置或起始位置
            start: 起始位置（单碱基查询时为None）
            end: 结束位置（单碱基查询时为None）
        """
        seq_length = len(self.current_sequence)

        if start is None:
            # 单碱基查询
            if position < 1 or position > seq_length:
                raise ValueError(f"位置 {position} 超出染色体范围 (1-{seq_length})")
        else:
            # 范围查询
            if start < 1 or end > seq_length or start > end:
                raise ValueError(f"坐标范围 {start}-{end} 无效或超出染色体范围 (1-{seq_length})")

    def get_sequence(self, chromosome, position, end=None):
        """
        查询染色体序列

        Args:
            chromosome: 染色体编号 (1-22, X, Y, M)
            position: 起始位置或单个位置
            end: 结束位置（如果为None，则查询单个碱基）

        Returns:
            str: 查询到的序列
        """
        try:
            # 加载染色体序列
            self._load_chromosome_sequence(chromosome)

            if end is None:
                # 查询单个碱基
                self._validate_position(position)
                # FASTA位置是从1开始的，Python索引是从0开始的
                return self.current_sequence[position - 1]
            else:
                # 查询序列范围
                self._validate_position(position, position, end)
                # 返回从start到end的序列（包含两端）
                return self.current_sequence[position - 1:end]

        except Exception as e:
            raise ValueError(f"查询失败: {e}")


def find_tcg_repeats(sequence, chrom, seq_start, seq_end, pattern, min_repeats=1, range=True):
    """
    在DNA序列中搜索TCG重复序列并统计相关信息

    参数:
    sequence: DNA序列字符串
    chrom: 染色体名称
    seq_start: 序列在染色体上的起始位置 (1-base)
    seq_end: 序列在染色体上的终止位置 (1-base)
    min_repeats: 最小重复次数，默认为2

    返回:
    pandas DataFrame包含重复次数、坐标范围和染色体信息
    """
    # 找到所有TCG的位置
    tcg_positions = []

    for match in re.finditer(pattern, sequence):
        tcg_positions.append(match.start())

    # 找出连续的TCG重复区域
    repeats = []

    if len(tcg_positions) < min_repeats:
        return pd.DataFrame(
            columns=['repeat_count', 'coordinates', 'start_position', 'end_position', 'sequence', 'chr'])

    i = 0
    while i < len(tcg_positions):
        current_start = tcg_positions[i]
        current_count = 1

        # 检查后续位置是否连续
        j = i + 1
        while j < len(tcg_positions) and tcg_positions[j] == tcg_positions[j - 1] + 3:
            current_count += 1
            j += 1

        # 如果满足最小重复次数要求
        if range == True:
            if current_count >= min_repeats:
                # 计算在染色体上的实际坐标 (1-base)
                chr_start = seq_start + tcg_positions[i]
                chr_end = seq_start + tcg_positions[j - 1] + len(pattern) - 1  # +2 因为TCG长度为3，结束位置包含在内

                # 提取序列片段
                sequence_segment = sequence[tcg_positions[i]:tcg_positions[j - 1] + len(pattern)]

                repeats.append({
                    'repeat_count': current_count,
                    'coordinates': f"{chr_start}-{chr_end}",
                    'start_position': chr_start,
                    'end_position': chr_end,
                    'sequence': sequence_segment,
                    'chr': chrom
                })
        else:
            if current_count == min_repeats:
                # 计算在染色体上的实际坐标 (1-base)
                chr_start = seq_start + tcg_positions[i]
                chr_end = seq_start + tcg_positions[j - 1] + len(pattern) - 1  # +2 因为TCG长度为3，结束位置包含在内

                # 提取序列片段
                sequence_segment = sequence[tcg_positions[i]:tcg_positions[j - 1] + len(pattern)]

                repeats.append({
                    'repeat_count': current_count,
                    'coordinates': f"{chr_start}-{chr_end}",
                    'start_position': chr_start,
                    'end_position': chr_end,
                    'sequence': sequence_segment,
                    'chr': chrom
                })
        # 移动到下一个不连续的位置
        i = j

    # 创建DataFrame
    if repeats:
        df = pd.DataFrame(repeats)
        return df[['repeat_count', 'coordinates', 'start_position', 'end_position', 'sequence', 'chr']]
    else:
        return pd.DataFrame(
            columns=['repeat_count', 'coordinates', 'start_position', 'end_position', 'sequence', 'chr'])


# 使用示例
if __name__ == "__main__":
    # 初始化阅读器，指定染色体文件目录
    reader = FastaReader("./chromosome/")
#31225095 31225250
    try:
        # 查询单个碱基
        base = reader.get_sequence("2", 166054547)
        print(f"单个碱基查询结果: {base}")
##31794032 31794114
        # 假设这个序列来自chr1，起始位置为1000，终止位置为3000
        chrom = "1"
        seq_start = 68444894  # 1-base
        seq_end = 68444894# 1-base
        # 查询序列范围
        seq = reader.get_sequence(chrom, seq_start, seq_end)##C.1543
        print(f"序列范围查询结果: {seq}")
        print(seq)
        ##strand="-" -> inverse
        repeat = "GTAA"
        # 搜索TCG重复
        result = find_tcg_repeats(seq, chrom, seq_start, seq_end, repeat)
        print("TCG重复搜索结果：")
        print(result)

        # 统计信息
        print(f"\n统计信息：")
        print(f"总共有 {len(result)} 个TCG重复区域")
        if len(result) > 0:
            print(f"最大重复次数: {result['repeat_count'].max()}")
            print(f"平均重复次数: {result['repeat_count'].mean():.2f}")
            print(f"所有重复区域: {list(result['coordinates'])}")

    except Exception as e:
        print(f"错误: {e}")