import os
import re
import pandas as pd
class FastaReader:
    def __init__(self, chromosome_dir):
        """
        Initialize FASTA reader

        Args:
            chromosome_dir: Path to chromosome FASTA file directory
        """
        self.chromosome_dir = chromosome_dir
        self.chromosome_files = {}
        self.current_chromosome = None
        self.current_sequence = None

        # Chromosome number mapping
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
        Get the filename corresponding to the chromosome

        Args:
            chromosome: Chromosome number

        Returns:
            str: Corresponding filename
        """
        # Normalize chromosome number
        chr_num = self.chr_mapping.get(str(chromosome))
        if not chr_num:
            raise ValueError(f"Unsupported chromosome number: {chromosome}")

        return f"chr{chr_num}.fa"

    def _load_chromosome_sequence(self, chromosome):
        """
        Load chromosome sequence into memory

        Args:
            chromosome: Chromosome number
        """
        if self.current_chromosome == chromosome:
            return  # Already loaded

        filename = self._get_chromosome_file(chromosome)
        filepath = os.path.join(self.chromosome_dir, filename)

        if not os.path.exists(filepath):
            raise FileNotFoundError(f"Chromosome file not found: {filepath}")

        # Read FASTA file
        sequence = []
        with open(filepath, 'r') as f:
            for line in f:
                line = line.strip()
                if line and not line.startswith('>'):  # Skip header lines
                    sequence.append(line.upper())

        # Merge all sequence lines
        self.current_sequence = ''.join(sequence)
        self.current_chromosome = chromosome

    def _validate_position(self, position, start=None, end=None):
        """
        Validate whether the coordinate position is valid

        Args:
            position: Position or start position
            start: Start position (None for single-base query)
            end: End position (None for single-base query)
        """
        seq_length = len(self.current_sequence)

        if start is None:
            # Single-base query
            if position < 1 or position > seq_length:
                raise ValueError(f"Position {position} out of chromosome range (1-{seq_length})")
        else:
            # Range query
            if start < 1 or end > seq_length or start > end:
                raise ValueError(f"Coordinate range {start}-{end} invalid or out of chromosome range (1-{seq_length})")

    def get_sequence(self, chromosome, position, end=None):
        """
        Query chromosome sequence

        Args:
            chromosome: Chromosome number (1-22, X, Y, M)
            position: Start position or single position
            end: End position (if None, query single base)

        Returns:
            str: Queried sequence
        """
        try:
            # Load chromosome sequence
            self._load_chromosome_sequence(chromosome)

            if end is None:
                # Query single base
                self._validate_position(position)
                # FASTA positions are 1-based, Python indexing is 0-based
                return self.current_sequence[position - 1]
            else:
                # Query sequence range
                self._validate_position(position, position, end)
                # Return sequence from start to end (inclusive)
                return self.current_sequence[position - 1:end]

        except Exception as e:
            raise ValueError(f"Query failed: {e}")


def find_tcg_repeats(sequence, chrom, seq_start, seq_end, pattern, min_repeats=1, range=True):
    """
    Search for TCG repeat sequences in DNA and collect related information

    Parameters:
    sequence: DNA sequence string
    chrom: Chromosome name
    seq_start: Start position of sequence on chromosome (1-base)
    seq_end: End position of sequence on chromosome (1-base)
    min_repeats: Minimum repeat count, default is 2

    Returns:
    pandas DataFrame containing repeat count, coordinate range, and chromosome information
    """
    # Find all TCG positions
    tcg_positions = []

    for match in re.finditer(pattern, sequence):
        tcg_positions.append(match.start())

    # Find consecutive TCG repeat regions
    repeats = []

    if len(tcg_positions) < min_repeats:
        return pd.DataFrame(
            columns=['repeat_count', 'coordinates', 'start_position', 'end_position', 'sequence', 'chr'])

    i = 0
    while i < len(tcg_positions):
        current_start = tcg_positions[i]
        current_count = 1

        # Check if subsequent positions are consecutive
        j = i + 1
        while j < len(tcg_positions) and tcg_positions[j] == tcg_positions[j - 1] + 3:
            current_count += 1
            j += 1

        # If minimum repeat count is satisfied
        if range == True:
            if current_count >= min_repeats:
                # Calculate actual coordinates on chromosome (1-base)
                chr_start = seq_start + tcg_positions[i]
                chr_end = seq_start + tcg_positions[j - 1] + len(pattern) - 1

                # Extract sequence segment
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
                # Calculate actual coordinates on chromosome (1-base)
                chr_start = seq_start + tcg_positions[i]
                chr_end = seq_start + tcg_positions[j - 1] + len(pattern) - 1

                # Extract sequence segment
                sequence_segment = sequence[tcg_positions[i]:tcg_positions[j - 1] + len(pattern)]

                repeats.append({
                    'repeat_count': current_count,
                    'coordinates': f"{chr_start}-{chr_end}",
                    'start_position': chr_start,
                    'end_position': chr_end,
                    'sequence': sequence_segment,
                    'chr': chrom
                })
        # Move to the next non-consecutive position
        i = j

    # Create DataFrame
    if repeats:
        df = pd.DataFrame(repeats)
        return df[['repeat_count', 'coordinates', 'start_position', 'end_position', 'sequence', 'chr']]
    else:
        return pd.DataFrame(
            columns=['repeat_count', 'coordinates', 'start_position', 'end_position', 'sequence', 'chr'])


# Usage example
if __name__ == "__main__":
    # Initialize reader, specify chromosome file directory
    reader = FastaReader("./../hg38_database/chromosome/")
#31225095 31225250
    try:
        # Query single base
        base = reader.get_sequence("2", 166054547)
        print(f"Single base query result: {base}")
##31794032 31794114
        # Assume this sequence is from chr1, start position is 1000, end position is 3000
        chrom = "1"
        seq_start = 68444894  # 1-base
        seq_end = 68444894# 1-base
        # Query sequence range
        seq = reader.get_sequence(chrom, seq_start, seq_end)##C.1543
        print(f"Sequence range query result: {seq}")
        print(seq)
        ##strand="-" -> inverse
        repeat = "GTAA"
        # Search for TCG repeats
        result = find_tcg_repeats(seq, chrom, seq_start, seq_end, repeat)
        print("TCG repeat search results:")
        print(result)

        # Statistics
        print(f"\nStatistics:")
        print(f"Total {len(result)} TCG repeat regions found")
        if len(result) > 0:
            print(f"Max repeats: {result['repeat_count'].max()}")
            print(f"Average repeats: {result['repeat_count'].mean():.2f}")
            print(f"All repeat regions: {list(result['coordinates'])}")

    except Exception as e:
        print(f"Error: {e}")
