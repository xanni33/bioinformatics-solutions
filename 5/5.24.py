#Local Alignment with Affine Gap Penalty
#wer2
from pathlib import Path
from Bio import Align
from Bio.Align import substitution_matrices

input_file = Path(__file__).with_name("input6.txt")

sequences = []
current_sequence = None

with open(input_file, "r", encoding="utf-8-sig") as file:
    for line in file:
        line = line.strip()

        if not line or line.startswith((";", "#", "!")):
            continue

        if line.startswith(">"):
            if current_sequence is not None:
                sequences.append("".join(current_sequence))
            current_sequence = []

        else:
            if current_sequence is None:
                print(
                    "Sekwencja musi zaczynać się od nagłówka FASTA (>)."
                )

            current_sequence.append("".join(line.split()).upper())

if current_sequence is not None:
    sequences.append("".join(current_sequence))

seq1, seq2 = sequences

BLOSUM62 = substitution_matrices.load("BLOSUM62")

aligner = Align.PairwiseAligner()

aligner.mode = "local"
aligner.substitution_matrix = BLOSUM62
aligner.open_gap_score = -11
aligner.extend_gap_score = -1
alignments = aligner.align(seq1, seq2)

alignment = alignments[0]

best_score = int(alignment.score)

aligned_seq1 = []
aligned_seq2 = []

coordinates = alignment.coordinates

for i in range(len(coordinates[0]) - 1):

    start1 = int(coordinates[0][i])
    end1 = int(coordinates[0][i + 1])

    start2 = int(coordinates[1][i])
    end2 = int(coordinates[1][i + 1])

    length1 = end1 - start1
    length2 = end2 - start2

    if length1 == length2 and length1 > 0:
        aligned_seq1.append(seq1[start1:end1])
        aligned_seq2.append(seq2[start2:end2])

    elif length1 > 0 and length2 == 0:
        aligned_seq1.append(seq1[start1:end1])
        aligned_seq2.append("-" * length1)

    elif length1 == 0 and length2 > 0:
        aligned_seq1.append("-" * length2)
        aligned_seq2.append(seq2[start2:end2])

    elif length1 == 0 and length2 == 0:
        continue

    else:
        print(
            "Nieoczekiwany fragment wyrównania: "
            f"{length1} znaków pierwszej sekwencji, "
            f"{length2} znaków drugiej sekwencji."
        )

aligned_seq1 = "".join(aligned_seq1)
aligned_seq2 = "".join(aligned_seq2)

start1 = int(coordinates[0][0])
end1 = int(coordinates[0][-1])

start2 = int(coordinates[1][0])
end2 = int(coordinates[1][-1])

assert aligned_seq1.replace("-", "") == seq1[start1:end1]
assert aligned_seq2.replace("-", "") == seq2[start2:end2]

assert len(aligned_seq1) == len(aligned_seq2)

print(best_score)
print(aligned_seq1)
print(aligned_seq2)
