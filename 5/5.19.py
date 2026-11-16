#semiglobal alignment
from Bio import Align, SeqIO
from pathlib import Path
from io import StringIO

input_file = Path(__file__).with_name("input.txt")

with open(input_file, "r", encoding="utf-8-sig") as file:
    content = file.read()

content = "\n".join(
    line.strip()
    for line in content.splitlines()
    if line.strip()
)

records = list(SeqIO.parse(StringIO(content), "fasta"))

seq1 = str(records[0].seq).upper()
seq2 = str(records[1].seq).upper()


aligner = Align.PairwiseAligner()
aligner.mode = "global"

aligner.match_score = 1
aligner.mismatch_score = -1

aligner.open_gap_score = -1
aligner.extend_gap_score = -1

for sequence in ("target", "query"):
    for side in ("left", "right"):
        setattr(aligner, f"{sequence}_{side}_open_gap_score", 0)
        setattr(aligner, f"{sequence}_{side}_extend_gap_score", 0)

alignment = aligner.align(seq1, seq2)[0]

aligned_seq1 = []
aligned_seq2 = []

coordinates = alignment.coordinates

for i in range(coordinates.shape[1] - 1):
    start1, start2 = coordinates[:, i]
    end1, end2 = coordinates[:, i + 1]

    if end1 > start1 and end2 > start2:
        aligned_seq1.append(seq1[start1:end1])
        aligned_seq2.append(seq2[start2:end2])

    elif end1 > start1:
        aligned_seq1.append(seq1[start1:end1])
        aligned_seq2.append("-" * (end1 - start1))

    elif end2 > start2:
        aligned_seq1.append("-" * (end2 - start2))
        aligned_seq2.append(seq2[start2:end2])

print(int(alignment.score))
print("".join(aligned_seq1))
print("".join(aligned_seq2))