#maximizing the gap symbols of an optimal alignment
from pathlib import Path

input_file = Path(__file__).with_name("input4.txt")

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
                raise ValueError("Sekwencja musi zaczynać się od nagłówka FASTA (>).")

            current_sequence.append("".join(line.split()).upper())

if current_sequence is not None:
    sequences.append("".join(current_sequence))

seq1, seq2 = sequences

if len(seq1) < len(seq2):
    seq1, seq2 = seq2, seq1

n = len(seq1)
m = len(seq2)

previous = [0] * (m + 1)

for i in range(1, n + 1):
    current = [0] * (m + 1)

    for j in range(1, m + 1):
        if seq1[i - 1] == seq2[j - 1]:
            current[j] = previous[j - 1] + 1
        else:
            current[j] = max(previous[j], current[j - 1])

    previous = current

lcs_length = previous[m]
max_gaps = n + m - 2 * lcs_length

print(max_gaps)
