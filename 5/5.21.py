#isolating symbols in alignment
from pathlib import Path

input_file = Path(__file__).with_name("input3.txt")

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
                raise ValueError("Sekwencja FASTA musi zaczynać się od nagłówka '>'.")

            current_sequence.append("".join(line.split()).upper())

if current_sequence is not None:
    sequences.append("".join(current_sequence))

seq1, seq2 = sequences

n = len(seq1)
m = len(seq2)

def global_alignment(a, b):
    n = len(a)
    m = len(b)

    dp = [[0] * (m + 1) for _ in range(n + 1)]

    for i in range(n + 1):
        dp[i][0] = -i

    for j in range(m + 1):
        dp[0][j] = -j

    for i in range(1, n + 1):
        for j in range(1, m + 1):

            match = 1 if a[i - 1] == b[j - 1] else -1

            diagonal = dp[i - 1][j - 1] + match
            up = dp[i - 1][j] - 1
            left = dp[i][j - 1] - 1

            dp[i][j] = max(diagonal, up, left)

    return dp

forward = global_alignment(seq1, seq2)
global_score = forward[n][m]
backward = global_alignment(seq1[::-1], seq2[::-1])
matrix_sum = 0

for i in range(n):
    for j in range(m):
        match = 1 if seq1[i] == seq2[j] else -1
        prefix_score = forward[i][j]
        suffix_score = backward[n - i - 1][m - j - 1]
        matrix_sum += prefix_score + match + suffix_score

print(global_score, matrix_sum)
