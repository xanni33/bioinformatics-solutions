#fitting alignment
from pathlib import Path
input_file = Path(__file__).with_name("input2.txt")

sequences = []
current_sequence = []

with open(input_file, "r", encoding="utf-8-sig") as file:
    for line in file:
        line = line.strip()

        if not line or line.startswith(";") or line.startswith("#"):
            continue

        if line.startswith(">"):
            if current_sequence:
                sequences.append("".join(current_sequence))
                current_sequence = []
        else:
            current_sequence.append("".join(line.split()).upper())

    if current_sequence:
        sequences.append("".join(current_sequence))

s, t = sequences

n = len(s)
m = len(t)

# sposób kodowania kierunkw:
# 1 - przekątna (dopasowanie lub substytucja)
# 2 - góra (luka w motywie)
# 3 - lewo (luka w sekwencji s)

traceback = bytearray((n + 1) * (m + 1))

previous = [-j for j in range(m + 1)]

for j in range(1, m + 1):
    traceback[j] = 3

best_score = previous[m]
best_i = 0

for i in range(1, n + 1):
    current = [0] * (m + 1)

    for j in range(1, m + 1):
        match = 1 if s[i - 1] == t[j - 1] else -1

        diagonal = previous[j - 1] + match
        up = previous[j] - 1
        left = current[j - 1] - 1

        if diagonal >= up and diagonal >= left:
            current[j] = diagonal
            traceback[i * (m + 1) + j] = 1

        elif up >= left:
            current[j] = up
            traceback[i * (m + 1) + j] = 2

        else:
            current[j] = left
            traceback[i * (m + 1) + j] = 3

    if current[m] > best_score:
        best_score = current[m]
        best_i = i

    previous = current

aligned_s = []
aligned_t = []

i = best_i
j = m

while j > 0:
    direction = traceback[i * (m + 1) + j]

    if direction == 1:
        aligned_s.append(s[i - 1])
        aligned_t.append(t[j - 1])
        i -= 1
        j -= 1

    elif direction == 2:
        aligned_s.append(s[i - 1])
        aligned_t.append("-")
        i -= 1

    elif direction == 3:
        aligned_s.append("-")
        aligned_t.append(t[j - 1])
        j -= 1

aligned_s.reverse()
aligned_t.reverse()

print(best_score)
print("".join(aligned_s))
print("".join(aligned_t))