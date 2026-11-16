#suboptimal local alignment
from pathlib import Path

input_file = Path(__file__).with_name("input5.txt")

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
                raise ValueError("Sekwencja musi zaczynać się od nagłówka FASTA.")

            current_sequence.append("".join(line.split()).upper())

if current_sequence is not None:
    sequences.append("".join(current_sequence))

seq1, seq2 = sequences
allowed = set("ACGTN")

for seq in sequences:
    if not set(seq).issubset(allowed):
        raise ValueError("Sekwencje mogą zawierać tylko znaki A, C, G, T, N.")


def edit_distance(a, b, limit=3):
    n = len(a)
    m = len(b)

    if abs(n - m) > limit:
        return limit + 1

    inf = limit + 1
    previous = {j: j for j in range(min(m, limit) + 1)}

    for i in range(1, n + 1):
        current = {}
        start = max(0, i - limit)
        end = min(m, i + limit)

        for j in range(start, end + 1):
            if j == 0:
                current[j] = i
                continue

            current[j] = min(
                previous.get(j, inf) + 1,
                current.get(j - 1, inf) + 1,
                previous.get(j - 1, inf) + (a[i - 1] != b[j - 1])
            )

        previous = current

    return previous.get(m, inf)

def find_occurrences(sequence, motif, limit=3):
    length = len(motif)
    positions = []

    for start in range(len(sequence)):
        best_distance = limit + 1

        min_length = max(1, length - limit)
        max_length = min(len(sequence) - start, length + limit)

        for window_length in range(min_length, max_length + 1):
            fragment = sequence[start:start + window_length]

            distance = edit_distance(motif, fragment, limit)

            best_distance = min(best_distance, distance)

            if best_distance == 0:
                break

        if best_distance <= limit:
            positions.append(start)

    if not positions:
        return 0

    occurrences = 1
    previous_position = positions[0]

    for position in positions[1:]:
        if position - previous_position > limit:
            occurrences += 1

        previous_position = position

    return occurrences

candidates = set()

for length in range(32, 41):
    fragments = {
        seq1[i:i + length]
        for i in range(len(seq1) - length + 1)
    }

    for fragment in fragments:
        if fragment in seq2:
            candidates.add(fragment)

if not candidates:
    raise ValueError(
        "Nie znaleziono wspólnego dokładnego fragmentu długości 32-40."
    )

best_result = None

for motif in candidates:
    count1 = find_occurrences(seq1, motif)
    count2 = find_occurrences(seq2, motif)

    result = (min(count1, count2), count1 + count2, len(motif))

    if best_result is None or result > best_result[0]:
        best_result = (result, count1, count2, motif)

_, count1, count2, motif = best_result

print(count1, count2)