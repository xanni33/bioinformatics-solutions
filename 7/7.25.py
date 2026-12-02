#30.11. multiple alignment
from itertools import product

def multiple_alignment(strings):
    n = len(strings)
    lengths = [len(s) for s in strings]

    dp = {}
    backtrack = {}

    dp[(0, 0, 0, 0)] = 0

    for state in product(*(range(l + 1) for l in lengths)):
        if state == (0, 0, 0, 0):
            continue

        best_score = float('-inf')
        best_prev = None

        for mask in product((0, 1), repeat=n):
            if not any(mask):
                continue

            prev = tuple(state[i] - mask[i] for i in range(n))

            if any(x < 0 for x in prev):
                continue

            if prev not in dp:
                continue

            chars = [
                strings[i][prev[i]] if mask[i] else '-'
                for i in range(n)
            ]

            score = 0
            for i in range(n):
                for j in range(i + 1, n):
                    if chars[i] != chars[j]:
                        score -= 1

            candidate = dp[prev] + score

            if candidate > best_score:
                best_score = candidate
                best_prev = prev

        dp[state] = best_score
        backtrack[state] = best_prev

    aligned = [''] * n
    state = tuple(lengths)

    while state != (0, 0, 0, 0):
        prev = backtrack[state]

        for i in range(n):
            if state[i] > prev[i]:
                aligned[i] += strings[i][prev[i]]
            else:
                aligned[i] += '-'

        state = prev

    aligned = [s[::-1] for s in aligned]

    return dp[tuple(lengths)], aligned


strings = []
current = ''

with open("datasets/input.txt", "r", encoding="utf-8-sig") as f:
    for line in f:
        line = line.strip()
        if line.startswith('>'):
            if current:
                strings.append(current)
            current = ''
        else:
            current += line

    if current:
        strings.append(current)

score, alignment = multiple_alignment(strings)

print(score)
for s in alignment:
    print(s)