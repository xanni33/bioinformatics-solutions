#09.11.
#edit distance
def edit_distance(s1, s2):
    n = len(s1)
    m = len(s2)

    dp = [[0] * (m + 1) for _ in range(n + 1)]

    for i in range(n + 1):
        dp[i][0] = i

    for j in range(m + 1):
        dp[0][j] = j

    for i in range(1, n + 1):
        for j in range(1, m + 1):
            cost = 0 if s1[i - 1] == s2[j - 1] else 1

            dp[i][j] = min(
                dp[i - 1][j] + 1,
                dp[i][j - 1] + 1,
                dp[i - 1][j - 1] + cost
            )

    return dp[n][m]


sequences = []
current_sequence = ""

with open("datasets/edit.txt", "r", encoding="utf-8-sig") as file:
    for line in file:
        line = line.strip()

        if not line:
            continue

        if line.startswith(">"):
            if current_sequence:
                sequences.append(current_sequence)

            current_sequence = ""
        else:
            current_sequence += line

if current_sequence:
    sequences.append(current_sequence)

s1, s2 = sequences


print(edit_distance(s1, s2))
