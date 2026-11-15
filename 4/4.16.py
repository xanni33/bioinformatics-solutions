#zmiana sposobu naliczania kar za luki; ten sam algorytm


def alignment_score(s1, s2):

    # macierz BLOSUM62
    blosum_text = """
       A  R  N  D  C  Q  E  G  H  I  L  K  M  F  P  S  T  W  Y  V
    A  4 -1 -2 -2  0 -1 -1  0 -2 -1 -1 -1 -1 -2 -1  1  0 -3 -2  0
    R -1  5  0 -2 -3  1  0 -2  0 -3 -2  2 -1 -3 -2 -1 -1 -3 -2 -3
    N -2  0  6  1 -3  0  0  0  1 -3 -3  0 -2 -3 -2  1  0 -4 -2 -3
    D -2 -2  1  6 -3  0  2 -1 -1 -3 -4 -1 -3 -3 -1  0 -1 -4 -3 -3
    C  0 -3 -3 -3  9 -3 -4 -3 -3 -1 -1 -3 -1 -2 -3 -1 -1 -2 -2 -1
    Q -1  1  0  0 -3  5  2 -2  0 -3 -2  1  0 -3 -1  0 -1 -2 -1 -2
    E -1  0  0  2 -4  2  5 -2  0 -3 -3  1 -2 -3 -1  0 -1 -3 -2 -2
    G  0 -2  0 -1 -3 -2 -2  6 -2 -4 -4 -2 -3 -3 -2  0 -2 -2 -3 -3
    H -2  0  1 -1 -3  0  0 -2  8 -3 -3 -1 -2 -1 -2 -1 -2 -2  2 -3
    I -1 -3 -3 -3 -1 -3 -3 -4 -3  4  2 -3  1  0 -3 -2 -1 -3 -1  3
    L -1 -2 -3 -4 -1 -2 -3 -4 -3  2  4 -2  2  0 -3 -2 -1 -2 -1  1
    K -1  2  0 -1 -3  1  1 -2 -1 -3 -2  5 -1 -3 -1  0 -1 -3 -2 -2
    M -1 -1 -2 -3 -1  0 -2 -3 -2  1  2 -1  5  0 -2 -1 -1 -1 -1  1
    F -2 -3 -3 -3 -2 -3 -3 -3 -1  0  0 -3  0  6 -4 -2 -2  1  3 -1
    P -1 -2 -2 -1 -3 -1 -1 -2 -2 -3 -3 -1 -2 -4  7 -1 -1 -4 -3 -2
    S  1 -1  1  0 -1  0  0  0 -1 -2 -2  0 -1 -2 -1  4  1 -3 -2 -2
    T  0 -1  0 -1 -1 -1 -1 -2 -2 -1 -1 -1 -1 -2 -1  1  5 -2 -2  0
    W -3 -3 -4 -4 -2 -2 -3 -2 -2 -3 -2 -3 -1  1 -4 -3 -2 11  2 -3
    Y -2 -2 -2 -3 -2 -1 -2 -3  2 -1 -1 -2 -1  3 -3 -2 -2  2  7 -1
    V  0 -3 -3 -3 -1 -2 -2 -3 -3  3  1 -2  1 -1 -2 -2  0 -3 -1  4
    """

    lines = blosum_text.strip().split("\n")
    amino_acids = lines[0].split()

    blosum = {}

    for line in lines[1:]:
        values = line.split()
        aa = values[0]
        scores = list(map(int, values[1:]))
        blosum[aa] = dict(zip(amino_acids, scores))

    n = len(s1)
    m = len(s2)
    gap = 5

    dp = [[0] * (m + 1) for _ in range(n + 1)]

    for i in range(1, n + 1):
        dp[i][0] = -gap

    for j in range(1, m + 1):
        dp[0][j] = -gap

    col_best = dp[0][:]

    for i in range(1, n + 1):
        row_best = dp[i][0]

        for j in range(1, m + 1):

            match = (
                dp[i - 1][j - 1]
                + blosum[s1[i - 1]][s2[j - 1]]
            )

            delete = col_best[j] - gap

            insert = row_best - gap

            dp[i][j] = max(match, delete, insert)

            row_best = max(row_best, dp[i][j])

            col_best[j] = max(col_best[j], dp[i][j])

    return dp[n][m]


sequences = []
current_sequence = ""

with open("datasets\input2.txt", "r", encoding="utf-8-sig") as file:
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

print(alignment_score(s1, s2))
