
def affine_alignment(s1, s2):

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

    gap_open = 11
    gap_extend = 1

    NEG = -10**9

    M = [[NEG] * (m + 1) for _ in range(n + 1)]
    X = [[NEG] * (m + 1) for _ in range(n + 1)]
    Y = [[NEG] * (m + 1) for _ in range(n + 1)]

    ptr_M = [[None] * (m + 1) for _ in range(n + 1)]
    ptr_X = [[None] * (m + 1) for _ in range(n + 1)]
    ptr_Y = [[None] * (m + 1) for _ in range(n + 1)]

    M[0][0] = 0

    for i in range(1, n + 1):
        X[i][0] = -gap_open - (i - 1) * gap_extend
        ptr_X[i][0] = "M" if i == 1 else "X"

    for j in range(1, m + 1):
        Y[0][j] = -gap_open - (j - 1) * gap_extend
        ptr_Y[0][j] = "M" if j == 1 else "Y"

    for i in range(1, n + 1):
        for j in range(1, m + 1):

            candidates = [
                (M[i - 1][j - 1], "M"),
                (X[i - 1][j - 1], "X"),
                (Y[i - 1][j - 1], "Y")
            ]

            best_score, best_state = max(candidates)

            M[i][j] = (
                best_score
                + blosum[s1[i - 1]][s2[j - 1]]
            )

            ptr_M[i][j] = best_state

            candidates = [
                (M[i - 1][j] - gap_open, "M"),
                (X[i - 1][j] - gap_extend, "X")
            ]

            X[i][j], ptr_X[i][j] = max(candidates)

            candidates = [
                (M[i][j - 1] - gap_open, "M"),
                (Y[i][j - 1] - gap_extend, "Y")
            ]

            Y[i][j], ptr_Y[i][j] = max(candidates)

    final_candidates = [
        (M[n][m], "M"),
        (X[n][m], "X"),
        (Y[n][m], "Y")
    ]

    score, state = max(final_candidates)

    aligned_s1 = []
    aligned_s2 = []

    i = n
    j = m

    while i > 0 or j > 0:

        if state == "M":
            aligned_s1.append(s1[i - 1])
            aligned_s2.append(s2[j - 1])

            state = ptr_M[i][j]

            i -= 1
            j -= 1

        elif state == "X":
            aligned_s1.append(s1[i - 1])
            aligned_s2.append("-")

            state = ptr_X[i][j]

            i -= 1

        elif state == "Y":
            aligned_s1.append("-")
            aligned_s2.append(s2[j - 1])

            state = ptr_Y[i][j]

            j -= 1

    aligned_s1.reverse()
    aligned_s2.reverse()

    return score, "".join(aligned_s1), "".join(aligned_s2)


sequences = []
current_sequence = ""

with open("datasets\input3.txt", "r", encoding="utf-8-sig") as file:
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

score, aligned_s1, aligned_s2 = affine_alignment(s1, s2)

print(score)
print(aligned_s1)
print(aligned_s2)