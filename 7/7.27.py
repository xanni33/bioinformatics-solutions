#consensus and profile
def consensus_and_profile(filename):
    sequences = []

    with open(filename, "r", encoding="utf-8-sig") as file:
        current = ""

        for line in file:
            line = line.strip()

            if line.startswith(">"):
                if current:
                    sequences.append(current)
                current = ""
            else:
                current += line

        if current:
            sequences.append(current)

    n = len(sequences[0])
    profile = {
        "A": [0] * n,
        "C": [0] * n,
        "G": [0] * n,
        "T": [0] * n
    }

    for sequence in sequences:
        for i, nucleotide in enumerate(sequence):
            profile[nucleotide][i] += 1

    consensus = ""

    for i in range(n):
        most_common = max(
            "ACGT",
            key=lambda nucleotide: profile[nucleotide][i]
        )
        consensus += most_common

    print(consensus)

    for nucleotide in "ACGT":
        print(nucleotide + ": " + " ".join(map(str, profile[nucleotide])))


consensus_and_profile("datasets/input3.txt")