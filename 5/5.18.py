#16.11.
#comparing strings online
from Bio import Entrez, SeqIO
from Bio.Align import PairwiseAligner, substitution_matrices
import numpy as np
from pathlib import Path

Entrez.email = "ania_gruca@interia.pl"


id1, id2 = input().split()

def get_sequence(accession):
    with Entrez.efetch(
        db="nucleotide",
        id=accession,
        rettype="fasta",
        retmode="text"
    ) as handle:
        record = SeqIO.read(handle, "fasta")

    return str(record.seq).upper().replace("U", "T")

seq1 = get_sequence(id1)
seq2 = get_sequence(id2)

matrix_file = Path(__file__).with_name("DNAfull.txt")

with open(matrix_file, encoding="utf-8-sig") as file:
    lines = [line.split() for line in file if line.strip()]

letters = "".join(lines[0])

data = np.array([
    [int(value) for value in row[1:]]
    for row in lines[1:]
])

matrix = substitution_matrices.Array(
    alphabet=letters,
    dims=2,
    data=data
)

aligner = PairwiseAligner()
aligner.mode = "global"
aligner.substitution_matrix = matrix


#kary za luki
aligner.open_internal_insertion_score = -10
aligner.extend_internal_insertion_score = -1

aligner.open_internal_deletion_score = -10
aligner.extend_internal_deletion_score = -1

aligner.open_left_insertion_score = -10
aligner.extend_left_insertion_score = -1

aligner.open_left_deletion_score = -10
aligner.extend_left_deletion_score = -1

aligner.open_right_insertion_score = -10
aligner.extend_right_insertion_score = -1

aligner.open_right_deletion_score = -10
aligner.extend_right_deletion_score = -1

score = aligner.score(seq1, seq2)

print(round(score))
