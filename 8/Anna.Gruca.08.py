"""
(3.)Dlaczego pobieramy sekwencje aminokwasowe, a nie nukleotydowe?

Aminokwasy lepiej pokazują podobieństwo funcjonalne białek, kod genetyczny jest zdegenerowany, co oznacza,
że różne kodony mogą kodować ten sam aminokwas,sekwencje białkowe są mniej podatne na pozorne różnice
wynikające z mutacji oraz ewolucyjne zmiany w białkach można często łatwiej porównać między odległymi organizmami.
"""

from Bio import AlignIO, Phylo
from Bio.Phylo.TreeConstruction import (
    DistanceCalculator,
    DistanceTreeConstructor
)
import matplotlib.pyplot as plt


alignment = AlignIO.read("C:/Users/cp/PycharmProjects/bioinformatics/8/clustalo-I20261207-141126-0608-33657469-p1m.aln", "clustal")
print("dopasowanie wielosekwencyjne:")
print(alignment)

calculator = DistanceCalculator("identity")
distance_matrix = calculator.get_distance(alignment)
print("\nmacierz odległości:")
print(distance_matrix)

constructor = DistanceTreeConstructor()
tree = constructor.upgma(distance_matrix)
print("\ndrzewo filogenetyczne:")
Phylo.draw_ascii(tree)

Phylo.write(tree, "rhoTree.ph", "newick")
Phylo.draw(tree)
plt.show()


organisms = {
    "NP_061820.1": "Homo sapiens",
    "NP_001002068.1": "Danio rerio",
    "NP_001072946.1": "Gallus gallus",
    "NP_001385227.1": "Gallus gallus",
    "NP_001385228.1": "Gallus gallus",
    "NP_001183974.1": "Canis lupus familiaris",
    "NP_036971.1": "Rattus norvegicus",
    "XP_028701781.1": "Macaca mulatta",
    "XP_028701782.1": "Macaca mulatta",
    "NP_001065289.1": "Pan troglodytes",
    "XP_009450812.1": "Pan troglodytes",
    "XP_016812394.1": "Pan troglodytes",
    "NP_031834.1": "Mus musculus"
}

print("\nodległości między człowiekiem a pozostałymi organizmami:")

for terminal in tree.get_terminals():
    if terminal.name != "NP_061820.1":
        dist = tree.distance("NP_061820.1", terminal.name)
        organism_name = organisms.get(
            terminal.name,
            terminal.name
        )

        print(
            "Homo sapiens -",
            organism_name,
            "(" + terminal.name + "):",
            round(dist, 4)
        )


"""
(7.)Zapisz wnioski w przeprowadzonego eksperymentu. Czy uzyskane drzewo jest zgodne z Twoimi przewidywaniami?

W analizie wykorzystałam gen cytochormu c u wybranych gatunków (w tym człowieka, szympansa, myszy, psa, kury itd.)
Otrzymane drzewo pozwala porównać stopień podobieństwa ewolucyjnego między badanymi organizmami: organizmy posiadające 
bardziej podobne sekwencje aminokwasowe intuicyjnie powinny znajdować się bliżej siebie na drzewie, 
natomiast organizmy odleglejsze ewolucyjnie powinny wykazywać większe odległości i uzyskany wynik to potwierdza 
(np. grupując człowieka z szympansami, a danio izolując jako niepodobny reszcie czyli przewidywania pokrywają się z faktycznym pokrewieństwem ewolucyjnym).
"""