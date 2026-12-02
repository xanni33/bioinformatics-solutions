#23.11.
"""
    1. BLASTN: sekwencja DNA -> baza core_nt
    2. BLASTP: sekwencja bialkowa -> baza swissprot
    3. TBLASTX: rhodopsyna czlowieka NM_000539.3 -> baza core_nt
"""
from pathlib import Path
import time
import sys
from Bio import Entrez, SeqIO
from Bio.Blast import NCBIWWW, NCBIXML

EMAIL = "ania_gruca@interia.pl"
OUTPUT_DIR = Path("wyniki_blast")
HITLIST_SIZE = 10
EXPECT_VALUE = 10.0

# True  - zapytania do NCBI i pobrsnie nowych wynikow
# False - wczytanie istniejacych plikow XML z katalogu wyniki_blast
RUN_NEW_BLASTS = True

Entrez.email = EMAIL
NCBIWWW.email = EMAIL

DNA_SEQUENCE = """
GTACCTTGATTTCGTATTCTGAGAGGCTGCTGCTTAGCGGTAGCCCCTTGGTTTCCGTGGCAACGGAAAA
GCGCGGGAATTACAGATAAATTAAAACTGCGACTGCGCGGCGTGAGCTCGCTGAGACTTCCTGGACGGGG
GACAGGCTGTGGGGTTTCTCAGATAACTGGGCCCCTGCGCTCAGGAGGCCTTCACCCTCTGCTCTGGGTA
AAGTTCATTGGAACAGAAAGAAATGGATTTATCTGCTCTTCGCGTTGAAGAAGTACAAAATGTCATTAAT
GCTATGCAGAAAATCTTAGAGTGTCCCATCTGTCTGGAGTTGATCAAGGAACCTGTCTCCACAAAGTGTG
ACCACATATTTTGCAAATTTTGCATGCTGAAACTTCTCAACCAGAAGAAAGGGCCTTCACAGTGTCCTTT
ATGTAAGAATGATATAACCAAAAGGAGCCTACAAGAAAGTACGAGATTTAGTCAACTTGTTGAAGAGCTA
TTGAAAATCATTTGTGCTTTTCAGCTTGACACAGGTTTGGAGTATGCAAACAGCTATAATTTTGCAAAAA
AGGAAAATAACTCTCCTGAACATCTAAAAGATGAAGTTTCTATCATCCAAAGTATGGGCTACAGAAACCG
TGCCAAAAGACTTCTACAGAGTGAACCCGAAAATCCTTCCTTGCAGGAAACCAGTCTCAGTGTCCAACTC
TCTAACCTTGGAACTGTGAGAACTCTGAGGACAAAGCAGCGGATACAACCTCAAAAGACGTCTGTCTACA
TTGAATTGGGATCTGATTCTTCTGAAGATACCGTTAATAAGGCAACTTATTGCAGTGTGGGAGATCAAGA
ATTGTTACAAATCACCCCTCAAGGAACCAGGGATGAAATCAGTTTGGATTCTGCAAAAAAGGCTGCTTGT
GAATTTTCTGAGACGGATGTAACAAATACTGAACATCATCAACCCAGTAATAATGATTTGAACACCACTG
AGAAGCGTGCAGCTGAGAGGCATCCAGAAAAGTATCAGGGTAGTTCTGTTTCAAACTTGCATGTGGAGCC
ATGTGGCACAAATACTCATGCCAGCTCATTACAGCATGAGAACAGCAGTTTATTACTCACTAAAGACAGA
ATGAATGTAGAAAAGGCTGAATTCTGTAATAAAAGCAAACAGCCTGGCTTAGCAAGGAGCCAACATAACA
GATGGGCTGGAAGTAAGGAAACATGTAATGATAGGCGGACTCCCAGCACAGAAAAAAAGGTAGATCTGAA
TGCTGATCCCCTGTGTGAGAGAAAAGAATGGAATAAGCAGAAACTGCCATGCTCAGAGAATCCTAGAGAT
ACTGAAGATGTTCCTTGGATAACACTAAATAGCAGCATTCAGAAAGTTAATGAGTGGTTTTCCAGAAGTG
ATGAACTGTTAGGTTCTGATGACTCACATGATGGGGAGTCTGAATCAAATGCCAAAGTAGCTGATGTATT
GGACGTTCTAAATGAGGTAGATGAATATTCTGGTTCTTCAGAGAAAATAGACTTACTGGCCAGTGATCCT
CATGAGGCTTTAATATGTAAAAGTGAAAGAGTTCACTCCAAATCAGTAGAGAGTAATATTGAAGACAAAA
TATTTGGGAAAACCTATCGGAAGAAGGCAAGCCTCCCCAACTTAAGCCATGTAACTGAAAATCTAATTAT
AGGAGCATTTGTTACTGAGCCACAGATAATACAAGAGCGTCCCCTC
"""

PROTEIN_SEQUENCE = """
MKSILDGLADTTFRTITTDLLGSPFQEKMTAGDNPQLVPADQVNITEFYNKSLSSFKENEENIQCGENFM
DIECFMVLNPSQQLAIAVLSLTLGTFTVLENLLVLCVILHSRSLRCRPSYHFIGSLAVADLLGSVIFVYS
SFIDFHVFHRKDSRNVFLFKLGGVTASFTASVGSLFLTAIDRYISIHRPLAYKRIVTRPKAVVAFCLMWTI
AIVIAVLPLLGWNCEKLQSVCSDIFPHIDETYLMFWIGVTSVLLLFIVYAYMYILWKAHSHAVRMIQRGT
QKSIIIHTSEDGKVQVTRPDQARMDIRLAKTLVLILVVLIICWGPLLAIMVYDVFGKMNKLIKTVFAFCS
MLCLLNSTVNPIIYALRSKDLRHAFRSMFPSCEGTAQPLDNSMGDSDCLHKHANNAASVHRAAESCIKST
VKIAKVTMSVSTDTSAEAL
"""

#pomocne funkcje do glownej czesci programu
def clean_sequence(sequence):
    return "".join(str(sequence).split()).upper()


def run_blast(program, database, sequence, output_file):
    output_file = Path(output_file)

    if not RUN_NEW_BLASTS and output_file.exists():
        print(f"\nZnaleziono gotowy plik: {output_file}")
        return

    print("\n" + "=" * 72)
    print(f"Uruchomienie {program.upper()} | baza: {database}")
    print(f"Dlugosc sekwencji zapytania: {len(sequence)}")
    print("Zapytanie zostalo wyslane do NCBI (oczekiwanie na wynik)")

    try:
        result_handle = NCBIWWW.qblast(
            program,
            database,
            sequence,
            format_type="XML",
            hitlist_size=HITLIST_SIZE,
            expect=EXPECT_VALUE
        )

        xml_result = result_handle.read()
        result_handle.close()

        if not xml_result.strip():
            raise RuntimeError("NCBI zwrocilo pusty wynik.")

        output_file.parent.mkdir(parents=True, exist_ok=True)
        output_file.write_text(xml_result, encoding="utf-8")

        print(f"Wynik zapisano w pliku: {output_file}")

    except Exception as error:
        print(f"Blad podczas wykonywania {program.upper()}: {error}")
        raise


def display_blast_results(xml_file, program_name):
    print("\n" + "#" * 72)
    print(f"WYNIKI {program_name}")
    print("#" * 72)

    with open(xml_file, "r", encoding="utf-8") as handle:
        records = NCBIXML.parse(handle)

        record_count = 0
        for record in records:
            record_count += 1
            print(f"\nZapytanie: {record.query}")
            print(f"Dlugosc zapytania: {record.query_length}")

            if not record.alignments:
                print("Nie znaleziono dopasowan.")
                continue

            for hit_number, alignment in enumerate(record.alignments, start=1):
                print("\n" + "-" * 72)
                print(f"Dopasowanie nr {hit_number}")
                print("Opis:", alignment.title)
                print("Dlugosc sekwencji w bazie:", alignment.length)

                for hsp_number, hsp in enumerate(alignment.hsps, start=1):
                    identity_percent = (
                        100.0 * hsp.identities / hsp.align_length
                        if hsp.align_length else 0.0
                    )

                    print(f"\n  HSP nr {hsp_number}")
                    print("  Score:", hsp.score)
                    print("  E-value:", hsp.expect)
                    print(
                        f"  Identities: {hsp.identities}/{hsp.align_length} "
                        f"({identity_percent:.2f}%)"
                    )
                    print("  Gaps:", hsp.gaps)

                    # w TBLASTX ramki odczytu zapisane jako para:
                    # (ramka query, ramka subject).
                    if getattr(hsp, "frame", None):
                        print("  Ramki odczytu (query, subject):", hsp.frame)

                    print("  Query:  ", hsp.query[:100])
                    print("  Match:  ", hsp.match[:100])
                    print("  Subject:", hsp.sbjct[:100])

        if record_count == 0:
            print("Plik XML nie zawiera rekordow BLAST.")


def fetch_rhodopsin():
    print("\nPobieranie sekwencji rhodopsyny NM_000539.3 z NCBI Entrez.")

    try:
        handle = Entrez.efetch(
            db="nuccore",
            id="NM_000539.3",
            rettype="fasta",
            retmode="text"
        )
        try:
            record = SeqIO.read(handle, "fasta")
        finally:
            handle.close()

        sequence = clean_sequence(record.seq)

        print("Pobrano:", record.description)
        print("Dlugosc sekwencji:", len(sequence), "nt")

        return sequence

    except Exception as error:
        print("Nie udalo sie pobrac rhodopsyny:", error)
        raise


def main():
    OUTPUT_DIR.mkdir(parents=True, exist_ok=True)

    dna = clean_sequence(DNA_SEQUENCE)
    protein = clean_sequence(PROTEIN_SEQUENCE)

    if not dna or any(base not in "ACGTN" for base in dna):
        raise ValueError("Sekwencja DNA zawiera nieprawidlowe znaki.")

    valid_amino_acids = set("ACDEFGHIKLMNPQRSTVWYBXZJUO*")
    if not protein or any(aa not in valid_amino_acids for aa in protein):
        raise ValueError("Sekwencja bialkowa zawiera nieprawidlowe znaki.")

    blastn_file = OUTPUT_DIR / "wynik_blastn.xml"

    run_blast(
        program="blastn",
        database="core_nt",
        sequence=dna,
        output_file=blastn_file
    )
    display_blast_results(blastn_file, "BLASTN - identyfikacja genu")

    time.sleep(5)


    blastp_file = OUTPUT_DIR / "wynik_blastp.xml"

    run_blast(
        program="blastp",
        database="swissprot",
        sequence=protein,
        output_file=blastp_file
    )
    display_blast_results(blastp_file, "BLASTP - identyfikacja bialka")

    time.sleep(5)


    rhodopsin_sequence = fetch_rhodopsin()
    tblastx_file = OUTPUT_DIR / "wynik_tblastx.xml"

    run_blast(
        program="tblastx",
        database="core_nt",
        sequence=rhodopsin_sequence,
        output_file=tblastx_file
    )
    display_blast_results(tblastx_file, "TBLASTX - rhodopsyna")

    print("\n" + "=" * 72)
    print(f"Pliki XML z wynikami znajduja sie w katalogu: {OUTPUT_DIR.resolve()}")


if __name__ == "__main__":
    main()