
import argparse
from Bio.PDB import PDBParser, PDBIO
from Bio.PDB.PDBIO import Select
from pathlib import Path

Atomy = {
    "A": {"P", "C4'", "N9", "C2", "C6"},
    "G": {"P", "C4'", "N9", "C2", "C6"},
    "C": {"P", "C4'", "N1", "C2", "C4"},
    "U": {"P", "C4'", "N1", "C2", "C4"}
}

class WybieranieAtomow(Select):

    def accept_residue(self, residue):
        return residue.resname.strip().upper() in Atomy

    def accept_atom(self, atom):
        residue = atom.get_parent()
        dozwolone_atomy = Atomy.get(residue.resname.strip().upper(), set())
        return atom.name.strip() in dozwolone_atomy

def main():

    parser = argparse.ArgumentParser(
        description="Konwersja struktury RNA do postaci gruboziarnistej"
    )

    parser.add_argument("--input", required=True, help="Plik wejściowy PDB")
    parser.add_argument("--output", required=True, help="Plik wyjściowy PDB")

    args = parser.parse_args()

    input_file = args.input
    output_file = args.output

    if not Path(input_file).is_file():
        parser.error(f"Plik wejściowy '{input_file}' nie istnieje")

    pdb_parser = PDBParser(QUIET=True)
    struktura = pdb_parser.get_structure("RNA", input_file)

    wybor = WybieranieAtomow()

    reszty_count = 0
    atomy_count = 0

    for model in struktura:
        for lancuch in model:
            for reszta in lancuch:
                if wybor.accept_residue(reszta):
                    reszty_count += 1
                    for atom in reszta:
                        if wybor.accept_atom(atom):
                            atomy_count += 1

    io = PDBIO()
    io.set_structure(struktura)
    io.save(output_file, select=wybor)

    print("Konwersja zakończyła się pomyślnie.")
    print(f"Liczba zachowanych nukleotydów: {reszty_count}")
    print(f"Liczba zachowanych atomów: {atomy_count}")
    print(f"Plik wyjściowy zapisano jako: {output_file}")

if __name__ == "__main__":
    main()
