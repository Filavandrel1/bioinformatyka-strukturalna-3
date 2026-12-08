
import argparse
from Bio.PDB import PDBParser, PDBIO, Superimposer
from pathlib import Path

Atomy = {
    "A": {"P", "C4'", "N9", "C2", "C6"},
    "G": {"P", "C4'", "N9", "C2", "C6"},
    "C": {"P", "C4'", "N1", "C2", "C4"},
    "U": {"P", "C4'", "N1", "C2", "C4"}
}

def main():

    parser = argparse.ArgumentParser(
        description="Odbudowa struktury pełnoatomowej RNA z postaci gruboziarnistej"
    )

    parser.add_argument("--input", required=True, help="Plik wejściowy PDB")
    parser.add_argument("--output", required=True, help="Plik wyjściowy PDB")

    args = parser.parse_args()

    input_file = args.input
    output_file = args.output

    if not Path(input_file).is_file():
        parser.error(f"Plik wejściowy '{input_file}' nie istnieje")

    pdb_parser = PDBParser(QUIET=True)

    szablony = {}
    for nazwa in Atomy:
        szablon = pdb_parser.get_structure(nazwa, f"templates/{nazwa}.pdb")
        szablony[nazwa] = list(szablon.get_residues())[0]

    struktura = pdb_parser.get_structure("RNA", input_file)

    reszty_count = 0
    atomy_count = 0

    for model in struktura:
        for lancuch in model:
            for reszta in lancuch:
                nazwa = reszta.resname.strip().upper()
                if nazwa not in szablony:
                    continue
                szablon = szablony[nazwa]

                atomy_cg = []
                atomy_szablonu = []
                for atom in reszta:
                    atomy_cg.append(atom)
                    atomy_szablonu.append(szablon[atom.get_id()])

                pozostale = []
                for atom in szablon:
                    if atom.get_id() in Atomy[nazwa]:
                        continue
                    if atom.get_id() in ("OP1", "OP2") and "P" not in reszta:
                        continue
                    pozostale.append(atom.copy())

                super_imposer = Superimposer()
                super_imposer.set_atoms(atomy_cg, atomy_szablonu)
                super_imposer.apply(pozostale)

                for atom in pozostale:
                    reszta.add(atom)

                reszty_count += 1
                atomy_count += len(reszta)

    io = PDBIO()
    io.set_structure(struktura)
    io.save(output_file)

    print("Odbudowa zakończyła się pomyślnie.")
    print(f"Liczba odbudowanych nukleotydów: {reszty_count}")
    print(f"Liczba atomów po odbudowie: {atomy_count}")
    print(f"Plik wyjściowy zapisano jako: {output_file}")

if __name__ == "__main__":
    main()
