import math
import os
import urllib.request
import matplotlib.pyplot as plt
from Bio.PDB import PDBParser, PPBuilder
from Bio.PDB.vectors import calc_dihedral

if not os.path.exists("4YWO.pdb"):
    urllib.request.urlretrieve("https://files.rcsb.org/download/4YWO.pdb","4YWO.pdb")

par = PDBParser(QUIET=True)
str = par.get_structure("4YWO", "4YWO.pdb")

phiv = []
psiv = []
ppb = PPBuilder()

for peptide in ppb.build_peptides(str[0]):
    for i in range(1, len(peptide) - 1):
        poa = peptide[i - 1]
        oba = peptide[i]
        naa = peptide[i + 1]
        c_prev = poa["C"].get_vector()
        n = oba["N"].get_vector()
        ca = oba["CA"].get_vector()
        c = oba["C"].get_vector()
        nna = naa["N"].get_vector()
        phi = calc_dihedral(c_prev, n, ca, c)
        psi = calc_dihedral(n, ca, c, nna)
        phiv.append(math.degrees(phi))
        psiv.append(math.degrees(psi))

plt.figure(figsize=(8, 8))
plt.scatter(phiv, psiv, s=12, alpha=0.65)

plt.xlabel("Phi (kąt torsyjny)")
plt.ylabel("Psi (kąt torsyjny)")
plt.title("Wykres Ramachandrana - 4YWO")

plt.xlim(-180, 180)
plt.ylim(-180, 180)

plt.xticks(range(-180, 181, 60))
plt.yticks(range(-180, 181, 60))

plt.grid(alpha=0.3)
plt.savefig("WykresR.png", dpi=300)
plt.show()