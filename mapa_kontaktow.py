from Bio.PDB import PDBList, PDBParser
import numpy as np
import matplotlib.pyplot as plt

pdb_id = "4YWO"

# Pobranie pliku struktury 
pdbl = PDBList()
plik_pdb = pdbl.retrieve_pdb_file(pdb_id, pdir="pdb_data", file_format="pdb")

# 2. Wczytanie struktury do obiektu Biopythona
parser = PDBParser(QUIET=True)  # QUIET=True wycisza drobne ostrzeżenia formatu PDB
structure = parser.get_structure(pdb_id, plik_pdb)
model = structure[0]
ca_coords = []

for chain in model:
    for residue in chain:
        if residue.id[0] == " " and "CA" in residue:
            ca_coords.append(residue["CA"].get_coord())
ca_coords = np.array(ca_coords)
print("Liczba reszt (n):", len(ca_coords))
print("Kształt tablicy współrzędnych:", ca_coords.shape)

# 3. Macierz odległości Euklidesowych (wymiary n x n)
diff = ca_coords[:, np.newaxis, :] - ca_coords[np.newaxis, :, :]
dist_matrix = np.linalg.norm(diff, axis=-1)
print("Kształt macierzy odległości:", dist_matrix.shape)
print("Maksymalna odległość w macierzy (Å):", np.max(dist_matrix))
print("Wartość na przekątnej [0, 0]:", dist_matrix[0, 0])

# 4. Binarna mapa kontaktów (próg 8 Å)
threshold = 8.0
contact_map = (dist_matrix <= threshold).astype(int)
print("Kształt mapy kontaktów:", contact_map.shape)
print("Liczba jedynek w macierzy:", np.sum(contact_map == 1))
print("Liczba zer w macierzy:", np.sum(contact_map == 0))

# 5. Wizualizacja mapy kontaktów jako wykres punktowy (scatter plot)
rows, cols = np.where(contact_map == 1)
plt.figure(figsize=(7, 7))
plt.scatter(cols, rows, s=2, color="black")
plt.title(f"Mapa kontaktów dla {pdb_id} (próg <= {threshold} Å, atom CA)")
plt.xlabel("Indeks reszty (j)")
plt.ylabel("Indeks reszty (i)")
plt.gca().set_aspect("equal")
plt.gca().invert_yaxis()
plt.tight_layout()
plt.show()