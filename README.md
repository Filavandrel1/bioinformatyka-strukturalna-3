# Przetwarzanie struktur 3D cząsteczek biologicznych z wykorzystaniem Biopython

## Wymagania

- Python 3
- Biblioteki: `biopython`, `numpy`, `matplotlib`

## Instalacja

```bash
python3 -m pip install biopython numpy matplotlib
```

> Na Windows zamiast `python3` należy używać `python`.

## Zawartość katalogu

| Plik / katalog | Opis |
| --- | --- |
| `mapa_kontaktow.py` | Zadanie 1 – mapa kontaktów białka |
| `Zad2Struktury.py` | Zadanie 2 – wykres Ramachandrana |
| `konwersja.py` | Zadanie 3 – konwersja struktury pełnoatomowej do postaci gruboziarnistej |
| `odbudowa.py` | Zadanie 3 – odbudowa struktury pełnoatomowej |
| `430d.pdb` | Struktura RNA o identyfikatorze PDB 430D (dane wejściowe do zadania 3) |
| `templates/` | Szablony nukleotydów `A.pdb`, `C.pdb`, `G.pdb`, `U.pdb` |

---

## Zadanie 1 – Mapa kontaktów białka

Skrypt pobiera strukturę białka z bazy PDB, oblicza odległości między atomami węgla alfa (CA) oraz rysuje binarną mapę kontaktów.

### Uruchomienie

```bash
python3 mapa_kontaktow.py
```

### Konfiguracja

Parametry ustawia się w pliku `mapa_kontaktow.py`:

- `pdb_id` – identyfikator białka w bazie PDB (domyślnie `4YWO`),
- `threshold` – maksymalna odległość uznawana za kontakt w angstremach (domyślnie `8.0`).

### Działanie

Skrypt zapisuje plik PDB w folderze `pdb_data`, wyświetla w konsoli podstawowe statystyki macierzy oraz otwiera okno z wykresem mapy kontaktów.

---

## Zadanie 2 – Wykres Ramachandrana

Skrypt oblicza kąty torsyjne phi i psi dla białka 4YWO i przedstawia je na wykresie Ramachandrana.

### Uruchomienie

W katalogu, w którym znajduje się skrypt:

```bash
python3 Zad2Struktury.py
```

Jeśli w katalogu nie ma pliku `4YWO.pdb`, skrypt automatycznie pobierze go z bazy PDB. Skrypt można też uruchomić w Google Colab (`pip install biopython matplotlib`).

### Oczekiwany rezultat

Wykres punktowy phi/psi w zakresie od -180° do 180°, zapisany jako `WykresR.png`. Analizowany jest pierwszy model i wszystkie ciągłe standardowe fragmenty peptydowe, a reszty bez obu kątów są pomijane.

---

## Zadanie 3 – Reprezentacja gruboziarnista RNA

W reprezentacji gruboziarnistej zachowywane są atomy:

- puryny (A, G): `N9`, `C2`, `C6`,
- pirymidyny (C, U): `N1`, `C2`, `C4`,
- szkielet (wszystkie reszty): `P`, `C4'`.

### Konwersja do postaci gruboziarnistej

W jednym folderze powinny znajdować się `konwersja.py` oraz `430d.pdb`. Nazwę pliku wyjściowego podaje się podczas uruchamiania.

```bash
python3 konwersja.py --input 430d.pdb --output 430d_cg.pdb
```

Oczekiwany rezultat:

```text
Konwersja zakończyła się pomyślnie.
Liczba zachowanych nukleotydów: 28
Liczba zachowanych atomów: 139
Plik wyjściowy zapisano jako: 430d_cg.pdb
```

### Odbudowa struktury pełnoatomowej

W jednym folderze powinny znajdować się `odbudowa.py`, plik `430d_cg.pdb` utworzony przez `konwersja.py` oraz katalog `templates` z szablonami `A.pdb`, `C.pdb`, `G.pdb`, `U.pdb`. Szablony to reszty wycięte ze struktury 430D (G2, U4, C6, A9).

```bash
python3 odbudowa.py --input 430d_cg.pdb --output 430d_rec.pdb
```

Oczekiwany rezultat:

```text
Odbudowa zakończyła się pomyślnie.
Liczba odbudowanych nukleotydów: 28
Liczba atomów po odbudowie: 601
Plik wyjściowy zapisano jako: 430d_rec.pdb
```
