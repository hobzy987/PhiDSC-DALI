# PhiDSC-DALI
PhiDsc, a novel statistical method developed based on the hypothesis that, functional mutations in a recurrently aberrant gene family can guide the identification of mutated residues in the family’s individual genes, with potential functional relevance. PhiDsc combines 3D structural alignment of related proteins with recurrence data for their mutated residues, to calculate the probability of randomness of the proposed mutation.

This repository holds the PhiDsc Python scripts together with a copy of DaliLite.v5, the program used for the 3D structural alignment.

## How it works

Running `result.py` runs the whole pipeline. Each script imports the one before it, and each does its work when imported.

1. `Readfamily.py` asks for a protein name, finds its family in `similar.txt` and keeps the human members.
2. `Filter_PDB.py` picks one PDB structure and chain for each family member, using `pdb_chain_uniprot.csv`, `wild_pdb_id.txt` and protein lengths fetched from UniProt.
3. `DALI_Align.py` downloads the chosen structures from the RCSB PDB file server into `PDBIDs/`, converts them with DaliLite (`import.pl`, output in `DAT/`), aligns every family member with the input protein (`dali.pl`) and reads the alignment files.
4. `Biomuta_data_retrieve.py` reads the mutated positions and their counts from `biomuta-master.csv` and the hotspot positions from `hotspots_v2.csv`, using `hugo_to_uniprot.txt` to match gene symbols to UniProt IDs.
5. `Matrix_Dali.py` builds a score matrix: for every aligned position and family member, not mutated, mutated, or hotspot.
6. `probability_scores.py` calculates one probability per position from that matrix.
7. `result.py` applies the threshold, writes the result table to an HTML file named after the input protein's PDB ID, and opens it in the web browser.

## Requirements

- Ubuntu. The DaliLite programs in `DaliLite.v5/bin` are compiled for 64-bit Linux.
- Python 3.8, with the packages in `requirements.txt` (`numpy`, `pandas`, `requests`, `urllib3`):

      pip install -r requirements.txt

- Perl, to run the DaliLite scripts `import.pl` and `dali.pl`.
- Internet access to UniProt and to the RCSB PDB file server.

## Data files

Included in this repository and read by the pipeline:

| File | Used for |
|---|---|
| `similar.txt` | UniProt protein family list |
| `pdb_chain_uniprot.csv` | PDB chain to UniProt mapping |
| `wild_pdb_id.txt` | list of PDB IDs that are preferred when a structure is chosen |
| `hotspots_v2.csv` | known mutation hotspot positions per gene |
| `hugo_to_uniprot.txt` | gene symbol to UniProt ID mapping |

`UniProt_to_PDB.txt` is read only by one of the older scripts in `legacy/`.

**Not included:** the BioMuta mutation dataset. Download it from https://hive.biochemistry.gwu.edu/prd//biomuta/content/biomuta-master.csv and place `biomuta-master.csv` in the root of this repository.

## How to run

1. Clone the repository and keep the folder name `PhiDSC-DALI`. The scripts change directory to `../PhiDSC-DALI`, so they must be started from inside a folder with that name.
2. Git does not store the DaliLite scripts and programs as executable. On Linux, make them executable after cloning:

       chmod +x DaliLite.v5/bin/*

3. Place `biomuta-master.csv` in the repository root (see above).
4. From the repository root, run:

       python3 result.py

5. When asked `Type The Name of Your Protein:`, type the protein's UniProt entry name without the `_HUMAN` ending. The script adds `_HUMAN` itself, so only human proteins can be used.

The run writes downloaded structures to `PDBIDs/`, DaliLite data files to `DAT/`, DaliLite alignment files (`.txt`) and the HTML report to the repository root.

## Repository layout

| Path | Contents |
|---|---|
| `*.py` in the root | the PhiDsc pipeline (7 scripts) |
| `legacy/` | older scripts from an earlier version that used the TM-align web server; not used by `result.py` |
| `DaliLite.v5/` | third-party structure alignment program (see below) |
| `DAT/` | empty folder that DaliLite fills during a run |
| `*.txt`, `*.csv` in the root | data files (see above) |

## Third-party software

- `DaliLite.v5/` is third-party software by Liisa Holm. Its source code is unmodified. The folder also includes binaries compiled on Ubuntu: the programs in `DaliLite.v5/bin` carry the compiler string "GCC: (Ubuntu 9.4.0-1ubuntu1~20.04.1) 9.4.0".
- DaliLite contains the DSSP program (CMBI version), which has its own copyright notice in `DaliLite.v5/src/dsspcmbi/COPYRIGHT`.
- The Python scripts in the root of this repository (and in `legacy/`) are the repository owner's own work.

## Licence

- The PhiDsc Python scripts are licensed under the GNU General Public License version 3 (see `LICENSE`). Copyright Mohamad Hoballa.
- DaliLite.v5 is separate third-party software by Liisa Holm under the GNU General Public License version 3 (see `DaliLite.v5/COPYING`).

## Citation

Hoballa MH, Eslahchi C. "Structural Comparison for Identifying Protein Hotspots Using PhiDsc Method." Journal of Applied Biotechnology Reports, 2023; 10(4):1156-1168.
