# UniFrag

UniFrag cuts finite cluster models out of metal-organic frameworks (MOFs), covalent organic frameworks (COFs) and proteins. It completes the ligands around the cut, caps the severed bonds with hydrogen, checks the electron count and formal charge, and writes fragments ready for DFT and other quantum-chemistry (QM) calculations.

<p align="center">
  <img src="assets/unifrag_workflow.png" alt="UniFrag workflow" width="100%">
</p>

For each structure UniFrag writes:

- a **normal** fragment: the metal node or COF core with its complete linkers;
- a **minimized** fragment: one linker kept whole and the others shortened, written when the normal fragment has more than 50 atoms;
- the separate **building blocks**: the capped linker and, for COFs, the capped node.

Input is CIF or SDF for MOFs and COFs, and PDB for proteins.

## Installation

UniFrag is a set of Python scripts; there is nothing to build. It was validated with Python 3.13.

```bash
git clone https://github.com/otayfuroglu/UniFrag.git
cd UniFrag
python -m venv .venv
source .venv/bin/activate
pip install -r requirements.txt
```

`requirements.txt` pins the tested versions. Protein mode also uses PDBFixer and OpenMM. They are distributed through conda, so for proteins create a conda environment instead of a `venv`, and install both there:

```bash
conda install -c conda-forge pdbfixer openmm
```

## Quick start

```bash
./run_example_mof.sh    # IRMOF-10 and MgMOF-74, a few minutes
./run_example_cof.sh    # COF-TpAzo
```

The results go to `example_output/<name>/`. Compare them with the reference files in `example/<name>/expected_output/`:

| Structure | Normal fragment | Minimized fragment | Building blocks |
|---|---|---|---|
| IRMOF-10 (Zn<sub>4</sub>O node) | 167 atoms, C84 H54 O25 Zn4 | 102 atoms, C49 H34 O15 Zn4 | linker, C14 H10 O4 |
| MgMOF-74 (infinite Mg–O rod) | 117 atoms, C48 H30 Mg3 O36 | 99 atoms, C42 H30 Mg3 O24 | linker, C8 H6 O6 |
| COF-TpAzo (two stacked layers) | 192 atoms, C90 H72 N24 O6 | 144 atoms, C66 H56 N16 O6 | linker, C24 H24 N8; node, C18 H18 N6 O6 |

Messages such as `moffragmentor node+linker failed` are expected for the MOF examples: UniFrag then uses its own fragmentation route.

## Running your own structures

```bash
# One structure
python unifrag.py path/to/structure.cif --kind mof

# A folder of structures, 8 at a time
python unifrag.py path/to/cif_folder --kind cof --nproc 8
```

Remove free solvent and resolve disorder in the CIF first. Structures with overlapping or missing atoms are rejected before fragmentation.

A folder run resumes where it stopped. Add `--overwrite` to start again.

### SDF input

```bash
python unifrag.py path/to/structure.sdf --kind mof
```

An SDF file has no unit cell, so UniFrag treats it as a finite piece of the framework. Use a CIF when you have one. For SDF:

- The piece must contain at least one complete node with its full linkers, 3D coordinates and all hydrogens. Files without these are rejected or give incomplete fragments.
- COFs give a single layer; the stacked two-layer fragment needs a unit cell. The separate COF building blocks can include partial linkers from the edge of the piece.
- Only the first molecule of a file is used.
- If a folder holds `X.cif` and `X.sdf`, only the CIF is used.

### Output files

Results are written to the folder that holds the input:

| File | Content |
|---|---|
| `fragments_collection.extxyz` | All accepted fragments, one frame each |
| `fragmentation_summary.csv` | Size and formula of the normal and minimized fragment of each structure, and whether each duplicates an earlier one |
| `fragments_quarantine.extxyz` | Fragments that could not be made closed-shell and neutral; review these by hand |
| `prescan_quarantine/`, `timed_out_structures/` | Input files that were rejected, or that ran past `--timeout` |

Raw, uncapped building blocks are also written to `mof_nodes_lib/`, `mof_linkers_lib/`, `cof_nodes_lib/` and `cof_linkers_lib/` in the current directory.

Each frame's comment line carries:

- `label=`: the file name plus `FragMof` or `FragCof`, followed by nothing (normal), `Min`, `OnlyLinker` or `OnlyNode`. Underscores are removed from the name.
- `charge=`: the total charge for the QM calculation, always 0.
- `capped_h=`: the indices, from 0, of the hydrogens UniFrag added.

### Options

| Option | Default | Meaning |
|---|---|---|
| `--kind` | `mof` | `mof`, `cof` or `bio` |
| `--radius` | `6.0` | Radius in Å around the central site used to select the core |
| `--nmetals` | `3` | Number of core metals for infinite-rod MOFs |
| `--center` | `-1` | Index of the central atom; `-1` chooses it automatically |
| `--cof-layer` | `auto` | COF stacking: `auto`, `monomer` or `dimer` |
| `--nproc` | `1` | Parallel processes in folder mode |
| `--timeout` | `300` | Seconds allowed per structure; `0` disables the limit |
| `--overwrite` | off | Discard earlier results in folder mode |

`--output`, `--output-dir` and `--minimize` are accepted but currently have no effect.

### Proteins

`--kind bio` cuts a protein chain into overlapping peptide windows and caps the cut ends with hydrogen.

```bash
python unifrag.py protein.pdb --kind bio --window-size 5 --stride 1 --ph 7.0
```

`--chain` selects the chain (default: the largest), and `--no-pdbfixer` skips the repair of missing atoms. The results are named `bio_fragments_collection.extxyz` and `bio_fragmentation_summary.csv`.

## Limitations

- **Check the added hydrogens by eye.** When two nitrogen atoms were bound to the same removed metal, their added hydrogens can end up only about 1.45 Å apart. When the CIF has an incomplete or disordered ring, an added hydrogen can point in the wrong direction. The charge check catches neither.
- The charge check assigns formal charges from the bonding pattern. Look at the fragments of a new structure type before starting expensive calculations.
- Open-shell metals still need the correct spin multiplicity in your QM input; UniFrag does not set it.

## Citation

A paper describing UniFrag is in preparation. Until it is published, please cite this repository.

## License

[MIT](LICENSE)
