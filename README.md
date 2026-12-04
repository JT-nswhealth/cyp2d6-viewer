# CYP2D6 3D Viewer

An interactive, atom-level view of human CYP2D6 using the experimental RCSB PDB structure [3QM4](https://www.rcsb.org/structure/3QM4) (X-ray, 2.85 Å).

## Files

- `test.py` parses the observed PDB coordinates, creates the interactive viewer, and opens it in your browser.
- `cyp2d6_3qm4.html` is the generated standalone viewer. Open it in a browser to explore the structure and export a 4K PNG.

## Run locally

Requires Python 3.10 or later. Install the dependencies and run:

```bash
python3 -m pip install plotly certifi
python3 test.py
```

If `3QM4.pdb` is not beside the script, it downloads the structure from RCSB and saves a local copy. The script then generates `cyp2d6_3qm4.html`.

## Structure notes

The viewer displays the 3,677 observed protein heavy atoms in 465 resolved residues from chain A, along with the HEM cofactor and PN0 ligand. Atoms absent from the experimental structure are not fabricated. Protein bond lines are inferred from inter-atom distances for visualization; HEM and PN0 bonds use the PDB connectivity records.
