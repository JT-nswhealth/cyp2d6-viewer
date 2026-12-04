from __future__ import annotations

import math
import ssl
from dataclasses import dataclass
from pathlib import Path
from urllib.request import Request, urlopen

import certifi
import plotly.graph_objects as go


PDB_ID = "3QM4"
CHAIN_ID = "A"
PDB_URL = f"https://files.rcsb.org/download/{PDB_ID}.pdb"
PDB_PATH = Path(__file__).with_name(f"{PDB_ID}.pdb")
HTML_PATH = Path(__file__).with_name("cyp2d6_3qm4.html")

ROTATION_SCRIPT = """
const graph = document.getElementById('{plot_id}');
let angle = 0;
setInterval(() => {
    angle += 0.012;
    Plotly.relayout(graph, {
        'scene.camera.eye.x': 2.2 * Math.cos(angle),
        'scene.camera.eye.y': 2.2 * Math.sin(angle),
        'scene.camera.eye.z': 1.2
    });
}, 60);
"""

Coordinate = tuple[float, float, float]
Bond = tuple[Coordinate, Coordinate]
COVALENT_RADII = {"C": 0.76, "N": 0.71, "O": 0.66, "S": 1.05}
ELEMENT_STYLES = {
    "C": ("Carbon", "#D7DEE9", 3.2),
    "N": ("Nitrogen", "#4C9AFF", 4.0),
    "O": ("Oxygen", "#FF5D6C", 4.0),
    "S": ("Sulfur", "#FFD166", 4.8),
}


@dataclass(frozen=True)
class Atom:
    serial: int
    name: str
    residue_name: str
    residue_id: str
    element: str
    coordinate: Coordinate

    @property
    def label(self) -> str:
        return (
            f"{self.residue_name} {CHAIN_ID}:{self.residue_id} · "
            f"{self.name} ({self.element})"
        )


def load_pdb_text() -> str:
    if PDB_PATH.exists():
        return PDB_PATH.read_text(encoding="ascii")

    request = Request(PDB_URL, headers={"User-Agent": "CYP2D6-structure-viewer/1.0"})
    context = ssl.create_default_context(cafile=certifi.where())
    with urlopen(request, timeout=30, context=context) as response:
        pdb_text = response.read().decode("ascii")

    if not pdb_text.startswith("HEADER") or "ATOM  " not in pdb_text:
        raise ValueError(f"RCSB did not return a valid PDB file for {PDB_ID}")

    PDB_PATH.write_text(pdb_text, encoding="ascii")
    return pdb_text


def infer_protein_bonds(atoms: list[Atom]) -> list[Bond]:
    cell_width = 2.5
    grid: dict[tuple[int, int, int], list[int]] = {}
    bonds: list[Bond] = []

    for index, atom in enumerate(atoms):
        cell = tuple(math.floor(value / cell_width) for value in atom.coordinate)
        for dx in (-1, 0, 1):
            for dy in (-1, 0, 1):
                for dz in (-1, 0, 1):
                    neighbor_cell = (cell[0] + dx, cell[1] + dy, cell[2] + dz)
                    for neighbor_index in grid.get(neighbor_cell, []):
                        neighbor = atoms[neighbor_index]
                        cutoff = (
                            COVALENT_RADII.get(atom.element, 0.77)
                            + COVALENT_RADII.get(neighbor.element, 0.77)
                            + 0.25
                        )
                        distance_squared = sum(
                            (atom.coordinate[axis] - neighbor.coordinate[axis]) ** 2
                            for axis in range(3)
                        )
                        if 0.16 < distance_squared <= cutoff * cutoff:
                            bonds.append((neighbor.coordinate, atom.coordinate))
        grid.setdefault(cell, []).append(index)

    return bonds


def parse_structure(
    pdb_text: str,
) -> tuple[
    list[Atom],
    list[Bond],
    dict[str, list[Atom]],
    dict[str, list[Bond]],
    list[Atom],
]:
    protein_atoms: list[Atom] = []
    ligands: dict[str, list[Atom]] = {"HEM": [], "PN0": []}
    ligand_atoms_by_serial: dict[int, Atom] = {}
    ligand_bonds: dict[str, list[Bond]] = {"HEM": [], "PN0": []}
    heme_iron: list[Atom] = []

    for line in pdb_text.splitlines():
        record = line[:6].strip()
        if record == "ENDMDL":
            break
        if record not in {"ATOM", "HETATM"} or len(line) < 54:
            continue
        if line[21].strip() != CHAIN_ID or line[16] not in {" ", "A"}:
            continue

        element = line[76:78].strip().upper()
        atom_name = line[12:16].strip()
        if not element:
            element = next((character for character in atom_name if character.isalpha()), "").upper()
        if element in {"H", "D"}:
            continue

        atom = Atom(
            serial=int(line[6:11]),
            name=atom_name,
            residue_name=line[17:20].strip(),
            residue_id=f"{line[22:26].strip()}{line[26].strip()}",
            element=element,
            coordinate=(
                float(line[30:38]),
                float(line[38:46]),
                float(line[46:54]),
            ),
        )

        if record == "ATOM":
            protein_atoms.append(atom)
        elif atom.residue_name in ligands:
            ligands[atom.residue_name].append(atom)
            ligand_atoms_by_serial[atom.serial] = atom
            if atom.residue_name == "HEM" and atom.name == "FE":
                heme_iron.append(atom)

    seen_bonds: set[tuple[int, int]] = set()
    for line in pdb_text.splitlines():
        if not line.startswith("CONECT"):
            continue
        serials = [
            int(line[index:index + 5])
            for index in range(6, len(line), 5)
            if line[index:index + 5].strip()
        ]
        if len(serials) < 2:
            continue
        for target in serials[1:]:
            atom_a = ligand_atoms_by_serial.get(serials[0])
            atom_b = ligand_atoms_by_serial.get(target)
            if atom_a is None or atom_b is None or atom_a.residue_name != atom_b.residue_name:
                continue
            bond_id = tuple(sorted((atom_a.serial, atom_b.serial)))
            if bond_id in seen_bonds:
                continue
            seen_bonds.add(bond_id)
            ligand_bonds[atom_a.residue_name].append(
                (atom_a.coordinate, atom_b.coordinate)
            )

    if len(protein_atoms) < 1000:
        raise ValueError(
            f"Found only {len(protein_atoms)} heavy atoms in chain {CHAIN_ID} of {PDB_ID}"
        )

    protein_bonds = infer_protein_bonds(protein_atoms)
    if len(protein_bonds) < len(protein_atoms):
        raise ValueError("Too few protein bonds were identified from the PDB coordinates")

    return protein_atoms, protein_bonds, ligands, ligand_bonds, heme_iron


def bond_trace(
    bonds: list[Bond],
    name: str,
    color: str,
    width: float,
    showlegend: bool,
) -> go.Scatter3d:
    x_coords: list[float | None] = []
    y_coords: list[float | None] = []
    z_coords: list[float | None] = []
    for start, end in bonds:
        x_coords.extend((start[0], end[0], None))
        y_coords.extend((start[1], end[1], None))
        z_coords.extend((start[2], end[2], None))
    return go.Scatter3d(
        x=x_coords,
        y=y_coords,
        z=z_coords,
        mode="lines",
        name=name,
        line=dict(color=color, width=width),
        hoverinfo="skip",
        showlegend=showlegend,
    )


def atom_trace(
    atoms: list[Atom],
    name: str,
    color: str,
    size: float,
    showlegend: bool = True,
) -> go.Scatter3d:
    return go.Scatter3d(
        x=[atom.coordinate[0] for atom in atoms],
        y=[atom.coordinate[1] for atom in atoms],
        z=[atom.coordinate[2] for atom in atoms],
        mode="markers",
        name=name,
        text=[atom.label for atom in atoms],
        hovertemplate="%{text}<extra></extra>",
        marker=dict(
            size=size,
            color=color,
            opacity=0.98,
            line=dict(color="#101426", width=0.35),
        ),
        showlegend=showlegend,
    )


def build_figure(
    protein_atoms: list[Atom],
    protein_bonds: list[Bond],
    ligands: dict[str, list[Atom]],
    ligand_bonds: dict[str, list[Bond]],
    heme_iron: list[Atom],
) -> go.Figure:
    figure = go.Figure()
    figure.add_trace(
        bond_trace(protein_bonds, "Protein covalent bonds", "#8B95A8", 2.2, False)
    )

    elements = sorted({atom.element for atom in protein_atoms})
    for element in elements:
        label, color, size = ELEMENT_STYLES.get(
            element, (element, "#B8C0D9", 3.5)
        )
        atoms = [atom for atom in protein_atoms if atom.element == element]
        figure.add_trace(atom_trace(atoms, f"{label} atoms ({element})", color, size))

    ligand_styles = {
        "HEM": ("Heme cofactor", "#FF5A6E"),
        "PN0": ("Prinomastat inhibitor", "#FFD166"),
    }
    for residue_name, atoms in ligands.items():
        if not atoms:
            continue
        label, color = ligand_styles[residue_name]
        if ligand_bonds[residue_name]:
            figure.add_trace(
                bond_trace(
                    ligand_bonds[residue_name],
                    f"{label} bonds",
                    color,
                    5,
                    False,
                )
            )
        figure.add_trace(atom_trace(atoms, label, color, 5))

    if heme_iron:
        figure.add_trace(atom_trace(heme_iron, "Heme iron", "#FFFFFF", 10))

    residue_count = len(
        {(atom.residue_name, atom.residue_id) for atom in protein_atoms}
    )
    figure.update_layout(
        title=dict(text=f"Human CYP2D6 — PDB {PDB_ID}", x=0.5, font=dict(size=26)),
        paper_bgcolor="#101426",
        plot_bgcolor="#101426",
        font=dict(color="#F4F2FF", size=14),
        margin=dict(l=0, r=0, t=55, b=0),
        legend=dict(x=0.01, y=0.99, bgcolor="rgba(16, 20, 38, 0.7)"),
        width=1920,
        height=1080,
        scene=dict(
            xaxis=dict(visible=False),
            yaxis=dict(visible=False),
            zaxis=dict(visible=False),
            aspectmode="data",
            camera=dict(eye=dict(x=2.2, y=0, z=1.2)),
            dragmode="orbit",
            bgcolor="#101426",
        ),
        annotations=[
            dict(
                text=(
                    f"Observed atomic coordinates · {residue_count} residues · "
                    f"{len(protein_atoms)} heavy atoms · 2.85 Å X-ray structure"
                ),
                x=0.5,
                y=0.01,
                xref="paper",
                yref="paper",
                showarrow=False,
                font=dict(color="#B8C0D9", size=12),
            )
        ],
    )
    return figure


def main() -> None:
    pdb_text = load_pdb_text()
    protein_atoms, protein_bonds, ligands, ligand_bonds, heme_iron = parse_structure(
        pdb_text
    )
    figure = build_figure(
        protein_atoms, protein_bonds, ligands, ligand_bonds, heme_iron
    )
    figure.write_html(
        HTML_PATH,
        include_plotlyjs=True,
        auto_open=True,
        post_script=ROTATION_SCRIPT,
        config={
            "responsive": True,
            "displaylogo": False,
            "toImageButtonOptions": {
                "format": "png",
                "filename": "CYP2D6_3QM4",
                "width": 3840,
                "height": 2160,
                "scale": 1,
            },
        },
    )
    residue_count = len(
        {(atom.residue_name, atom.residue_id) for atom in protein_atoms}
    )
    print(
        f"Loaded {len(protein_atoms)} heavy atoms across {residue_count} residues "
        f"from chain {CHAIN_ID} of PDB {PDB_ID}."
    )
    print(f"Identified {len(protein_bonds)} protein bonds.")
    print(f"Saved the rotating 3D view to {HTML_PATH}")


if __name__ == "__main__":
    main()
