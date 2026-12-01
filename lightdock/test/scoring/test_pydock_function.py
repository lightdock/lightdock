"""Tests for CPyDock scoring function module"""

import pytest
import numpy as np
from scipy.spatial.distance import cdist
from pathlib import Path
from lightdock.scoring.cpydock.driver import CPyDock, CPyDockAdapter
import lightdock.scoring.cpydock.energy.c.cpydock as cpydock
from lightdock.pdbutil.PDBIO import parse_complex_from_file
from lightdock.structure.complex import Complex


class TestPyDock:
    def setup_class(self):
        self.path = Path(__file__).absolute().parent
        self.golden_data_path = self.path / "golden_data"
        self.pydock = CPyDock()

    def test_calculate_PyDock_1AY7(self):
        atoms, _, chains = parse_complex_from_file(
            self.golden_data_path / "1AY7_rec.pdb"
        )
        receptor = Complex(
            chains,
            atoms,
            structure_file_name=(self.golden_data_path / "1AY7_rec.pdb"),
        )
        atoms, _, chains = parse_complex_from_file(
            self.golden_data_path / "1AY7_lig.pdb"
        )
        ligand = Complex(
            chains,
            atoms,
            structure_file_name=(self.golden_data_path / "1AY7_lig.pdb"),
        )
        adapter = CPyDockAdapter(receptor, ligand)
        assert -16.060513 == pytest.approx(
            self.pydock(
                adapter.receptor_model,
                adapter.receptor_model.coordinates[0],
                adapter.ligand_model,
                adapter.ligand_model.coordinates[0],
            )
        )

    def test_desolvation_only_considers_heavy_atoms(self):
        molecules = []
        for name in ("1AY7_rec.pdb", "1AY7_lig.pdb"):
            file_name = self.golden_data_path / name
            atoms, _, chains = parse_complex_from_file(file_name)
            molecules.append(Complex(chains, atoms, structure_file_name=file_name))
        adapter = CPyDockAdapter(*molecules)
        receptor, ligand = adapter.receptor_model, adapter.ligand_model

        energies = cpydock.calculate_energy(
            receptor.coordinates[0],
            ligand.coordinates[0],
            receptor.charges,
            ligand.charges,
            receptor.vdw_energy,
            ligand.vdw_energy,
            receptor.vdw_radii,
            ligand.vdw_radii,
            receptor.hydrogens,
            ligand.hydrogens,
            receptor.sasa,
            ligand.sasa,
            receptor.des_energy,
            ligand.des_energy,
        )

        # Independent calculation of the contact desolvation using heavy atoms
        heavy = [
            np.array([not atom.is_hydrogen() for atom in model.objects])
            for model in (receptor, ligand)
        ]
        distances = cdist(
            receptor.coordinates[0].coordinates[heavy[0]],
            ligand.coordinates[0].coordinates[heavy[1]],
        )
        for side, (model, mask) in enumerate(zip((receptor, ligand), heavy)):
            closest = distances.min(axis=1 - side)
            sasa = model.sasa[mask]
            buried = np.where(
                (closest <= 6.4) & (sasa > 0), -10.0 * closest + 65.0, 0.0
            )
            expected = np.sum(np.minimum(buried, sasa) * model.des_energy[mask])
            assert energies[2 + side] == pytest.approx(expected)
