from pathlib import Path

import numpy as np
import pytest
from rdkit import Chem
from rdkit.Chem import rdDetermineBonds

from conformational_sampling.pruning import unique_conformer_indices

EXAMPLES = Path(__file__).parent.parent / 'examples'

try:
    from conformational_sampling.mojo import prune_mojo  # noqa: F401
    HAS_MOJO = True
except ImportError:
    HAS_MOJO = False
needs_mojo = pytest.mark.skipif(not HAS_MOJO, reason='Mojo extension not built')


def frames(path):
    lines = path.read_text().splitlines()
    size = int(lines[0]) + 2
    return ['\n'.join(lines[i : i + size]) for i in range(0, len(lines), size)]


def set_positions(mol, positions):
    conformer = mol.GetConformer()
    for i, position in enumerate(positions):
        conformer.SetAtomPosition(i, [float(x) for x in position])


def load(example):
    """Heavy-atom molecules at the stage where pycosa prunes."""
    path = EXAMPLES / example / 'sample_output' / 'conformers_2_metal_optimizer.xyz'
    xyz = [Chem.MolFromXYZBlock(frame) for frame in frames(path)]
    template = Chem.Mol(xyz[0])
    rdDetermineBonds.DetermineConnectivity(template)
    template.UpdatePropertyCache(False)
    mols = []
    for mol in xyz:
        copy = Chem.Mol(template)
        set_positions(copy, mol.GetConformer().GetPositions())
        mols.append(Chem.RemoveHs(copy, sanitize=False))
    return mols


@pytest.mark.parametrize('example', ['alonso_ligand', 'dppe', 'suzuki'])
def test_unaligned_matches_saved_output(example):
    """The saved xTB files hold what survived pruning at the default 2 A."""
    saved = EXAMPLES / example / 'sample_output' / 'conformers_3_xtb.xyz'
    assert len(unique_conformer_indices(load(example), 2.0)) == len(frames(saved))


@needs_mojo
@pytest.mark.parametrize('align', [False, True])
@pytest.mark.parametrize('threshold', [0.5, 1.0, 1.5, 2.0])
@pytest.mark.parametrize('example', ['alonso_ligand', 'dppe', 'suzuki'])
def test_mojo_matches_rdkit(example, threshold, align):
    mols = load(example)
    expected = unique_conformer_indices(mols, threshold, align)
    for workers in (1, 4):
        assert expected == unique_conformer_indices(
            mols, threshold, align, 'mojo', workers
        )


@pytest.mark.parametrize('backend', ['rdkit', pytest.param('mojo', marks=needs_mojo)])
def test_alignment_ignores_rigid_motion(backend):
    mol = load('suzuki')[0]
    moved = Chem.Mol(mol)
    positions = mol.GetConformer().GetPositions()
    rotation = np.array([[0.0, -1.0, 0.0], [1.0, 0.0, 0.0], [0.0, 0.0, 1.0]])
    set_positions(moved, positions @ rotation.T + [5.0, 0.0, 0.0])
    mirrored = Chem.Mol(mol)
    set_positions(mirrored, positions * [1.0, 1.0, -1.0])
    mols = [mol, moved, mirrored]
    assert unique_conformer_indices(mols, 0.1, False, backend) == [0, 1, 2]
    # a mirror image is a different structure even after alignment
    assert unique_conformer_indices(mols, 0.1, True, backend) == [0, 2]


def test_unknown_backend():
    with pytest.raises(ValueError):
        unique_conformer_indices(load('suzuki'), 1.0, backend='fortran')
