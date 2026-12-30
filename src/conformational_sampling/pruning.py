"""Greedy RMSD pruning of conformers, with an optional compiled Mojo backend.

A conformer is kept if its RMSD to every conformer kept before it is at least the
threshold. Both backends give the same answer; the Mojo one is meant for ensembles
of tens of thousands of conformers. Build it with ``pixi run -e mojo build-mojo``.
"""

import numpy as np
from rdkit import Chem
from rdkit.Chem import rdMolAlign

MAX_MATCHES = 1000000


def unique_conformer_indices(
    rdkit_mols, threshold, align=False, backend='rdkit', num_workers=1
):
    """Return indices of the conformers that survive greedy pruning, in order.

    rdkit_mols: molecules with one conformer each and identical atom order and bonds.
    align: superimpose each pair before measuring RMSD. Aligned RMSDs are never
        larger, so switching this on usually calls for a smaller threshold.
    backend: 'rdkit' or 'mojo'.
    """
    rdkit_mols = list(rdkit_mols)
    if not rdkit_mols:
        return []
    if backend == 'rdkit':
        return _prune_rdkit(rdkit_mols, threshold, align)
    if backend == 'mojo':
        return _prune_mojo(rdkit_mols, threshold, align, num_workers)
    raise ValueError(f"unknown RMSD backend {backend!r}, expected 'rdkit' or 'mojo'")


def _prune_rdkit(rdkit_mols, threshold, align):
    def rms(probe, reference):
        if align:
            # GetBestRMS moves the probe, so give it a copy
            return rdMolAlign.GetBestRMS(Chem.Mol(probe), reference)
        return rdMolAlign.CalcRMS(probe, reference)

    kept = []
    for i, mol in enumerate(rdkit_mols):
        if all(rms(mol, rdkit_mols[j]) >= threshold for j in kept):
            kept.append(i)
    return kept


def _prune_mojo(rdkit_mols, threshold, align, num_workers):
    try:
        from conformational_sampling.mojo import prune_mojo
    except ImportError as error:
        raise ImportError(
            'The Mojo RMSD backend is not built. Run "pixi run -e mojo build-mojo" '
            "and use the mojo environment, or set rms_backend='rdkit'."
        ) from error

    # Symmetry-equivalent atom orderings. Unlike CalcRMS, this does not treat the two
    # ends of conjugated terminal groups (e.g. nitro) as equivalent.
    mol = rdkit_mols[0]
    matches = mol.GetSubstructMatches(mol, uniquify=False, maxMatches=MAX_MATCHES)
    permutations = np.array(matches, dtype=np.int64)
    coords = np.array([m.GetConformer().GetPositions() for m in rdkit_mols])
    if align:
        coords -= coords.mean(axis=1, keepdims=True)
    # one contiguous x, y, z row per conformer
    coords = np.ascontiguousarray(coords.transpose(0, 2, 1), dtype=np.float64)
    kept = prune_mojo.prune(coords, permutations, float(threshold), align, num_workers)
    return [int(i) for i in kept]
