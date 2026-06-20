"""Извлечение Hückel-графа π-системы из реальной молекулы (RDKit) + спектр."""
import numpy as np
from rdkit import Chem

def pi_adjacency(smiles):
    """Матрица смежности π-подсистемы: sp2-атомы C, связанные кратными/аром.
    связями. Для чистых сопряжённых УВ = скелет тяжёлых атомов."""
    m = Chem.MolFromSmiles(smiles)
    if m is None:
        raise ValueError(f"bad SMILES: {smiles}")
    m = Chem.AddHs(m); Chem.Kekulize(m, clearAromaticFlags=False)
    # π-атомы: углерод, участвующий в ароматической или двойной связи
    pi_atoms = []
    for a in m.GetAtoms():
        if a.GetSymbol() != 'C':
            continue
        if a.GetIsAromatic() or any(b.GetBondType() in
               (Chem.BondType.DOUBLE, Chem.BondType.AROMATIC)
               for b in a.GetBonds()):
            pi_atoms.append(a.GetIdx())
    idx = {a: i for i, a in enumerate(pi_atoms)}
    n = len(pi_atoms)
    A = np.zeros((n, n))
    for b in m.GetBonds():
        i, j = b.GetBeginAtomIdx(), b.GetEndAtomIdx()
        if i in idx and j in idx:        # ребро между π-атомами (σ-каркас π-сети)
            A[idx[i], idx[j]] = A[idx[j], idx[i]] = 1.0
    return A

def huckel_spectrum(A):
    """Собственные значения adjacency = энергии π-МО в единицах |β| (β<0).
    Возвращает отсортированные по убыванию (от самой связывающей)."""
    return np.sort(np.linalg.eigvalsh(A))[::-1]

def pi_energy(eigs, n_electrons):
    """Полная π-энергия (в |β|): сумма по занятым (по 2 e на МО, снизу)."""
    occ = eigs.copy()  # уже по убыванию = от связывающих
    e = 0.0; ne = n_electrons
    for lam in occ:
        take = min(2, ne)
        e += take * lam
        ne -= take
        if ne <= 0:
            break
    return e

def homo_lumo_gap(eigs, n_electrons):
    """Щель ВЗМО-НСМО (в |β|). n_electrons π-электронов, по 2 на орбиталь."""
    n_occ = n_electrons // 2
    if n_occ == 0 or n_occ >= len(eigs):
        return np.nan
    homo = eigs[n_occ - 1]
    lumo = eigs[n_occ]
    return float(homo - lumo)
