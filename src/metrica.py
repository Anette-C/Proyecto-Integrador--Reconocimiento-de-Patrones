"""La métrica de la competencia: MRR@25 comparando InChIKey14.

1. Cada SMILES se convierte a una "clave": se canonicaliza el tautómero con RDKit
   (dos formas de escribir la misma molécula quedan iguales) y se toma el InChIKey.
2. Solo se comparan los primeros 14 caracteres del InChIKey: el "esqueleto" de la molécula
   (ignora estereoquímica, o sea, si la molécula es "zurda" o "diestra").
3. Para cada molécula: si la correcta está en el lugar k de tu lista, vale 1/k; si no está en tus 25, vale 0.
4. MRR@25 = el promedio sobre todas las moléculas.
"""
from functools import lru_cache

import numpy as np
from rdkit import Chem, RDLogger
from rdkit.Chem.MolStandardize import rdMolStandardize

RDLogger.DisableLog("rdApp.*")  # RDKit imprime muchas advertencias; las apagamos
_tautomeros = rdMolStandardize.TautomerEnumerator()


@lru_cache(maxsize=500_000)
def clave14(smiles: str) -> str | None:
    """SMILES -> primeros 14 caracteres del InChIKey (o None si el SMILES no es válido)."""
    mol = Chem.MolFromSmiles(smiles)
    if mol is None:
        return None
    try:
        mol = _tautomeros.Canonicalize(mol)
    except Exception:
        pass
    key = Chem.MolToInchiKey(mol)
    return key[:14] if key else None


def rango_reciproco(candidatos: list[str], smiles_real: str, k: int = 25) -> float:
    """1/posición de la respuesta correcta en candidatos (0 si no está en los primeros k)."""
    real = clave14(smiles_real)
    vistos = []
    for smi in candidatos:
        c = clave14(smi)
        if c is None or c in vistos:
            continue  # repetidos o inválidos no cuentan como un lugar nuevo
        vistos.append(c)
        if len(vistos) > k:
            break
        if c == real:
            return 1.0 / len(vistos)
    return 0.0


def mrr_at_25(predicciones: dict[str, list[str]], respuestas: dict[str, str]) -> dict:
    """predicciones: {molecule_id: [smiles1, smiles2, ...]}; respuestas: {molecule_id: smiles_real}."""
    rr = np.array([rango_reciproco(predicciones.get(m, []), s) for m, s in respuestas.items()])
    return {"mrr25": float(rr.mean()), "hit1": float((rr == 1).mean()), "hit25": float((rr > 0).mean()), "n": len(rr)}
