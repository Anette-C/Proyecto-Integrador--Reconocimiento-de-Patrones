"""Línea base: proponer candidatas solo por su PESO, sin mirar los picos.

Idea: si la báscula dice que la molécula pesa 348.123, las candidatas razonables son
las estructuras de la biblioteca que pesan casi exactamente eso. Las ordenamos de la
más cercana a la más lejana y damos las 25 primeras.
"""
import numpy as np
import pandas as pd

from src.espectros import masa_de_formula, masa_neutra

COLUMNAS_BIBLIOTECA = ["normalized_smiles", "inchikey14", "molecular_formula"]


def biblioteca_por_masa(train: pd.DataFrame, excluir_inchikey14=()) -> pd.DataFrame:
    """Una fila por ESTRUCTURA (inchikey14) con su masa exacta, ordenada por masa.

    - La masa sale de la fórmula (exacta), no del precursor medido (que trae error de la báscula).
    - n_espectros = cuántos espectros tiene esa estructura en train (qué tan "común" es).
    - excluir_inchikey14: estructuras a quitar (para simular moléculas que no están en la biblioteca).
    """
    t = train[COLUMNAS_BIBLIOTECA].dropna()
    t = t[~t.inchikey14.isin(set(excluir_inchikey14))]
    lib = t.groupby("inchikey14", as_index=False).agg(
        normalized_smiles=("normalized_smiles", "first"),
        molecular_formula=("molecular_formula", "first"),
        n_espectros=("normalized_smiles", "size"),
    )
    lib["masa"] = [masa_de_formula(f) for f in lib.molecular_formula]
    lib = lib.dropna(subset=["masa"])
    return lib.sort_values("masa", ignore_index=True)


def masa_de_molecula(espectros: pd.DataFrame) -> float:
    """Una molécula puede traer varios espectros (distintos aductos/energías): mediana de sus masas neutras."""
    m = [masa_neutra(p, a) for p, a in zip(espectros.precursor_mz, espectros.adduct)]
    return float(np.nanmedian(m)) if np.isfinite(m).any() else float(np.median(espectros.precursor_mz))


def predecir_por_masa(consultas: pd.DataFrame, lib: pd.DataFrame, k: int = 25,
                      tolerancia_ppm: float | None = None, id_col: str = "molecule_id") -> dict[str, list[str]]:
    """{id_molecula: [k SMILES]}.

    - Sin tolerancia: las k estructuras de masa más cercana.
    - Con tolerancia_ppm: dentro de esa ventana, primero las más COMUNES (más espectros en train),
      y después se rellena con las más cercanas. (Idea: entre isómeros del mismo peso, apostar por el más estudiado.)
    """
    masas = lib.masa.to_numpy()
    smiles = lib.normalized_smiles.to_numpy()
    comun = lib.n_espectros.to_numpy()
    pred = {}
    for mol_id, esp in consultas.groupby(id_col):
        m = masa_de_molecula(esp)
        i = np.searchsorted(masas, m)
        lo, hi = max(0, i - 20 * k), min(len(masas), i + 20 * k)
        dist = np.abs(masas[lo:hi] - m)
        orden = np.argsort(dist)
        if tolerancia_ppm is not None:
            dentro = orden[dist[orden] <= m * tolerancia_ppm * 1e-6]
            fuera = orden[dist[orden] > m * tolerancia_ppm * 1e-6]
            dentro = dentro[np.argsort(-comun[lo:hi][dentro], kind="stable")]
            orden = np.concatenate([dentro, fuera])
        pred[mol_id] = list(smiles[orden[:k] + lo])
    return pred


def a_submission(pred: dict[str, list[str]], sample: pd.DataFrame) -> pd.DataFrame:
    """Formato de Kaggle: molecule_id, smiles (hasta 25 separados por ';'), en el orden del sample."""
    sub = sample[["molecule_id"]].copy()
    sub["smiles"] = [";".join(pred.get(m, ["C"])[:25]) for m in sub.molecule_id]
    return sub
