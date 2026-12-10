"""Funciones del proyecto (las mismas que se escribieron en las libretas 02 y 04).

Las libretas tienen el código completo celda por celda; este archivo solo junta
las funciones para poder reutilizarlas.
"""
import re

import numpy as np

PROTON = 1.007276
AGUA = 18.010565

# Cuánto le suma cada aducto al peso de la molécula (los 10 aductos del test)
DELTA_ADUCTO = {
    "[M+H]+": PROTON,
    "[M+NH4]+": 18.033823,
    "[M-H2O+H]+": PROTON - AGUA,        # ganó un protón y perdió un agua
    "[M-2H2O+H]+": PROTON - 2 * AGUA,
    "[M+Na]+": 22.989218,
    "[M+K]+": 38.963158,
    "[M-H]-": -PROTON,                  # perdió un protón (modo negativo)
    "[M-H2O-H]-": -PROTON - AGUA,
    "[M+CH2O2-H]-": 44.998203,
    "[M+Cl]-": 34.969402,
}

# Peso del isótopo más común de cada elemento
MASA_ATOMO = {
    "C": 12.0, "H": 1.00782503207, "N": 14.0030740048, "O": 15.99491461956,
    "S": 31.97207100, "P": 30.97376163, "F": 18.99840322, "Cl": 34.96885268,
    "Br": 78.9183371, "I": 126.904473, "Na": 22.9897692809, "K": 38.96370668,
    "Si": 27.9769265325, "B": 11.0093054, "Se": 79.9165213, "As": 74.9215965,
}


def masa_de_formula(formula):
    """Masa exacta a partir de la fórmula, p. ej. 'C2H6O' -> 46.0419. NaN si trae un elemento raro."""
    total = 0.0
    # re.findall separa la fórmula en pares (elemento, cantidad): "C6H12O6" -> [("C","6"), ("H","12"), ("O","6")]
    for elemento, cantidad in re.findall(r"([A-Z][a-z]?)(\d*)", str(formula)):
        if elemento not in MASA_ATOMO:
            return np.nan
        total += MASA_ATOMO[elemento] * (int(cantidad) if cantidad else 1)   # sin número = 1 átomo
    return total


def masa_neutra(precursores, aductos):
    """Masa de la molécula sola: precursor - peso del aducto. Mediana si hay varios espectros.

    Si ningún aducto está en la tabla, supone [M+H]+ para no quedarse sin masa.
    """
    neutras = [p - DELTA_ADUCTO[a] for p, a in zip(precursores, aductos) if a in DELTA_ADUCTO]
    return np.median(neutras) if len(neutras) > 0 else np.median(precursores) - PROTON


def biblioteca(train):
    """Una fila por estructura (inchikey14) con su SMILES, masa exacta y n_espectros, ordenada por masa."""
    lib = train.groupby("inchikey14", as_index=False).agg(
        smiles=("normalized_smiles", "first"),
        formula=("molecular_formula", "first"),
        n_espectros=("normalized_smiles", "size"),
    )
    lib["masa"] = lib["formula"].map(masa_de_formula)
    return lib.dropna(subset=["masa"]).sort_values("masa", ignore_index=True)


def candidatas(m, lib, tol_ppm=10, k=25, columna="smiles"):
    """Las k candidatas para una molécula de masa m.

    Dentro de ±tol_ppm: primero las más comunes (más espectros en train).
    Después se rellena con las más cercanas en masa.
    """
    masas = lib["masa"].to_numpy()
    comun = lib["n_espectros"].to_numpy()
    valores = lib[columna].to_numpy()
    # La biblioteca está ordenada por masa: searchsorted encuentra rápido dónde caería m
    i = np.searchsorted(masas, m)
    lo, hi = max(0, i - 500), min(len(masas), i + 500)
    distancia = np.abs(masas[lo:hi] - m)
    orden = np.argsort(distancia)
    limite = m * tol_ppm * 1e-6
    dentro = orden[distancia[orden] <= limite]
    fuera = orden[distancia[orden] > limite]
    dentro = dentro[np.argsort(-comun[lo:hi][dentro], kind="stable")]
    orden = np.concatenate([dentro, fuera])[:k]
    return list(valores[lo:hi][orden])


def mrr25(pred, respuestas):
    """MRR@25: 1/posición de la correcta (0 si no está en las 25), promediado.

    Regresa (MRR@25, % en 1er lugar, % dentro de las 25).
    """
    rr = []
    for clave in respuestas.index:
        lista = pred.get(clave, [])[:25]
        rr.append(1 / (lista.index(clave) + 1) if clave in lista else 0)
    rr = np.array(rr)
    return rr.mean(), (rr == 1).mean(), (rr > 0).mean()
