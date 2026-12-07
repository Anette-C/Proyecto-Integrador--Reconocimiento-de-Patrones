"""Herramientas para espectros de masas.

Un espectro = lista de picos (m/z, intensidad). 🎧 Piensa en el espectro de frecuencias de un sonido:
m/z es la "frecuencia" y la intensidad es el "volumen" de esa frecuencia.
"""
import numpy as np

PROTON = 1.007276
AGUA = 18.010565
# Cuánto le suma cada aducto a la masa neutra M. Son los 10 aductos del test (descripción oficial).
# Ej.: [M+H]+ = la molécula + un protón; [M-H2O+H]+ = además perdió una molécula de agua.
DELTA_ADUCTO = {
    "[M+H]+": PROTON,
    "[M+NH4]+": 18.033823,
    "[M-H2O+H]+": PROTON - AGUA,
    "[M-2H2O+H]+": PROTON - 2 * AGUA,
    "[M+Na]+": 22.989218,
    "[M+K]+": 38.963158,
    "[M-H]-": -PROTON,
    "[M-H2O-H]-": -PROTON - AGUA,
    "[M+CH2O2-H]-": 44.998203,   # formiato
    "[M+Cl]-": 34.969402,
}


def masa_neutra(precursor_mz: float, aducto: str) -> float:
    """Peso de la molécula sin la carga: precursor_mz - lo que pesa el aducto.

    Si el aducto no está en la tabla (train trae muchos más que el test), regresa NaN.
    """
    delta = DELTA_ADUCTO.get(str(aducto))
    return float(precursor_mz) - delta if delta is not None else float("nan")


# Masa del isótopo más común de cada elemento (no usamos RDKit aquí para que el envío corra en Kaggle sin instalar nada)
_MASA_ATOMO = {
    "C": 12.0, "H": 1.00782503207, "N": 14.0030740048, "O": 15.99491461956, "S": 31.97207100,
    "P": 30.97376163, "F": 18.99840322, "Cl": 34.96885268, "Br": 78.9183371, "I": 126.904473,
    "Na": 22.9897692809, "K": 38.96370668, "Si": 27.9769265325, "B": 11.0093054, "Se": 79.9165213,
    "As": 74.9215965,
}


def masa_de_formula(formula: str) -> float:
    """Masa monoisotópica exacta a partir de la fórmula, p. ej. 'C2H6O' -> 46.0419.

    Suma la masa del isótopo más común de cada átomo (lo que "pesa" la báscula).
    Si aparece un elemento raro que no está en la tabla, regresa NaN.
    """
    import re
    total = 0.0
    for elem, n in re.findall(r"([A-Z][a-z]?)(\d*)", str(formula)):
        if elem not in _MASA_ATOMO:
            return float("nan")
        total += _MASA_ATOMO[elem] * (int(n) if n else 1)
    return total


def ppm(a: float, b: float) -> float:
    """Diferencia entre dos masas en partes por millón (así se mide la precisión de la báscula)."""
    return abs(a - b) / b * 1e6


def limpiar_picos(mzs, intensidades, precursor_mz=None, min_rel=0.01, max_picos=64):
    """Quita ruido de un espectro.

    - Quita picos muy débiles (menos de min_rel del pico más alto): como un noise gate.
    - Quita picos más pesados que la molécula entera (no pueden ser pedazos de ella).
    - Se queda con los max_picos más intensos.
    - Raíz cuadrada a las intensidades: como un compresor, para que un pico gigante no tape a los demás.
    """
    mz = np.asarray(mzs, dtype=float)
    it = np.asarray(intensidades, dtype=float)
    if mz.size == 0:
        return mz, it
    ok = it >= min_rel * it.max()
    if precursor_mz is not None:
        ok &= mz <= float(precursor_mz) + 2.0
    mz, it = mz[ok], it[ok]
    if mz.size > max_picos:
        top = np.argsort(it)[-max_picos:]
        mz, it = mz[top], it[top]
    orden = np.argsort(mz)
    return mz[orden], np.sqrt(it[orden])


def vector_binned(mzs, intensidades, ancho=0.01, mz_max=2000.0):
    """Convierte los picos en un vector "por bandas" (bins) de ancho fijo, normalizado a longitud 1.

    🎧 Como un ecualizador gráfico: cada banda guarda cuánta energía hay en ese rango de m/z.
    Regresa un dict {banda: valor} (casi todas las bandas están vacías, así ahorramos memoria).
    """
    bandas = {}
    for m, i in zip(mzs, intensidades):
        if m < mz_max:
            b = int(m / ancho)
            bandas[b] = bandas.get(b, 0.0) + float(i)
    norma = np.sqrt(sum(v * v for v in bandas.values())) or 1.0
    return {b: v / norma for b, v in bandas.items()}


def coseno(v1: dict, v2: dict) -> float:
    """Similitud coseno entre dos vectores binned: 1 = espectros idénticos, 0 = nada en común."""
    if len(v1) > len(v2):
        v1, v2 = v2, v1
    return float(sum(val * v2.get(b, 0.0) for b, val in v1.items()))
