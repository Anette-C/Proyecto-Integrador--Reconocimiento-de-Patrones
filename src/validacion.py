"""Validación que imita a la competencia.

El test son ~400 moléculas de productos naturales medidas en un Bruker timsTOF.
Lo más parecido en train es la biblioteca `enveda-np-examples`: 250 productos naturales
medidos en los MISMOS instrumentos y con el MISMO procesamiento que el test.

Por eso validamos así:
  1. Consultas = los espectros de enveda-np-examples, agrupados por molécula (inchikey14),
     igual que en el test (varios espectros por molécula, una sola lista de 25 candidatas).
  2. Esos espectros se quitan de la biblioteca (no puedes buscar la respuesta en ellos mismos).
  3. Dos escenarios, porque en el test hay moléculas de distintas "clases":
     - "clase 1": la estructura SÍ sigue en la biblioteca gracias a otras bibliotecas (gnps, riken, ...).
     - "clase 2/3": la estructura se quita por completo; mide qué pasa cuando la respuesta no está.
  La métrica es MRR@25 (src/metrica.py), por molécula.
"""
import csv
from datetime import date
from pathlib import Path

import pandas as pd

from src.metrica import mrr_at_25

LIB_VALIDACION = "enveda-np-examples"


def separar(train: pd.DataFrame):
    """Regresa (consultas, resto_de_train, respuestas={inchikey14: smiles_real})."""
    es_val = train.ingest_lib == LIB_VALIDACION
    consultas = train[es_val].copy()
    resto = train[~es_val]
    respuestas = consultas.groupby("inchikey14").normalized_smiles.first().to_dict()
    return consultas, resto, respuestas


def evaluar(pred: dict[str, list[str]], respuestas: dict[str, str], nombre: str = "") -> dict:
    r = mrr_at_25(pred, respuestas)
    print(f"{nombre:<35} MRR@25 = {r['mrr25']:.4f} | acierto en 1º: {r['hit1']:.1%} | en top 25: {r['hit25']:.1%} | n = {r['n']}")
    return r


BITACORA = Path(__file__).resolve().parent.parent / "experimentos.csv"


def registrar(experimento: str, libreta: str, descripcion: str, r: dict, mrr_publico="", notas=""):
    """Agrega un renglón a experimentos.csv (la bitácora que pide la rúbrica)."""
    with open(BITACORA, "a", newline="", encoding="utf-8") as f:
        csv.writer(f).writerow([date.today().isoformat(), experimento, libreta, descripcion,
                                round(r["mrr25"], 4), round(r["hit25"], 4), mrr_publico, notas])
