"""Carga de datos de Enveda CASMI 2026.

Archivos (en datos/raw/ localmente, o en /kaggle/input/... dentro de Kaggle):
  train.parquet          : un renglón por ESPECTRO, con la molécula que lo produjo (normalized_smiles).
  test.parquet           : un renglón por espectro; varios espectros comparten molecule_id.
  sample_submission.csv  : molecule_id, smiles (hasta 25 SMILES separados por ';').

Columnas principales (confírmalas en la libreta 01):
  precursor_mz                : masa/carga de la molécula entera ya ionizada (la "nota fundamental").
  adduct                      : qué carga se le pegó, p. ej. [M+H]+.
  ms2_mzs, ms2_normalized_intensities : los picos del espectro (pesos de los pedazos y su intensidad).
  ingest_lib                  : de qué biblioteca pública viene el espectro.
"""
from pathlib import Path

import pandas as pd
import pyarrow.parquet as pq

RAIZ = Path(__file__).resolve().parent.parent
CANDIDATAS = [
    RAIZ / "datos" / "raw",
    Path("/kaggle/input/enveda-CASMI26-molecule-id-mass-spectra"),
    Path("/kaggle/input/competitions/enveda-CASMI26-molecule-id-mass-spectra"),
]


def ruta_datos() -> Path:
    """Primera carpeta que tenga train.parquet (local o Kaggle)."""
    for p in CANDIDATAS:
        if (p / "train.parquet").exists():
            return p
    raise FileNotFoundError("No encontré los datos. Corre: uv run python datos/descargar.py")


def columnas_train() -> list[str]:
    """Nombres de columnas de train.parquet sin cargar el archivo (es de ~3 GB)."""
    return pq.ParquetFile(ruta_datos() / "train.parquet").schema_arrow.names


def cargar_train(columnas=None, max_filas=None) -> pd.DataFrame:
    """Carga train.parquet por pedazos (row groups) para no llenar la memoria.

    columnas: lista de columnas a leer (None = todas).
    max_filas: para explorar rápido, lee solo las primeras N filas.
    """
    pf = pq.ParquetFile(ruta_datos() / "train.parquet")
    partes, n = [], 0
    for i in range(pf.num_row_groups):
        df = pf.read_row_group(i, columns=columnas).to_pandas()
        partes.append(df)
        n += len(df)
        if max_filas is not None and n >= max_filas:
            break
    df = pd.concat(partes, ignore_index=True)
    return df.head(max_filas) if max_filas is not None else df


def cargar_test() -> pd.DataFrame:
    return pd.read_parquet(ruta_datos() / "test.parquet")


def cargar_sample_submission() -> pd.DataFrame:
    return pd.read_csv(ruta_datos() / "sample_submission.csv")
