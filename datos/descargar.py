"""Descarga los datos de Enveda CASMI 2026 con la API de Kaggle.

Los datos NO se suben al repositorio (las reglas de Kaggle no lo permiten).
OJO: train.parquet pesa ~3 GB. Si no quieres bajarlo, trabaja directo en un
notebook de Kaggle, donde los datos ya están en /kaggle/input/.

Antes de correrlo:
  1. Entra a https://www.kaggle.com/competitions/enveda-CASMI26-molecule-id-mass-spectra
     y acepta las reglas ("Join competition"). Fecha límite para inscribirse: 7 de diciembre de 2026.
  2. Kaggle -> Settings -> API -> "Create New Token": guarda kaggle.json en ~/.kaggle/
     (en Windows: C:\\Users\\<tu usuario>\\.kaggle\\kaggle.json).

Uso (desde la raíz del repositorio):
    uv run python datos/descargar.py
"""
import subprocess
import zipfile
from pathlib import Path

COMPETENCIA = "enveda-CASMI26-molecule-id-mass-spectra"
DESTINO = Path(__file__).resolve().parent / "raw"


def main():
    DESTINO.mkdir(parents=True, exist_ok=True)
    subprocess.run(
        ["kaggle", "competitions", "download", "-c", COMPETENCIA, "-p", str(DESTINO)],
        check=True,
    )
    for zip_path in DESTINO.glob("*.zip"):
        with zipfile.ZipFile(zip_path) as z:
            z.extractall(DESTINO)
        zip_path.unlink()
    print("Listo. Archivos en", DESTINO)
    for p in sorted(DESTINO.iterdir()):
        print(f"  {p.name}  ({p.stat().st_size / 1e6:,.1f} MB)")


if __name__ == "__main__":
    main()
