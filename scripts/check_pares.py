#!/usr/bin/env python3
import gzip
from pathlib import Path

fastq_dir = Path("datos/TallerGrupal_Ficheros/Fastqs")
muestras = [
    "AbrahamSimpson", "HomerSimpson",
    "BartSimpson", "LisaSimpson", "MaggieSimpson"
]

def leer_cabeceras(ruta):
    headers = []
    with gzip.open(ruta, "rt") as f:
        for i, line in enumerate(f):
            if i % 4 == 0:
                headers.append(line.strip())
    return headers

def parsear_header(h):
    # Extrae el identificador base y el sufijo (/1 o /2, o 1: / 2: estilo Illumina)
    partes = h.split()
    token = partes[0]
    if token.endswith("/1") or token.endswith("/2"):
        return token[:-2], token[-2:]
    elif len(partes) > 1 and (partes[1].startswith("1:") or partes[1].startswith("2:")):
        return token, "/" + partes[1][0]
    return token, "desconocido"

print(f"{'Muestra':<16} | {'Total':>5} | {'/2 en R1':>8} | {'/1 en R2':>8} | {'Mal emparej.':>12} | {'% Desinc.':>9} | {'Pares reales':>12}")
print("-" * 85)

for m in muestras:
    h1_list = leer_cabeceras(fastq_dir / f"{m}_R1.fastq.gz")
    h2_list = leer_cabeceras(fastq_dir / f"{m}_R2.fastq.gz")

    p1 = [parsear_header(h) for h in h1_list]
    p2 = [parsear_header(h) for h in h2_list]

    r2_en_r1 = sum(1 for _, ext in p1 if ext == "/2")
    r1_en_r2 = sum(1 for _, ext in p2 if ext == "/1")

    # Comprobar emparejamiento posicional (fila i de R1 con fila i de R2)
    mal_emparejados = sum(
        1 for (b1, e1), (b2, e2) in zip(p1, p2)
        if b1 != b2 or e1 != "/1" or e2 != "/2"
    )
    pct_desinc = (mal_emparejados / len(p1)) * 100

    # Comprobar cuántos pares completos existen si se emparejan por nombre
    bases_r1_1 = {b for b, e in p1 if e == "/1"}
    bases_r2_2 = {b for b, e in p2 if e == "/2"}
    pares_recuperables = len(bases_r1_1 & bases_r2_2)

    print(f"{m:<16} | {len(p1):>5} | {r2_en_r1:>8} | {r1_en_r2:>8} | {mal_emparejados:>12} | {pct_desinc:>8.2f}% | {pares_recuperables:>12}")

# Inspección puntual de Abraham (filas 288, 400 y 701)
print("\nEjemplo real en AbrahamSimpson (cabeceras crudas):")
ab1 = leer_cabeceras(fastq_dir / "AbrahamSimpson_R1.fastq.gz")
ab2 = leer_cabeceras(fastq_dir / "AbrahamSimpson_R2.fastq.gz")
for fila in [288, 400, 701]:
    print(f"  Fila {fila:>3} -> R1: {ab1[fila-1]}   ||   R2: {ab2[fila-1]}")
