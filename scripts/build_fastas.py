#!/usr/bin/env python3
"""Construye los FASTA del surfaceome/secretoma de P. salmonis y de los
receptores curados de S. salar, a partir de las tablas de los pasos 1 y 2.

Entradas:
  - surfaceome_ids.csv          (773 clusters de superficie, con accesion WP_ representativa)
  - ncbi_raw.faa                (secuencias WP_ descargadas de NCBI protein)
  - receptores_curados.csv      (216 receptores, con accesion UniProt)
  - receptores_tier0.csv        (panel tier-0 de 32)
  - uniprot_raw.faa             (secuencias descargadas de UniProt)

Salidas (en el directorio indicado):
  psalmonis_surfaceome_secretome.faa       773 clusters
  psalmonis_surfaceome_core181.faa         181 core de ambos genogrupos
  psalmonis_surfaceome_genogrupo25.faa     25 especificos de genogrupo
  ssalar_receptores_216.faa                216 receptores curados
  ssalar_receptores_tier0_32.faa           panel tier-0
  *_ids.csv                                tablas de ID para mapear expresion
"""
import csv, sys, os, re

def read_fasta(path):
    seqs, name, parts = {}, None, []
    with open(path) as fh:
        for line in fh:
            line = line.rstrip("\n")
            if line.startswith(">"):
                if name: seqs[name] = ("".join(parts), desc)
                name = line[1:].split()[0]
                desc = line[1:]
                parts = []
            else:
                parts.append(line.strip())
    if name: seqs[name] = ("".join(parts), desc)
    return seqs

# Entradas de UniProt truncadas; la secuencia completa esta en el suplemento
# RefSeq (refseq_suplemento.faa). Ver README.
TRUNCADAS = {"C0PUP8", "B5XEH9"}


def wrap(s, w=60):
    return "\n".join(s[i:i+w] for i in range(0, len(s), w))

def main(workdir, outdir):
    os.makedirs(outdir, exist_ok=True)
    report = []

    # --- lado patogeno -------------------------------------------------
    ncbi = read_fasta(os.path.join(workdir, "ncbi_raw.faa"))
    # NCBI devuelve las accesiones con version; indexamos por accesion completa
    rows = list(csv.DictReader(open(os.path.join(workdir, "surfaceome_ids.csv"))))
    clase_tag = {"OMP (barril beta)": "OMP", "secretada/periplasmica": "SEC",
                 "membrana con PS": "MPS"}
    recs, mism = [], []
    for r in rows:
        acc = r["rep_protein"]
        if acc not in ncbi:
            mism.append((acc, "ausente en NCBI")); continue
        seq, _ = ncbi[acc]
        if len(seq) != int(r["largo_aa"]):
            mism.append((acc, f'largo {len(seq)} vs {r["largo_aa"]} en la tabla'))
        prod = re.sub(r"\s+", " ", r["product"]).strip()
        hdr = (f'{acc} clase={clase_tag[r["clase"]]} tipo={r["tipo"]} '
               f'f_LF89={float(r["f_LF89"]):.3f} f_EM90={float(r["f_EM90"]):.3f} '
               f'L={len(seq)} asm={r["assembly"]} product="{prod}"')
        recs.append((r, hdr, seq))

    def write(path, subset):
        with open(os.path.join(outdir, path), "w") as fh:
            for _, hdr, seq in subset:
                fh.write(f">{hdr}\n{wrap(seq)}\n")
        report.append(f"{path}: {len(subset)} secuencias")

    write("psalmonis_surfaceome_secretome.faa", recs)
    write("psalmonis_surfaceome_core181.faa",
          [x for x in recs if x[0]["tipo"] == "core-ambos"])
    write("psalmonis_surfaceome_genogrupo25.faa",
          [x for x in recs if x[0]["tipo"] in ("solo-LF89", "solo-EM90")])

    with open(os.path.join(outdir, "psalmonis_surfaceome_ids.csv"), "w", newline="") as fh:
        w = csv.writer(fh)
        w.writerow(["rep_protein", "assembly", "clase", "tipo", "product",
                    "largo_aa", "freq_92", "f_LF89", "f_EM90"])
        for r, _, seq in recs:
            w.writerow([r["rep_protein"], r["assembly"], r["clase"], r["tipo"],
                        r["product"], len(seq), r["freq_92"], r["f_LF89"], r["f_EM90"]])

    # --- lado hospedador ------------------------------------------------
    uni = read_fasta(os.path.join(workdir, "uniprot_raw.faa"))
    byacc = {}
    for k, v in uni.items():
        acc = k.split("|")[1] if "|" in k else k
        byacc[acc] = v

    def host_set(table, fname):
        rows = list(csv.DictReader(open(table)))
        out = []
        for r in rows:
            acc = r["Entry"]
            if acc not in byacc:
                mism.append((acc, "ausente en UniProt")); continue
            seq, _ = byacc[acc]
            if len(seq) != int(r["largo_aa"]):
                mism.append((acc, f'largo {len(seq)} vs {r["largo_aa"]} en la tabla'))
            prot = re.sub(r"\s+", " ", r["proteina"]).strip()
            trunc = " trunc=1" if acc in TRUNCADAS else ""
            hdr = (f'{acc} gen={r["gen"]} familia="{r["familia"]}" L={len(seq)} '
                   f'PS={r["peptido_senal"]} TM={r["transmembrana"]}{trunc} proteina="{prot}"')
            out.append((r, hdr, seq))
        with open(os.path.join(outdir, fname), "w") as fh:
            for _, hdr, seq in out:
                fh.write(f">{hdr}\n{wrap(seq)}\n")
        report.append(f"{fname}: {len(out)} secuencias")
        return out

    cur = host_set(os.path.join(workdir, "receptores_curados.csv"),
                   "ssalar_receptores_216.faa")
    host_set(os.path.join(workdir, "receptores_tier0.csv"),
             "ssalar_receptores_tier0_32.faa")

    with open(os.path.join(outdir, "ssalar_receptores_ids.csv"), "w", newline="") as fh:
        w = csv.writer(fh)
        w.writerow(["Entry", "gen", "proteina", "familia", "largo_aa",
                    "peptido_senal", "transmembrana"])
        for r, _, seq in cur:
            w.writerow([r["Entry"], r["gen"], r["proteina"], r["familia"], len(seq),
                        r["peptido_senal"], r["transmembrana"]])

    # suplemento RefSeq para las entradas truncadas
    sup = os.path.join(workdir, "refseq_suplemento.faa")
    if os.path.exists(sup):
        with open(sup) as fh, open(os.path.join(outdir, "ssalar_receptores_refseq_suplemento.faa"), "w") as out:
            out.write(fh.read())
        report.append("ssalar_receptores_refseq_suplemento.faa: 2 secuencias (ITGB1, ITGB3 completas)")

    print("\n".join(report))
    if mism:
        print(f"\nAVISOS ({len(mism)}):")
        for a, m in mism:
            print(f"  {a}: {m}")

if __name__ == "__main__":
    main(sys.argv[1], sys.argv[2])
