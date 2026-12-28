#!/usr/bin/env python3
"""Extrae los CDS de los clusters de superficie de P. salmonis desde los
archivos *_cds_from_genomic.fna.gz de cada ensamble RefSeq, emparejando por
protein_id, y comprueba que la traduccion coincide con la proteina de NCBI.

Uso: build_cds_psalmonis.py <workdir> <outdir>
  workdir debe tener surfaceome_ids.csv, ncbi_raw.faa y cds/<GCF_...>.fna.gz
"""
import csv, gzip, os, re, sys

TABLA11 = {}
_b = "TTTTTTTTTTTTTTTTCCCCCCCCCCCCCCCCAAAAAAAAAAAAAAAAGGGGGGGGGGGGGGGG"
_aa = "FFLLSSSSYY**CC*WLLLLPPPPHHQQRRRRIIIMTTTTNNKKSSRRVVVVAAAADDEEGGGG"
_n = "TCAG"
i = 0
for a in _n:
    for b in _n:
        for c in _n:
            TABLA11[a + b + c] = _aa[i]; i += 1
# tabla 11 (bacterias): solo cambian los codones de inicio, no el cuerpo

def traducir(seq):
    seq = seq.upper().replace("U", "T")
    aa = []
    for i in range(0, len(seq) - len(seq) % 3, 3):
        aa.append(TABLA11.get(seq[i:i+3], "X"))
    return "".join(aa)

def read_fasta(path, opener=open):
    name, parts = None, []
    with opener(path, "rt") as fh:
        for line in fh:
            if line.startswith(">"):
                if name: yield name, "".join(parts)
                name, parts = line[1:].rstrip("\n"), []
            else:
                parts.append(line.strip())
    if name: yield name, "".join(parts)

def main(workdir, outdir):
    os.makedirs(outdir, exist_ok=True)
    rows = list(csv.DictReader(open(os.path.join(workdir, "surfaceome_ids.csv"))))
    prot = {n.split()[0]: s for n, s in read_fasta(os.path.join(workdir, "ncbi_raw.faa"))}

    por_asm = {}
    for r in rows:
        por_asm.setdefault(r["assembly"], []).append(r)

    clase_tag = {"OMP (barril beta)": "OMP", "secretada/periplasmica": "SEC",
                 "membrana con PS": "MPS"}
    encontrados, avisos = {}, []
    for asm, rs in por_asm.items():
        buscar = {r["rep_protein"] for r in rs}
        path = os.path.join(workdir, "cds", asm + ".fna.gz")
        if not os.path.exists(path):
            avisos += [(r["rep_protein"], f"sin CDS de {asm}") for r in rs]; continue
        for hdr, seq in read_fasta(path, gzip.open):
            m = re.search(r"\[protein_id=([^\]]+)\]", hdr)
            if m and m.group(1) in buscar and m.group(1) not in encontrados:
                encontrados[m.group(1)] = (seq, hdr)

    # Algunos representantes caen en un contig partido y su CDS es parcial
    # ([location=<1..>211]). Como la accesion WP_ es no redundante, se busca una
    # copia completa de la misma proteina en los demas ensambles descargados.
    def completa(acc, esperado):
        for asm in sorted(por_asm):
            path = os.path.join(workdir, "cds", asm + ".fna.gz")
            if not os.path.exists(path):
                continue
            for hdr, seq in read_fasta(path, gzip.open):
                m = re.search(r"\[protein_id=([^\]]+)\]", hdr)
                if not m or m.group(1) != acc:
                    continue
                if "<" in hdr or ">" in re.search(r"\[location=([^\]]+)\]", hdr).group(1) if re.search(r"\[location=([^\]]+)\]", hdr) else False:
                    continue
                aa = traducir(seq).rstrip("*")
                if aa == esperado or (esperado[:1] == "M" and aa[1:] == esperado[1:]):
                    return seq, hdr
        return None

    recs = []
    for r in rows:
        acc = r["rep_protein"]
        if acc not in encontrados:
            avisos.append((acc, "CDS no hallado en su ensamble")); continue
        nt, hdr = encontrados[acc]
        # [frame=N] indica en que base empieza el primer codon completo de un
        # CDS parcial por el borde del contig
        mf = re.search(r"\[frame=(\d)\]", hdr)
        opciones = [0] + ([int(mf.group(1)) - 1] if mf else [])
        aa = traducir(nt).rstrip("*")
        esperado = prot[acc]
        for d in opciones:
            cand = traducir(nt[d:]).rstrip("*")
            if cand == esperado or (esperado[:1] == "M" and cand[1:] == esperado[1:]):
                aa, nt = cand, nt[d:]
                break
            if esperado.startswith(cand) and len(cand) > len(aa):
                aa, nt = cand, nt[d:]
        # el primer codon se traduce como M sea cual sea (GTG/TTG de inicio)
        if aa and esperado and aa[1:] == esperado[1:] and esperado[0] == "M":
            ok = True
        else:
            ok = (aa == esperado)
        parcial = ""
        if not ok and (esperado.startswith(aa) or esperado.endswith(aa)) and len(aa) >= len(esperado) - 1:
            # CDS cortado por el borde del contig: falta a lo sumo un codon
            ok, parcial = True, " parcial=1"
        if not ok:
            alt = completa(acc, esperado)
            if alt is None:
                avisos.append((acc, f"CDS parcial; sin copia completa ({len(aa)} aa vs {len(esperado)})"))
                continue
            nt, hdr = alt
            avisos.append((acc, f"CDS parcial en {r['assembly']}; se tomo una copia completa de otro ensamble"))
        loc = re.search(r"\[location=([^\]]+)\]", hdr)
        gene = re.search(r"\[gene=([^\]]+)\]", hdr)
        prod = re.sub(r"\s+", " ", r["product"]).strip()
        cab = (f'{acc} clase={clase_tag[r["clase"]]} tipo={r["tipo"]} '
               f'f_LF89={float(r["f_LF89"]):.3f} f_EM90={float(r["f_EM90"]):.3f} '
               f'L_nt={len(nt)} L_aa={len(esperado)} asm={r["assembly"]} '
               f'{"gene=" + gene.group(1) + " " if gene else ""}'
               f'{"location=" + loc.group(1) + " " if loc else ""}product="{prod}"{parcial}')
        recs.append((r, cab, nt))

    def escribir(nombre, subset):
        with open(os.path.join(outdir, nombre), "w") as fh:
            for _, cab, nt in subset:
                fh.write(f">{cab}\n")
                fh.write("\n".join(nt[i:i+60] for i in range(0, len(nt), 60)) + "\n")
        print(f"{nombre}: {len(subset)} secuencias")

    escribir("psalmonis_surfaceome_secretome_cds.fna", recs)
    escribir("psalmonis_surfaceome_core181_cds.fna",
             [x for x in recs if x[0]["tipo"] == "core-ambos"])
    escribir("psalmonis_surfaceome_genogrupo25_cds.fna",
             [x for x in recs if x[0]["tipo"] in ("solo-LF89", "solo-EM90")])

    if avisos:
        print(f"\nAVISOS ({len(avisos)}):")
        for a, m in avisos[:40]:
            print(f"  {a}: {m}")

if __name__ == "__main__":
    main(sys.argv[1], sys.argv[2])
