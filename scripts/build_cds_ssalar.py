#!/usr/bin/env python3
"""Baja los CDS de los receptores curados de S. salar.

Para cada entrada de UniProt usa su referencia cruzada: si apunta a una proteina
RefSeq (XP_) se busca su ARNm (XM_) con elink y se extrae el CDS cuyo protein_id
coincide; si apunta a un registro de nucleotidos de EMBL/GenBank se extrae el CDS
de ese registro. Comprueba que la traduccion coincide con la proteina de UniProt.

Uso: build_cds_ssalar.py <workdir> <outdir>
"""
import csv, os, re, sys, time, urllib.parse, urllib.request

EUTILS = "https://eutils.ncbi.nlm.nih.gov/entrez/eutils/"
CODON = {}
_n = "TCAG"
_aa = "FFLLSSSSYY**CC*WLLLLPPPPHHQQRRRRIIIMTTTTNNKKSSRRVVVVAAAADDEEGGGG"
i = 0
for a in _n:
    for b in _n:
        for c in _n:
            CODON[a + b + c] = _aa[i]; i += 1


def traducir(seq):
    seq = seq.upper().replace("U", "T")
    return "".join(CODON.get(seq[i:i+3], "X") for i in range(0, len(seq) - len(seq) % 3, 3))


def post(url, params):
    data = urllib.parse.urlencode(params).encode()
    for intento in range(4):
        try:
            with urllib.request.urlopen(urllib.request.Request(url, data=data), timeout=180) as r:
                return r.read().decode()
        except Exception:
            if intento == 3:
                raise
            time.sleep(2 * (intento + 1))


def read_fasta_text(txt):
    name, parts = None, []
    for line in txt.splitlines():
        if line.startswith(">"):
            if name:
                yield name, "".join(parts)
            name, parts = line[1:], []
        else:
            parts.append(line.strip())
    if name:
        yield name, "".join(parts)


def main(workdir, outdir):
    os.makedirs(outdir, exist_ok=True)
    prot = {}
    name = None
    for line in open(os.path.join(workdir, "uniprot_raw.faa")):
        if line.startswith(">"):
            name = line[1:].split()[0].split("|")[1]
            prot[name] = ""
        else:
            prot[name] += line.strip()

    xrefs = {}
    for linea in open(os.path.join(workdir, "uni_xrefs.tsv")):
        c = linea.rstrip("\n").split("\t")
        xrefs[c[0]] = ([x for x in c[1].strip(";").split(";") if x] if c[1] else [],
                       [x for x in c[2].strip(";").split(";") if x] if len(c) > 2 and c[2] else [])

    # XP_ -> XM_ leyendo la linea DBSOURCE del registro GenPept, en lotes
    xps = sorted({x for v in xrefs.values() for x in v[0]})
    xp2xm = {}
    for i in range(0, len(xps), 50):
        txt = post(EUTILS + "efetch.fcgi",
                   {"db": "protein", "id": ",".join(xps[i:i+50]),
                    "rettype": "gp", "retmode": "text"})
        actual = None
        for linea in txt.splitlines():
            if linea.startswith("VERSION"):
                actual = linea.split()[1]
            elif linea.startswith("DBSOURCE") and actual:
                m = re.search(r"([NX][MR]_\d+\.\d+)", linea)
                if m:
                    xp2xm[actual] = m.group(1)
        time.sleep(0.4)
    print(f"ARNm resueltos: {len(xp2xm)} de {len(xps)}")

    recs, avisos = [], []
    cache = {}

    def cds_de(nt_acc, buscar_prot):
        if nt_acc not in cache:
            cache[nt_acc] = post(EUTILS + "efetch.fcgi",
                                 {"db": "nuccore", "id": nt_acc,
                                  "rettype": "fasta_cds_na", "retmode": "text"})
            time.sleep(0.4)
        for hdr, seq in read_fasta_text(cache[nt_acc]):
            m = re.search(r"\[protein_id=([^\]]+)\]", hdr)
            if buscar_prot is None or (m and m.group(1) == buscar_prot):
                return seq, hdr
        return None

    rows = list(csv.DictReader(open(os.path.join(workdir, "receptores_curados.csv"))))
    tier0 = {r["Entry"] for r in csv.DictReader(open(os.path.join(workdir, "receptores_tier0.csv")))}

    for r in rows:
        acc = r["Entry"]
        xp_list, embl_list = xrefs.get(acc, ([], []))
        res, fuente = None, ""
        for xp in xp_list:
            xm = xp2xm.get(xp)
            if xm:
                res = cds_de(xm, xp)
                if res:
                    fuente = xm
                    break
        if res is None:
            for embl in embl_list:
                res = cds_de(embl, None)
                if res:
                    fuente = embl
                    break
        if res is None:
            avisos.append((acc, "sin CDS (sin ARNm ni registro de nucleotidos utilizable)"))
            continue
        nt, hdr = res
        aa = traducir(nt).rstrip("*")
        esperado = prot[acc]
        if aa == esperado:
            exacta = ""
        elif esperado.startswith(aa) or aa.startswith(esperado):
            exacta = " coincidencia=parcial"
            avisos.append((acc, f"CDS parcial ({len(aa)} aa de {len(esperado)}); fuente {fuente}"))
        else:
            # mismo gen pero isoforma o alelo distinto del de UniProt
            n = min(len(aa), len(esperado))
            dif = sum(1 for i in range(n) if aa[i] != esperado[i]) + abs(len(aa) - len(esperado))
            if n and dif / n <= 0.10:
                exacta = f" coincidencia=divergente({dif}_dif)"
                avisos.append((acc, f"la secuencia del ARNm difiere en {dif} residuos de la de UniProt; fuente {fuente}"))
            else:
                avisos.append((acc, f"traduccion no coincide ({len(aa)} aa vs {len(esperado)}); fuente {fuente}"))
                continue
        prot_n = re.sub(r"\s+", " ", r["proteina"]).strip()
        cab = (f'{acc} gen={r["gen"]} familia="{r["familia"]}" L_nt={len(nt)} '
               f'L_aa={len(esperado)} fuente_nt={fuente} '
               f'PS={r["peptido_senal"]} TM={r["transmembrana"]} proteina="{prot_n}"{exacta}')
        recs.append((r, cab, nt))

    def escribir(nombre, subset):
        with open(os.path.join(outdir, nombre), "w") as fh:
            for _, cab, nt in subset:
                fh.write(f">{cab}\n")
                fh.write("\n".join(nt[i:i+60] for i in range(0, len(nt), 60)) + "\n")
        print(f"{nombre}: {len(subset)} secuencias")

    escribir("ssalar_receptores_216_cds.fna", recs)
    escribir("ssalar_receptores_tier0_32_cds.fna", [x for x in recs if x[0]["Entry"] in tier0])

    if avisos:
        print(f"\nAVISOS ({len(avisos)}):")
        for a, m in avisos:
            print(f"  {a}: {m}")


if __name__ == "__main__":
    main(sys.argv[1], sys.argv[2])
