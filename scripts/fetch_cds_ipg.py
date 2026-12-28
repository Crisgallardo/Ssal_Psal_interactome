#!/usr/bin/env python3
"""Para los representantes cuyo CDS en su ensamble esta partido por el borde de
un contig, busca en el informe IPG de NCBI una copia completa del gen (misma
proteina identica) y baja ese rango de nucleotidos.

Uso: fetch_cds_ipg.py <workdir> <acc1> [acc2 ...]  -> escribe cds_ipg.fna
"""
import sys, os, time, urllib.parse, urllib.request

EUTILS = "https://eutils.ncbi.nlm.nih.gov/entrez/eutils/"

def get(url, params):
    data = urllib.parse.urlencode(params).encode()
    with urllib.request.urlopen(urllib.request.Request(url, data=data), timeout=120) as r:
        return r.read().decode()

def prot_len(workdir, acc):
    name, n = None, {}
    seq = {}
    with open(os.path.join(workdir, "ncbi_raw.faa")) as fh:
        for line in fh:
            if line.startswith(">"):
                name = line[1:].split()[0]; seq[name] = ""
            else:
                seq[name] += line.strip()
    return seq[acc]

def main(workdir, accs):
    out = []
    for acc in accs:
        prot = prot_len(workdir, acc)
        objetivo = 3 * (len(prot) + 1)          # CDS completo con codon de parada
        ipg = get(EUTILS + "efetch.fcgi",
                  {"db": "protein", "id": acc, "rettype": "ipg", "retmode": "text"})
        elegido = None
        for linea in ipg.splitlines()[1:]:
            c = linea.split("\t")
            if len(c) < 9 or c[1] != "CDS":
                continue
            nuc, ini, fin, hebra = c[2], c[3], c[4], c[5]
            try:
                largo = int(fin) - int(ini) + 1
            except ValueError:
                continue
            if largo == objetivo:
                elegido = (nuc, ini, fin, hebra, c[6] if len(c) > 6 else "")
                break
        if elegido is None:
            print(f"{acc}: sin copia completa en el informe IPG")
            continue
        nuc, ini, fin, hebra, org = elegido
        fasta = get(EUTILS + "efetch.fcgi",
                    {"db": "nuccore", "id": nuc, "rettype": "fasta", "retmode": "text",
                     "seq_start": ini, "seq_stop": fin,
                     "strand": "2" if hebra == "-" else "1"})
        seq = "".join(l.strip() for l in fasta.splitlines() if not l.startswith(">"))
        out.append((acc, nuc, ini, fin, hebra, seq))
        print(f"{acc}: {len(seq)} nt desde {nuc}:{ini}-{fin}({hebra})")
        time.sleep(0.4)
    with open(os.path.join(workdir, "cds_ipg.fna"), "w") as fh:
        for acc, nuc, ini, fin, hebra, seq in out:
            fh.write(f">{acc} fuente_nt={nuc}:{ini}-{fin}({hebra})\n")
            fh.write("\n".join(seq[i:i+60] for i in range(0, len(seq), 60)) + "\n")

if __name__ == "__main__":
    main(sys.argv[1], sys.argv[2:])
