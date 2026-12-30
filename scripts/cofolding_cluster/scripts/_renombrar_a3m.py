#!/usr/bin/env python3
"""colabfold_search nombra los a3m por indice; aqui se renombran al chain_id del FASTA."""
import sys, os, shutil
fa, src, dst = sys.argv[1], sys.argv[2], sys.argv[3]
nombres=[l[1:].split()[0] for l in open(fa) if l.startswith(">")]
os.makedirs(dst, exist_ok=True)
for i,n in enumerate(nombres):
    p=os.path.join(src, f"{i}.a3m")
    if os.path.exists(p): shutil.copy(p, os.path.join(dst, f"{n}.a3m"))
    else: print("falta", n)
