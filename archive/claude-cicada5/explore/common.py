"""Shared loaders for the exploration batteries: per-section ciphertext (and plaintext for solved sections)."""
import sys, io, contextlib, numpy as np
sys.path.insert(0,'/home/claude/cicada5'); sys.path.insert(0,'/home/claude/cicada5/ledger')
from lp import *
with contextlib.redirect_stdout(io.StringIO()):
    from transposition_test import decrypt
def all_sections():
    out=[]
    for d in sections():
        if not d["pages"]: continue
        pages=[idx(p["text"]) for p in d["pages"]]; c=np.concatenate(pages)
        if not len(c): continue
        p=decrypt(d,c); out.append(dict(name=d["_name"],c=c,p=p,pages=pages,solved=p is not None))
    return out
