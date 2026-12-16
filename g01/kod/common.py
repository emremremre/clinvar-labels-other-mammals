"""Shared helpers."""
import re
T=dict(zip('Ala Arg Asn Asp Cys Gln Glu Gly His Ile Leu Lys Met Phe Pro Ser Thr Trp Tyr Val'.split(),'ARNDCQEGHILKMFPSTWYV'))
def blosum(p='veri/BLOSUM62.txt'):
    L=[l.split() for l in open(p) if l.strip() and l[0]!='#']; return {(r[0],c):int(x) for r in L[1:] for c,x in zip(L[0],r[1:])}
PRO=re.compile(r'^(?:[A-Z]{2}_\d+(?:\.\d+)?:)?p\.\(?([A-Z][a-z]{2})(\d+)([A-Z][a-z]{2}|=|\*)\)?$')
def parse_pro(h):
    """p.Arg12Trp -> ('mis','R',12,'W'); nonsense -> 'non'; synonymous -> 'syn'; anything else None"""
    m=PRO.match(h or '')
    if not m or m[1] not in T: return None
    a=m[3]
    if a in ('Ter','*'): return ('non',T[m[1]],int(m[2]),'*')
    if a=='=' or a==m[1]: return ('syn',T[m[1]],int(m[2]),T[m[1]])
    return ('mis',T[m[1]],int(m[2]),T[a]) if a in T else None
