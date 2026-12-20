"""Compare translated structure, math, citations and decimals."""
from pathlib import Path
import re
D=Path(__file__).resolve().parent
def take(lang):
    s=(D/('H87_'+lang+'.tex')).read_text().replace('{,}','.')
    equations=re.findall(r'\\begin\{(?:align|equation)\}([\s\S]*?)\\end\{(?:align|equation)\}',s)
    labels=re.findall(r'\\label\{(.*?)\}',s)
    assert len(set(labels))==len(labels)
    assert set(re.findall(r'\\(?:eq)?ref\{(.*?)\}',s))<=set(labels)
    numbers=re.findall(r'(?<![\d.])\d+\.\d+(?![\d.])',s.split('\\begin{thebibliography}')[0])
    refs=re.findall(r'\\bibitem\{(.*?)\}',s)
    assert set(refs)==set(x for part in re.findall(r'\\cite\{(.*?)\}',s) for x in part.split(','))
    assert len(refs)==len(set(refs))
    return equations,labels,numbers,refs
a,b=map(take,['TR','EN'])
for name,x,y in zip(('numbered math blocks','labels','decimals','references'),a,b):
    assert x==y,(name,x,y)
    print(name,len(x))
def extra(L):
    full=(D/('H87_'+L+'.tex')).read_text()
    s=full.split('\\begin{thebibliography}')[0].replace('{,}','.')
    # All inline mathematical expressions in order, normalizing percentage notation.
    math=re.findall(r'\$([^$]*)\$',s)
    math=[re.sub(r'\\%([\d.]+)',r'\1\\%',m) for m in math]
    assert re.search(r'10\.5281/zenodo\.\d+',(D/'CITATION.txt').read_text()).group() not in full
    return [re.findall(r'\\(section\*?|subsection)\{',s),math,re.findall(r'\\cite\{(.*?)\}',s)]
for name,x,y in zip(('headings','inline math','citation groups'),extra('TR'),extra('EN')):
    if x!=y:
        first=next(((i,u,v) for i,(u,v) in enumerate(zip(x,y)) if u!=v),None)
        raise AssertionError((name,len(x),len(y),first))
    print(name,len(x))
