"""Compare translated draft structure, math, citations and decimals."""
from pathlib import Path
import re
D=Path(__file__).resolve().parent
def take(lang):
    s=(D/('H86_'+lang+'.tex')).read_text().replace('{,}','.')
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
