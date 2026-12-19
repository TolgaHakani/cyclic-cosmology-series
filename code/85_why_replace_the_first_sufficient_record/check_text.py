import csv, re
from decimal import Decimal as D
from pathlib import Path
root=Path(__file__).resolve().parent
texts=[(root/f'H85_{lang}.tex').read_text().replace('{,}','.').replace(r'\%80.15',r'80.15\%').replace(r'\%95',r'95\%') for lang in ('TR','EN')]
for desc,pattern in (('inline',r'\$([^$]+)\$'),('display',r'\\begin\{(align|equation)\}(.*?)\\end\{\1\}'),('tags',r'\\(label|cite|eqref|bibitem)\{([^}]*)\}'),('decimals',r'\d+\.\d+')):
    a,b=[re.findall(pattern,t,re.S) for t in texts]
    if a!=b:
        print(desc,len(a),len(b),[(i,u,v) for i,(u,v) in enumerate(zip(a,b)) if u!=v][:4])
        raise ValueError(desc)
    print(desc,len(a),'identical')
def data(n):
    with open(root/'results'/(n+'.csv')) as f:return list(csv.DictReader(f))
def table(t,n):
    body=t.split('\\label{'+n+'}')[1].split('\\bottomrule')[0].split('\\midrule')[1]
    return [[v.replace('\\,','') for v in re.findall(r'\$([^$]+)\$',row)] for row in body.strip().splitlines() if '&' in row]
def rounded(raw,value):
    x=D(raw.replace(r'\times10^{','e').replace('}',''));val=D(str(value))
    assert abs(x-val)<=D(5).scaleb(x.as_tuple().exponent-1),(raw,value)
for t in texts:
    assert 'Artificial intelligence tools were also used in preparing this paper.' in t or 'Makalenin hazırlanmasında yapay zeka araçları da kullanılmıştır.' in t
    assert len(re.findall(r'\\label{[^}]*}',t))==len(set(re.findall(r'\\label{[^}]*}',t)))
    assert set(re.findall(r'\\eqref{([^}]*)}',t))<=set(re.findall(r'\\label{([^}]*)}',t))
    assert set(re.findall(r'\\cite{([^}]*)}',t))==set(re.findall(r'\\bibitem{([^}]*)}',t))
    for row,f,p in zip(table(t,'trial'),data('single_first'),data('single_repeats'),strict=True):
        assert row[:3]==[p['model'].replace('D2','D_2'),f['total'],p['rejects_of_8000']]
        rounded(row[3],p['theoretical']);rounded(row[4],p['frequency'])
    for row,r in zip(table(t,'screen'),data('passive'),strict=True):
        for s,key in zip(row,['retention','p_J','n','cutoff','power','mean_screened'],strict=True):rounded(s,r[key])
    for row in table(t,'limits'):
        r=next(d for d in data('phase_check') if d['n']==row[0] and d['r']=='0.8')
        for s,key in zip(row[1:],['L_reflection','L_total','upper','mmse_at_r1'],strict=True):rounded(s,r[key])
print('Tables and references agree.')
