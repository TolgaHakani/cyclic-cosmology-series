"""Small shared routines. Input rows are rounded values for variant A of Paper 64."""
import csv, math
def save(name,header,rows):
    with open(name+'.csv','w',encoding='utf-8',newline='') as f:
        out=csv.writer(f,lineterminator='\n')
        out.writerow(header.split())
        for row in rows:
            out.writerow([format(x,'.10g') if isinstance(x,float) else x for x in row])
def groups():
    with open('input64.csv') as f:
        for x in csv.DictReader(f):
            n=int(x['n'])
            c,t,d,p=(float(x[key]) for key in ['c','b_over_1mc','d','p'])
            yield n,[d+p*(c**m+t*(1-c**m)) for m in range(n-1,-1,-1)]
def moments(w,r):
    # K=standardised fourth moment, not excess kurtosis.
    a=sum(x*x for x in w)
    b=sum(x**4 for x in w)
    z=0.0
    history=0.0
    for x in w:
        z+=x*x*history
        history=r*(history+x*x)
    return a/2,3-1.5*b/(a*a)+3*z/(a*a)
