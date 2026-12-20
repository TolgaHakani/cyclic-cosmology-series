"""Exhaustion of Boolean valuations of the conditionals, no weights or priors."""
from itertools import product

def implies(a,b):
    return (not a) or b

models=list(product([False, True],repeat=3))
assert not any(implies(D,P) and O and not P and D for O,P,D in models)
print("O P D assignments:",len(models),"counterexamples to the prior-law exclusion: 0")
rows=list(product([False,True],repeat=4))
def counterexamples(skip):
    for B,E,I,N in rows:
        extra=[implies(B,E),implies(B and E,I or N),implies(B,not N)]
        if all(p for j,p in enumerate(extra,1) if j!=skip) and not implies(B,I):
            yield ''.join(str(int(i)) for i in (B,E,I,N))
print("B E I N assignments:",len(rows))
answers=[list(counterexamples(i)) for i in range(4)]
assert answers==[[],['1000'],['1100'],['1101']],answers
for skip,values in enumerate(answers):
    print("omitted premise",skip if skip else "none","counterexamples",len(values),*values)
