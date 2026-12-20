"""Two ideal clocks. One display jumps, the other moves at half rate."""
from pathlib import Path
import csv
from fractions import Fraction as F
root=Path(__file__).resolve().parents[1]
def generate():
    events=[(3,0),(4,0),(4,1),(5,1),(6,1)]
    vals=[(t,j,3+t,3+t-j,F(t+9,2)) for t,j in events]
    assert vals[0][3]==vals[0][4] and vals[3][3]==vals[3][4]
    assert vals[2][3]!=vals[2][4] and vals[4][3]!=vals[4][4]
    assert vals[3][3]-vals[2][3]==1 and vals[3][4]-vals[2][4]==F(1,2)
    with (root/'results'/'two_clocks.csv').open('w',newline='') as f:
        w=csv.writer(f,lineterminator='\n')
        w.writerow(['elapsed_h','adjustment_applied','reference_h','A_h','B_h'])
        w.writerows(vals)
if __name__=='__main__':
    generate()
    print('Two clocks agree at 3 and 5, disagree at 4 and 6.')
