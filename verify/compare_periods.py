"""Compare with the independent direct cuts/half-line integration in the
included MIT-licensed Julsgaard code. No precomputed target logs are used.
The default checks 256 bits of the fresh, independently generated matrices;
--full compares every bit from a directory of completed original runs.
"""
from pathlib import Path
import argparse,importlib,sys
from periods import data

if not __debug__:raise RuntimeError("assertions required")
if hasattr(sys,"set_int_max_str_digits"):sys.set_int_max_str_digits(0)
sys.path.insert(0,str(Path(__file__).resolve().parents[1]/'vendor'/'julsgaard'/'cusp_bounds'))
def read(path):
    s=path.read_text().strip()
    assert s.startswith('lattice_rows=[') and s.endswith('];')
    return [list(map(int,r.split(','))) for r in s[14:-2].split(';')]

def original(name,bits):
    J=importlib.import_module('verify_677_ratio_'+name+'_lattice')
    if name=='four':
        parts={n:J.component(n,bits+64) for n in J.COMPONENTS}
    else:
        parts={n:J.enclose_piece(n,bits+64) for n in J.JOBS}
    return J.lattice_rows(J.normalized_logs(parts,bits+64),bits)

def check(name,folder,old):
    scale=data[name][3]
    full=read(folder/(name+'-real.gp'))
    bits=scale if old else 256
    other=read(old/(name+'.gp')) if old else original(name,bits)
    n=len(data[name][2])+2
    for M,s in [(full,scale),(other,bits)]:
        assert len(M)==n+2 and all(len(r)==n+2 for r in M)
        assert all(M[i][:n]==[int(i==j) for j in range(n)] for i in range(n+2))
        assert M[-2:]==[[0]*n+[2**s,0],[0]*n+[0,2**s]]
    for j in (n,n+1):
        signs=[sg for sg in (1,-1) if all((full[i][j] if sg==1 else -full[i][j]-1)
                         //2**(scale-bits)==other[i][j] for i in range(n))]
        assert len(signs)==1,(name,j,signs)
        print(name,'column',j-n,'orientation',signs[0],'checked',n,'entries at',bits,'bits PASS')

if __name__=='__main__':
    p=argparse.ArgumentParser()
    p.add_argument('--folder',type=Path,default=Path('logs/j5'))
    p.add_argument('--full',type=Path)
    p.add_argument('names',nargs='*')
    a=p.parse_args()
    for name in (a.names or data):check(name,a.folder,a.full)
