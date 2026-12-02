"""Regenerate the smooth numerical curves in this book (Python 3 and SciPy).
Run in the directory containing this script. XeLaTeX uses the ready-made .dat files."""
from pathlib import Path
from math import pi,hypot
from scipy.special import fresnel,jv,jn_zeros,airy,ai_zeros
def contour(b,a,z):
    lo,hi=b,b+2*a
    for _ in range(60):
        s=(lo+hi)/2
        if s*s*(1-(a/hypot(s,z))**3)>b*b:hi=s
        else:lo=s
    return (lo+hi)/2
def values(name):
    ends={'fresnel':(-3,3.4),'airy-disc':(0,4.5),'gravity':(0,7),'membrane1':(0,4),'membrane2':(0,4)}
    if name.startswith('sphere'):
        a,b,side=(float(val) for val in name.split('_')[1:])
        bound=2 if a==1 else 3
        for i in range(161):
            z=bound*(i/80-1);yield side*contour(b,a,z),z
        return
    left,right=ends[name]
    if name.startswith('membrane'):zero=jn_zeros(0,2)[int(name[-1])-1]
    if name=='gravity':ground=-ai_zeros(1)[0][0]
    for k in range(241):
        x=left+(right-left)*k/240
        if name=='fresnel':
            S,C=fresnel(x);y=1.1*((.5+C)**2+(.5+S)**2)
        elif name=='airy-disc':y=2.45*(1 if x==0 else jv(1,2*x)/x)**2
        elif name=='gravity':y=3*airy(x-ground)[0]
        else:y=1.12*jv(0,zero*x/4)
        yield x,y
def save(directory,name):
    directory.mkdir(parents=True,exist_ok=True)
    (directory/(name+'.dat')).write_text('x y\n'+''.join(f'{x:.10f} {y:.10f}\n' for x,y in values(name)))
if __name__=='__main__':
    directory=Path(__file__).resolve().parent
    for file in directory.glob('*.dat'):save(directory,file.stem)
