"""Independent numerical and static checks. No MOOSE runtime required."""
import json,re,math
from pathlib import Path
import numpy as np
from postprocess import accumulate
root=Path(__file__).resolve().parent
grids=json.loads((root/'grids.json').read_text())
def expr_at(s,prop,**variables):
    expr=s.split("property_name = '"+prop+"'")[1].split("expression = '")[1].split("'")[0]
    # Translate the four elementary operations in the locally generated inputs.
    import ast
    tree=ast.parse(expr.replace('^','**').replace('if(','choose('),mode='eval')
    env=dict(variables,choose=lambda c,y,n:y if c else n,sqrt=math.sqrt,max=max)
    for n in ast.walk(tree):
        assert isinstance(n,(ast.Expression,ast.Name,ast.Load,ast.BinOp,ast.Constant,ast.Add,ast.Sub,
            ast.Mult,ast.Div,ast.Pow,ast.Compare,ast.Lt,ast.Call))
        if isinstance(n,ast.Name): assert n.id in env
    return eval(compile(tree,'expression','eval'),{'__builtins__':{}},env)
for f in sorted(root.glob('0*.i')):
    s=f.read_text()
    depth=0
    for line in s.splitlines():
        line=line.strip()
        if line.startswith('['):depth+=-1 if line=='[]' else 1
        assert depth>=0
    assert depth==0
    if f.stem=='01_cone':
        pc=float(s.split('[f_Pc_N]')[1].split("expression = '")[1].split("'")[0])
        assert abs(pc-136.93716280555)<1e-8
        print('Analytical threshold',pc,'N')
        continue
    g=grids[f.stem]
    assert min(g['dx']+g['dy'])>0
    for axis in ['dx','dy']:
        assert abs(sum(g[axis])-(12*g['a'] if 'a' in g else 50))<1e-9
    if 'a' in g:
        a=g['a']
        x,w=np.polynomial.legendre.leggauss(2)
        force=0
        for j in range(36):
            r=a*(j+(x+1)/2)/36
            force+=np.sum(w*2*np.pi*r*(900/(2*np.pi*a*a))*np.sqrt(1-(r/a)**2))*a/72
        assert abs(force/300-1)<0.001
        print('Integrated prescribed traction',force,'mN')
        continue
    k=g['penalty']
    def tr(r,t,z=0):
        return np.array([expr_at(s,'p_'+v,x=r,ur=0,uz=z,t=t) for v in ['ur','uz']])
    np.testing.assert_allclose(tr(0,1),[0,k*2.5*0.5**g['power']])
    np.testing.assert_allclose(tr(0,2),[0,k*2.5])
    np.testing.assert_allclose(tr(20,2),[0,0])
    np.testing.assert_allclose(tr(0,2,3),[0,0])
    for r in [1.,3.]:
        pr,pz=tr(r,2)
        slope=(tr(r-1e-5,2)[1]-tr(r+1e-5,2)[1])/(2e-5*k)
        assert abs(pr/pz-slope)<1e-7
    print(f.stem,'passes cap, cone, separation and loading checks')
d=accumulate([0,1,2],np.array([[0,0],[4,0],[4,1.]]))
np.testing.assert_allclose(d[-1],[1-np.exp(-5),0])
print('Surrogate history passes. These checks do not run the MOOSE solver.')
