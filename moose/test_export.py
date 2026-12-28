"""Exercise the serial Exodus reader with a manufactured one-element NetCDF file."""
import tempfile
from pathlib import Path
import numpy as np
from scipy.io import netcdf_file
from postprocess import export
names='s_rr s_zz s_tt s_rz s_max e_rr e_zz e_tt e_rz e_max dcrit'.split()
with tempfile.TemporaryDirectory() as tmp:
    p=Path(tmp)/'04_linear_out.e'
    with netcdf_file(str(p),'w') as db:
        for k,n in dict(nodes=4,el=1,nt=3,nvar=11,width=33).items():
            db.createDimension(k,n)
        def var(name,dtype,dims,data):
            db.createVariable(name,dtype,tuple(dims.split()))[:]=data
        var('time_whole','d','nt',[0,1,2])
        var('coordx','d','nodes',[0,1,1,0])
        var('coordy','d','nodes',[0,0,1,1])
        var('connect1','i','el nodes',[[1,2,3,4]])
        var('name_elem_var','c','nvar width',np.array(names,dtype='S33').view('S1').reshape(11,33))
        for i in range(1,12):
            var('vals_elem_var%deb1'%i,'d','nt el',[[0.],[4.],[4.]])
    xy,fields=export(p)
    np.testing.assert_allclose(xy,[[0.5,0.5]])
    np.testing.assert_allclose(fields[-1],[1-np.exp(-5)])
    assert p.with_suffix('.fields.csv').exists()
print('Synthetic Exodus field and history export passed.')
