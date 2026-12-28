"""Export element fields and the uncoupled rate surrogate from serial Exodus output."""

from pathlib import Path
import numpy as np

def accumulate(times,indices,tau=0.40,exponent=2):
    times=np.asarray(times)
    dt=np.diff(np.r_[0.,times])
    if tau<=0 or (dt<0).any() or (indices<0).any():
        raise ValueError('Invalid time, index or relaxation time')
    drive=np.maximum(np.sqrt(indices)-1,0)**exponent
    return -np.expm1(-np.cumsum(drive*dt[:,None]/tau,axis=0))

def export(path):
    try:
        from netCDF4 import Dataset
    except ImportError:
        from scipy.io import netcdf_file
        def Dataset(file):
            return netcdf_file(str(file),'r',mmap=False)
    path=Path(path)
    with Dataset(path) as db:
        if hasattr(db,'set_auto_mask'): db.set_auto_mask(False)
        variables=db.variables
        times=variables['time_whole'][:]
        if not np.isclose(times[-1],2) and path.stem.startswith(('03','04')):
            raise ValueError('Incomplete loading cycle')
        names=[n.tobytes().split(b'\x00')[0].decode().strip() for n in variables['name_elem_var'][:]]
        if 'connect2' in variables: raise ValueError('Expected a single block')
        ids=variables['connect1'][:].astype(int)-1
        xy=np.column_stack([variables['coordx'][:],variables['coordy'][:]]) if 'coordx' in variables else variables['coord'][:2].T
        coords=xy[ids].mean(axis=1)
        keep=['s_rr','s_zz','s_tt','s_rz','s_max','e_rr','e_zz','e_tt','e_rz','e_max','dcrit']
        def field(name):
            return variables[f'vals_elem_var{names.index(name)+1}eb1'][:]
        final=[field(k)[-1] for k in keep]
        if path.stem.startswith('04'):
            d=field('dcrit')
            d[times==0]=0
            dmg=accumulate(times,d)
            final.append(dmg[-1])
            keep.append('d_sur')
            np.savetxt(path.with_suffix('.damage.csv'),np.column_stack((times,d.max(axis=1),dmg.max(axis=1))),
                       delimiter=',',header='time_s,max_dcrit,max_d_sur',comments='')
        np.savetxt(path.with_suffix('.fields.csv'),np.column_stack([coords]+final),
                   delimiter=',',header=','.join(['r_um','z_um']+keep),comments='')
        return coords,final

def illustrative_profiles():
    # Remaining three analytical illustrations from the original cone script.
    from generate import E,NU,Y,KIC
    ee=E*1e9/(1-NU**2)
    radius=0.005
    a=lambda p:(3*p*radius/(4*ee))**(1/3)
    C=(1-2*NU)/(2*np.pi*1.05**2*a(1)**2)
    pc=(KIC*1e6/(Y*C*np.sqrt(np.pi*1e-6)))**3
    p=min(30,pc)
    r=np.linspace(a(p),5*a(p),400)
    def save(name,columns,header):
        np.savetxt(name+'.csv',np.column_stack(columns),delimiter=',',header=header,comments='')
    save('surface',[r/a(p),(1-2*NU)*p/(2*np.pi*r*r)/1e9],'r_over_a,sigma_rr_GPa')
    def ki(p,c):
        return Y*C*p**(1/3)*np.sqrt(np.pi*c)*((1+1e-6/a(p))/(1+c/a(p)))**1.5
    c=np.linspace(1e-6,100e-6,450)
    save('extension',[c*1e6]+[ki(f*pc,c)/1e6 for f in (1,1.5,2)],
         'c_um,KI_at_Pc,KI_at_1p5Pc,KI_at_2Pc')
    d=np.geomspace(1e-6,100e-6,300)
    save('tip',[d*1e6,ki(1.5*pc,20e-6)/np.sqrt(2*np.pi*d)/1e9],'r_um,sigma_tip_GPa')

if __name__=='__main__':
    illustrative_profiles()
    for case in ['02_hertz','03_tip','04_linear','04_power']:
        coords,fields=export(case+'_out.e')
        if case=='04_linear': ref=(coords,fields)
        if case=='04_power':
            np.testing.assert_allclose(coords,ref[0])
            for key,i in [('sigma1',4),('Dcrit',10),('surrogate',11)]:
                print(key,'max absolute endpoint difference:',np.max(abs(fields[i]-ref[1][i])))
