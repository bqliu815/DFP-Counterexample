# SPDX-License-Identifier: MIT
"""Read the native MATLAB run and check the saved trajectories in x coordinates."""
from pathlib import Path
import argparse, ctypes as ct, hashlib, json, sys
import numpy as np
from scipy.spatial import cKDTree

root = Path('results/section5')
from certify import load_binary64

def read_json(path):
    return json.loads((root/path).read_text())

def sha(path):
    return hashlib.sha256((root/path).read_bytes()).hexdigest()

def geometry(keys, library=None):
    if library is None:
        import h5py
        with h5py.File(root/'geometry.mat') as f:
            return {k:np.asarray(f['geometry'][k]).T.squeeze() for k in keys}
    for name in ['libaec.0.dylib','libsz.2.dylib']:
        if (library.parent/name).exists():
            ct.CDLL(str(library.parent/name))
    h = ct.CDLL(str(library))
    def call(name, ret, types, *values):
        func = getattr(h, name)
        func.restype, func.argtypes = ret, types
        value = func(*values)
        if value < 0:
            raise RuntimeError(name)
        return value
    hid, ptr, ci = ct.c_int64, ct.c_void_p, ct.c_int
    f = call('H5Fopen', hid, [ct.c_char_p,ct.c_uint,hid], bytes(root/'geometry.mat'),0,0)
    result = {}
    try:
        for key in keys:
            ds = call('H5Dopen2',hid,[hid,ct.c_char_p,hid], f, ('/geometry/'+key).encode(),0)
            try:
                sp = call('H5Dget_space',hid,[hid],ds)
                try:
                    dims = np.zeros(32,dtype=np.uint64)
                    rank = call('H5Sget_simple_extent_dims',ci,[hid,ptr,ptr],sp,dims.ctypes.data,None)
                    assert rank == 2
                    a = np.empty(tuple(dims[:rank]),dtype=np.float64)
                    dt = hid.in_dll(h,'H5T_NATIVE_DOUBLE_g').value
                    call('H5Dread',ci,[hid,hid,hid,hid,hid,ptr],ds,dt,0,0,0,a.ctypes.data)
                    result[key] = a.T.squeeze()
                finally:
                    call('H5Sclose',ci,[hid],sp)
            finally:
                call('H5Dclose',ci,[hid],ds)
    finally:
        call('H5Fclose',ci,[hid],f)
    return result

def ratios(x,f,g):
    s = np.diff(x,axis=0)
    decrease = -np.sum(g[:-1]*s,axis=1)
    assert np.all(decrease>0)
    A = -np.diff(f)/decrease
    C = np.abs(np.sum(g[1:]*s,axis=1))/decrease
    return dict(steps=len(A),min_armijo=float(min(A)),max_abs_curvature=float(max(C)),
                passes_half=int(np.sum((A>=.25)&(C<=.5))),passes_three_quarters=int(np.sum((A>=.25)&(C<=.75))))

def main(library):
    if not __debug__:
        raise RuntimeError('Assertions are required')
    cfg,cert,geo = [read_json(p) for p in ('setup.json','checks/certificate.json','geometry.json')]
    assert cert['data_sha256']==sha('matched_finite.mat') and cert['status']=='exact_dyadic_checks_passed'
    data = load_binary64(root/'matched_finite.mat',library)
    x, a, sig = data[:,:2], data[:,2:4], data[:,4]
    tree=cKDTree(x)
    d = tree.query(x,k=2)[0][:,1]
    assert np.allclose(sig,cfg['radius_fraction']*d,rtol=1e-13,atol=0)
    o=geometry('tau x delta h increment normalized zeta alpha'.split(),library)
    tau, delta = o['tau'], o['delta']
    assert np.array_equal(x,o['x']) and np.all(np.diff(tau)<0)
    assert np.allclose((o['zeta']-1)[:,None]*x,a,atol=1e-17,rtol=1e-14)
    assert np.allclose(delta[::2],o['h'][::2]-tau[:-1]/3,rtol=1e-14,atol=0)
    assert np.array_equal(delta[1::2],tau[:-1])
    assert np.max(np.abs(o['normalized'][::2,0]-2.25))<1e-13
    assert np.allclose(np.diff(tau**(-1.5)),o['increment'],rtol=0,atol=1e-10)
    # Independently recover each angular change directly from the archived points.
    dt = np.diff(np.unwrap(np.arctan2(x[:,1],x[:,0])))
    de = float(np.max(abs(dt-delta)))
    assert de<1e-12
    constructed = ratios(x,(x*x).sum(axis=1)/2,x+a)
    assert constructed['passes_half']==geo['steps']==geo['passed']
    result = dict(sha256={f:sha(f) for f in ['matched_finite.mat','geometry.mat','dfp.csv','bfgs.csv']},
                  constructed=constructed,max_turn_error=de,min_scale_drop=float(min(-np.diff(tau))),
                  horizon=cfg['cycles'],strictly_decreasing_scale=True)
    for method in ['dfp','bfgs']:
        log = read_json(method+'.json')
        arr = np.loadtxt(root/(method+'.csv'),delimiter=',',skiprows=1)
        p=arr[:,3:5]
        assert np.array_equal(arr[:,0],np.arange(log['iterations']+1))
        assert np.linalg.norm(p[0]-x[0]) < 1e-13
        dist,i=tree.query(p)
        v, b, r = p-x[i], a[i], sig[i]
        z=np.clip((3*dist/r-1)/2,0,1)
        phi=(1-z)**3*(1+3*z+6*z*z)
        deriv=-45*z*z*(1-z)**2
        inner=(b*v).sum(axis=1)
        f=(p*p).sum(axis=1)/2+phi*inner
        g=p+phi[:,None]*b+np.divide(inner*deriv, r*dist, out=np.zeros_like(z),where=dist>0)[:,None]*v
        gn=np.linalg.norm(g,axis=1)
        ef=float(np.max(abs(f-arr[:,1])))
        eg=float(np.max(abs(gn-arr[:,2])))
        assert ef < 1e-12 and eg < 1e-12 and np.all(np.diff(f)<0)
        hit = np.flatnonzero(gn<=log['gradient_tolerance'])
        stop = 'gradient_tolerance' if len(hit) else 'iteration_limit'
        assert (hit[0] if len(hit) else log['max_iterations'])==log['iterations']
        assert stop==log['status'] and abs(gn[-1]-log['final_gradient_norm'])<1e-12
        assert abs(np.min(gn)-log['minimum_gradient_norm']) < 1e-12
        result[method] = dict(points=len(p),max_f_error=ef,max_norm_error=eg,
                         first_hit=int(hit[0]) if len(hit) else None,min_norm_at=int(np.argmin(gn)),
                         stop=stop,strictly_decreasing_values=True,posthoc_wolfe=ratios(p,f,g))
    s=json.dumps(result,indent=2,allow_nan=False)
    (root/'checks/solver_audit.json').write_text(s+'\n')
    print(s)

if __name__=='__main__':
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--hdf5-lib',type=Path)
    parser.add_argument('--data',type=Path,default=root)
    args=parser.parse_args();root=args.data
    main(args.hdf5_lib)
