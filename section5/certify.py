# SPDX-License-Identifier: MIT
"""Exact check of the stored MATLAB interpolant."""
import argparse
from fractions import Fraction as F
import hashlib
import json
from math import comb
from pathlib import Path


import numpy as np


def load_binary64(path, library=None):
    with path.open('rb') as stream:
        if not stream.read(128).startswith(b'MATLAB 7.3 MAT-file'):
            from scipy.io import loadmat
            return loadmat(path, variable_names=['fixedData'])['fixedData']
    if library is None:
        import h5py
        with h5py.File(path, 'r') as handle:
            return np.asarray(handle['fixedData']).T
    return load_hdf5_c(path, library)


def load_hdf5_c(path, library):
    """Optional reader for HDF5 1.10+ with a 64-bit hid_t and native double."""
    import ctypes as ct

    # Some Apple Silicon MATLAB distributions use @rpath for these two dependencies.
    for name in ('libaec.0.dylib', 'libsz.2.dylib'):
        path_lib = library.parent / name
        if path_lib.is_file():
            ct.CDLL(str(path_lib))
    hdf = ct.CDLL(str(library))
    hid, ptr = ct.c_int64, ct.c_void_p

    def call(name, result_type, arg_types, *args):
        func = getattr(hdf, name)
        func.restype, func.argtypes = result_type, arg_types
        value = func(*args)
        if value < 0:
            raise OSError(name)
        return value

    fid = call('H5Fopen', hid, [ct.c_char_p, ct.c_uint, hid], bytes(path), 0, 0)
    try:
        ds = call('H5Dopen2', hid, [hid, ct.c_char_p, hid], fid, b'/fixedData', 0)
        try:
            space = call('H5Dget_space', hid, [hid], ds)
            try:
                dims = np.zeros(32, dtype=np.uint64)
                rank = call('H5Sget_simple_extent_dims', ct.c_int, [hid, ptr, ptr],
                            space, dims.ctypes.data, None)
                if rank != 2 or dims[0] != 5 or dims[1] < 3:
                    raise ValueError('Unexpected dataset dimensions')
                data = np.empty((5, int(dims[1])), dtype=np.float64)
                native = hid.in_dll(hdf, 'H5T_NATIVE_DOUBLE_g').value
                call('H5Dread', ct.c_int, [hid, hid, hid, hid, hid, ptr],
                     ds, native, 0, 0, 0, data.ctypes.data)
            finally:
                call('H5Sclose', ct.c_int, [hid], space)
        finally:
            call('H5Dclose', ct.c_int, [hid], ds)
    finally:
        call('H5Fclose', ct.c_int, [hid], fid)
    return data.T


def verify_cutoff():
    """Certify the uniform perturbation bound (21/2) ||a||/sigma.

    In the support annulus put r=||x-x_k||/sigma and z=(3r-1)/2. Write
    a/||a||=(d,e) in the orthonormal radial and tangent frame. Directly
    differentiating the cutoff times a^T(x-x_k) and factoring ||a||/sigma
    gives the symmetric matrix [[d*A,e*B],[e*B,d*B]], where B=phi'(r)
    and A=2*phi'(r)+r*phi''(r). The two absolute row sums are bounded by
    sqrt(A^2+B^2) and sqrt(2)*|B| by Cauchy--Schwarz. In the constant
    cutoff regions the perturbation vanishes.
    """
    a = [0, -45, -45, 360, -270]  # -45*z*(1-z)*(1+2*z-6*z^2)
    b = [0, 0, -45, 90, -45]       # -45*z^2*(1-z)^2
    q = [sum(poly[i] * poly[s-i] for poly in (a, b)
             for i in range(5) if 0 <= s-i <= 4) for s in range(9)]
    max_coefficients = []
    for panel in range(4):
        # On the panel z=(panel+w)/4, convert A^2+B^2 from powers of w
        # to the Bernstein basis of degree eight. This basis is nonnegative
        # and sums to one on [0,1], so its largest coefficient is an upper bound.
        power = [sum(F(q[n]*comb(n,k)*panel**(n-k), 4**n)
                     for n in range(k,9)) for k in range(9)]
        bernstein = [sum(power[k]*F(comb(i,k),comb(8,k)) for k in range(i+1))
                     for i in range(9)]
        max_coefficients.append(max(bernstein))
    constant = F(21,2)
    assert max(max_coefficients) < constant**2
    assert 2*F(45,16)**2 < constant**2  # z(1-z) <= 1/4
    return constant, max_coefficients


def dyadic_integers(array):
    """Represent every stored value as a single integer times 2**(-scale)."""
    nonzero = np.abs(array[array != 0])
    scale = int(53 - np.frexp(nonzero)[1].min())
    def convert(x):
        n, d = float(x).as_integer_ratio()
        return n << (scale-(d.bit_length()-1))
    return [tuple(map(convert, row)) for row in array], scale



def certify(data, ratio_bound, sha):
    constant, coefficients = verify_cutoff()
    rows, exponent = dyadic_integers(data)
    if min(row[4] for row in rows) <= 0:
        raise ValueError('Nonpositive support radius')
    cell_width = 2 * max(row[4] for row in rows)
    # Centers in cells separated by a full intervening cell are farther
    # apart than twice either radius. For closer cells use exact integers.
    # This also proves that any point in an open support disk has the
    # corresponding center as its unique nearest interpolation site.
    buckets = {}
    candidates = 0
    for k, (x, y, ax, ay, radius) in enumerate(rows):
        if ((ax*ax + ay*ay)*ratio_bound.denominator**2 >
                (ratio_bound.numerator*radius)**2):
            raise ArithmeticError(f'Correction exceeds bound at k={k}')
        u, v = x//cell_width, y//cell_width
        for i in range(u-1,u+2):
            for j in range(v-1,v+2):
                for px, py, pr in buckets.get((i,j), ()):
                    if (x-px)**2+(y-py)**2 <= 4*max(radius, pr)**2:
                        raise ArithmeticError(f'Nearest-site test failed at k={k}')
                    candidates += 1
        buckets.setdefault((u,v),[]).append((x,y,radius))
    perturbation = constant*ratio_bound
    if not 0 < perturbation < 1:
        raise ArithmeticError('The Hessian bound does not prove strong convexity')
    ratios = np.hypot(data[:,2],data[:,3])/data[:,4]
    return dict(status='exact_dyadic_checks_passed', data_sha256=sha,
                number_of_sites=len(rows), common_dyadic_denominator_exponent=exponent,
                separation='Every pair of centers is farther apart than twice either radius.',
                candidate_pairs=candidates, radial_polynomial_panel_bounds=list(map(str,coefficients)),
                cutoff_hessian_constant=str(constant),
                estimated_max_correction_ratio=float(ratios.max()), estimated_argmax_k=int(ratios.argmax()),
                max_correction_ratio_upper=str(ratio_bound), perturbation_upper=str(perturbation),
                hessian_interval_exact=list(map(str,(1-perturbation,1+perturbation))),
                hessian_interval=list(map(float,(1-perturbation,1+perturbation))))


def write(path, value):
    text = json.dumps(value, indent=2, allow_nan=False)
    path.write_text(text + '\n')
    print(text, flush=True)


def main(args):
    if not __debug__:
        raise RuntimeError('Run without -O to retain checks')
    path = args.data / 'matched_finite.mat'
    setup = json.loads((args.data/'setup.json').read_text())
    sha = hashlib.sha256(path.read_bytes()).hexdigest()
    table = load_binary64(path, args.hdf5_lib)
    if (table.shape != (2*int(setup['cycles'])+1, 5) or table.dtype.kind != 'f' or
            table.dtype.itemsize != 8 or not np.isfinite(table).all()):
        raise ValueError('Unexpected input data')
    if not np.array_equal(table[0,:2], np.ravel(setup['x0'])):
        raise ValueError('Initial point does not match the first site')
    if np.any(table[::2,2:4] != 0):
        raise ValueError('Even corrections should vanish')
    out = args.data/'checks'
    out.mkdir(exist_ok=True)
    cert = certify(table, args.ratio_bound, sha)
    write(out/'certificate.json', cert)


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('data', nargs='?', type=Path, default=Path('results/section5'))
    parser.add_argument('--hdf5-lib', type=Path, help='Optional HDF5 shared library')
    parser.add_argument('--ratio-bound', type=F, default=F(7813,100000),
                        help='Rational or decimal ceiling for max(||a_k||/sigma_k)')
    main(parser.parse_args())
