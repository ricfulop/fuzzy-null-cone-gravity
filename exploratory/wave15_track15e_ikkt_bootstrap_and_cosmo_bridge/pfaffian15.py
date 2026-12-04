"""Exact finite-field full-phase witnesses on Euclidean SU(3) and SU(4)."""

import argparse
from pathlib import Path

import numpy as np
from sympy import nextprime

from common import GATE56, HERE, dump, load_sources, repo

P = 65537
SQRT_MINUS_ONE = 256


def integer_basis(n):
    rows = []
    for i in range(n):
        for j in range(i+1,n):
            a = np.zeros((n,n),complex)
            a[i,j] = a[j,i] = 1
            rows.append(a)
            a = np.zeros((n,n),complex)
            a[i,j],a[j,i] = -1j,1j
            rows.append(a)
    for k in range(1,n):
        a = np.zeros((n,n),complex)
        a[np.arange(k),np.arange(k)] = 1
        a[k,k] = -k
        rows.append(a)
    return np.asarray(rows)


def fermion_integer(gamma,basis,x):
    source = x@basis.reshape(len(basis),-1)
    source = source.reshape(-1,*basis.shape[-2:])
    comm = source[:,None]@basis[None]-basis[None]@source[:,None]
    # Congruence transforms the two colour indices from the orthonormal basis.
    form = -1j*np.einsum("aij,mbji->mab",basis,comm)
    return np.einsum("mij,mab->iajb",gamma,form).reshape(16*len(basis),-1)


def pf_mod(matrix,p=P):
    a = np.asarray(matrix,dtype=np.int64).copy()%p
    if np.any((a+a.T)%p):
        raise ValueError("Pfaffian expects a skew matrix")
    result = 1
    for k in range(0,len(a),2):
        positions = np.flatnonzero(a[k,k+1:])
        if not len(positions):
            return 0
        j = k+1+positions[0]
        if j!=k+1:
            a[[j,k+1],:] = a[[k+1,j],:]
            a[:,[j,k+1]] = a[:,[k+1,j]]
            result = -result
        pivot = int(a[k,k+1])
        result = (result*pivot)%p
        u,v = a[k,k+2:],a[k+1,k+2:]
        update = (((np.outer(v,u)-np.outer(u,v))%p)*pow(pivot,-1,p))%p
        a[k+2:,k+2:] = (a[k+2:,k+2:]+update)%p
    return result


def witness(gamma,n):
    basis = integer_basis(n)
    rank = len(basis)
    rng = np.random.default_rng(350+n)
    matrices = [rng.integers(-2,3,(10,rank)) for _ in range(2)]
    values = []
    for x in matrices:
        m = fermion_integer(gamma,basis,x)
        re,im = m.real.astype(np.int64),m.imag.astype(np.int64)
        if not (np.array_equal(re,m.real) and np.array_equal(im,m.imag)):
            raise ArithmeticError("Expected Gaussian-integer fermion matrix")
        values.append([pf_mod(re+SQRT_MINUS_ONE*im),pf_mod(re-SQRT_MINUS_ONE*im)])
    (a,b),(c,d) = values
    cross_difference = (a*d-b*c)%P
    return {"N":n,"modulus":P,"i_images":[SQRT_MINUS_ONE,P-SQRT_MINUS_ONE],
            "integer_coordinates":[x.tolist() for x in matrices],
            "pfaffian_values_mod":[[int(v) for v in row] for row in values],
            "relative_phase_cross_difference_mod":int(cross_difference),
            "phase_is_nonconstant":cross_difference!=0}


def integral_pfaffian(matrix):
    """Recover the unique signed integer selected by the Hadamard bound."""
    if len(matrix)%4:
        raise ValueError("The exact power bound requires size divisible by four")
    norm_sq = max(sum(int(q)**2 for q in row) for row in matrix)
    bound = norm_sq**(len(matrix)//4)
    residue, modulus, primes = 0, 1, []
    prime = 10**8
    while modulus<=2*bound:
        prime = int(nextprime(prime))
        value = pf_mod(matrix,prime)
        residue += modulus*((value-residue)*pow(modulus,-1,prime)%prime)
        modulus *= prime
        primes.append(prime)
    if residue>modulus//2:
        residue -= modulus
    if abs(residue)>bound:
        raise ArithmeticError("CRT residue violates the Hadamard bound")
    return {"pfaffian":str(residue),"absolute_bound":str(bound),
            "modulus_product":str(modulus),"primes":primes}


def signed_witnesses(gamma):
    rows = []
    for seed in (0,1):
        x = np.random.default_rng(seed).integers(-2,3,(10,8))
        x[[0,9]] = 0
        matrix = fermion_integer(gamma,integer_basis(3),x)
        if np.any(matrix.imag):
            raise ArithmeticError("Real witness contains nonreal entries")
        result = integral_pfaffian(matrix.real.astype(np.int64))
        rows.append(dict(result,integer_coordinates=x.tolist()))
    if not int(rows[0]["pfaffian"])>0>int(rows[1]["pfaffian"]):
        raise ArithmeticError("The two witnesses must have opposing signs")
    return rows


def run(root,out):
    with load_sources(root,{GATE56:["algebra.py"]},["algebra"]) as (algebra,):
        gamma = np.asarray(algebra.build_clifford_algebra(10)["sigmas_weyl"])
        result = {"theorem":"A nonzero residue for Pf(A) conjugate(Pf(B)) minus its conjugate proves a nonconstant phase.",
                  "witnesses":[witness(gamma,n) for n in (2,3,4)],
                  "euclidean_su3_signed_exact":signed_witnesses(gamma)}
        dump(out/"pfaffian_certificate.json",result)
    return result


if __name__=="__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--root",type=Path,default=None)
    parser.add_argument("--out",type=Path,default=HERE)
    args = parser.parse_args()
    run(args.root or repo(),args.out)
