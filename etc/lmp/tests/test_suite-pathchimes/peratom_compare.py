#!/usr/bin/env python3
"""Compare a default and a pathchimes single point that also wrote per-atom energies and per-atom virials
(LAMMPS log and dump from in.peratom); exit status 1 if they differ by more than floating-point roundoff.
Per-atom quantities are compared as the largest difference divided by the root-mean-square value."""
import sys
import numpy as np

TOL = 1e-10   # relative

def thermo(log):
    lines = open(log).read().splitlines()
    i = [k for k, s in enumerate(lines) if s.split()[:2] == ['Step', 'Atoms']][0]
    return np.array([float(x) for x in lines[i + 1].split()])

def columns(dump):
    lines = open(dump).read().splitlines()
    i = [k for k, s in enumerate(lines) if s.startswith('ITEM: ATOMS')][0]
    return np.array([[float(x) for x in s.split()[2:]] for s in lines[i + 1:]])   # fx fy fz e s1..s6

def rel(x, y):
    return np.max(np.abs(x - y)) / np.sqrt(np.mean(x**2))

name, log0, log1, dump0, dump1 = sys.argv[1:6]
a, b = thermo(log0), thermo(log1)
A, B = columns(dump0), columns(dump1)
dE = abs(a[2] - b[2]) / abs(a[2])
dF = rel(A[:, :3], B[:, :3])
de = rel(A[:, 3], B[:, 3])
ds = rel(A[:, 4:], B[:, 4:])
ok = dE < TOL and dF < TOL and de < TOL and ds < TOL
print(f"{'PASS' if ok else 'FAIL'}  {name:34s} energy {dE:.1e}  forces {dF:.1e}  per-atom energy {de:.1e}  per-atom virial {ds:.1e}")
sys.exit(0 if ok else 1)
