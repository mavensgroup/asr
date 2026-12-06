#!/usr/bin/env python3
"""Compare two node files of route ed3 node by node: ASR_NODE_DUMP files of a chain run and an ed_terminator = 'exact' run,
or an exact run and the ASR_CRYSTAL_DUMP file of the infinite crystal (first evaluation, same E_F).

usage: compare_nodes.py test.dat reference.dat [nworst]

Per channel (spin, component, l) it prints the change of the contour moments that enter the charges:
  qc = -w_orb Im sum_j w_j (b0 + 2 o b1 + p b2) / pi,  m1 = -w_orb Im sum_j w_j (b1 + o b2) / pi,  m2 = -w_orb Im sum_j w_j b2 / pi,
summed over the start orbitals of the channel (test minus reference), and the DOS probe change.  Then the nworst nodes by
|test - reference| / |reference| of q0 = b0 + 2 o b1 + o^2 b2, with the causality of the block -Im (q0, q1; q1, q2) in each file.
"""
import re
import sys
from collections import defaultdict
from math import pi, sqrt


def read(fn):
    rows, ef, nq = {}, None, None
    with open(fn) as f:
        for line in f:
            if line.startswith('#'):
                p = line.split()
                ef, nq = float(p[3]), int(p[4])          # '# E_F, nodes <E_F> <nq> ...'
                continue
            p = line.split()
            gg, pp, o, l, j = map(int, p[:5])
            v = [float(re.sub(r'(\d)([+-]\d{3})$', r'\1E\2', x)) for x in p[5:]]   # Fortran drops the E of 3-digit exponents
            z, w = complex(v[0], v[1]), complex(v[2], v[3])
            worb, oa, pg, enu = v[4:8]
            b = [complex(v[8 + 2 * k], v[9 + 2 * k]) for k in range(4)]
            rows[(gg, pp, o, j)] = dict(l=l, z=z, w=w, worb=worb, o=oa, p=pg, enu=enu, b=b)
    return ef, nq, rows


def causal(r):
    b, o = r['b'], r['o']
    if r['z'].imag <= 0:
        return True
    q0 = b[0] + 2 * o * b[1] + o * o * b[2]
    a, c, bb = -q0.imag, -b[2].imag, -(b[1] + o * b[2]).imag
    return a > 0 and c > 0 and bb * bb <= a * c


def main():
    ft, fr = sys.argv[1], sys.argv[2]
    nworst = int(sys.argv[3]) if len(sys.argv) > 3 else 12
    eft, nqt, t = read(ft)
    efr, nqr, r = read(fr)
    if nqt != nqr or set(t) != set(r):
        sys.exit('the two dumps have different nodes')
    print(f'E_F test {eft:.8f}  reference {efr:.8f}  ({nqt} contour nodes + DOS probe)')
    if abs(eft - efr) > 1e-9:
        print('note: different E_F, so the contours differ; compare dumps of one fixed E_F for node values')
    acc = defaultdict(lambda: [0.0, 0.0, 0.0, 0.0])
    worst = []
    for key, x in r.items():
        y = t[key]
        gg, pp, o, j = key
        ch = (gg, pp, x['l'])
        db = [y['b'][k] - x['b'][k] for k in range(3)]
        if j <= nqr:
            w, wo, oa, pg = x['w'], x['worb'], x['o'], x['p']
            acc[ch][0] += -wo * (w * (db[0] + 2 * oa * db[1] + pg * db[2])).imag / pi
            acc[ch][1] += -wo * (w * (db[1] + oa * db[2])).imag / pi
            acc[ch][2] += -wo * (w * db[2]).imag / pi
            q0r = x['b'][0] + 2 * x['o'] * x['b'][1] + x['o'] ** 2 * x['b'][2]
            q0t = y['b'][0] + 2 * y['o'] * y['b'][1] + y['o'] ** 2 * y['b'][2]
            worst.append((abs(q0t - q0r) / max(abs(q0r), 1e-300), key, x['z'], q0t, q0r, causal(y), causal(x)))
        else:
            acc[ch][3] += -x['worb'] * (db[0] + 2 * x['o'] * db[1] + x['p'] * db[2]).imag / pi
    print('\nchannel (spin comp l):  d qc   d m1   d m2  (electrons, test - reference);  d DOS(E_F) (states/Ry)')
    tot = 0.0
    for ch in sorted(acc):
        a = acc[ch]
        tot += a[0]
        print(f'  {ch[0]} {ch[1]:2d} {ch[2]}   {a[0]: .3e}  {a[1]: .3e}  {a[2]: .3e}   {a[3]: .3e}')
    print(f'  sum of d qc over channels (per component, not weighted by the concentrations): {tot: .3e}')
    nct = sum(1 for k, y in t.items() if k[3] <= nqt and not causal(y))
    ncr = sum(1 for k, x in r.items() if k[3] <= nqr and not causal(x))
    print(f'\nnon-causal node blocks: test {nct}, reference {ncr}')
    worst.sort(key=lambda s: -s[0])
    print(f'\n{nworst} largest relative changes of q0 (spin comp orb node, z, q0 test, q0 reference, causal test/ref)')
    for e, key, z, qt_, qr_, ct, cr in worst[:nworst]:
        print(f'  {e:9.2e}  {key[0]} {key[1]:2d} {key[2]} {key[3]:3d}  z=({z.real: .4f},{z.imag:.4f})  '
              f'{qt_.real: .5e}{qt_.imag:+.5e}i  {qr_.real: .5e}{qr_.imag:+.5e}i  {ct}/{cr}')


if __name__ == '__main__':
    main()
