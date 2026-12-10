#!/usr/bin/env python3
"""Analysis of the self-regulation runs (run_reg.sh).

reg_ana.py prof DIR [NNN]   radial profiles of the leaf dump NNN (default: last) of DIR:
                            n_H, T, K, t_cool, t_ff, t_cool/t_ff, inflow rate (text)
reg_ana.py ts DIR [DIR ...] time series (t9_reg.txt, t9_sink.txt): BH mass, Eddington
                            ratio, L_cool(<r), M_cold(<r), inflow rate -> DIR/reg_ts.png

Profiles: t_cool = (sum of thermal energy) / (sum of cooling rate) per shell (cells
with the RAMSES cooling rate of their last step, t9_crate; cells inside a SUB2 box
excluded), t_ff = (2 r/g)^(1/2), g = g_ext(r) (tapered Hernquist) + G (M_BH + M_gas(<r))/r^2.
The potential (G M, a), the sink mass and the units come from t9.nml and ic_sink.
"""
import sys, os, glob, re, struct
import numpy as np

MSUN, KPC, MYR, MH, KB, G = 1.989e33, 3.0857e21, 3.15576e13, 1.6726e-24, 1.380649e-16, 6.674e-8
MU, XH = 0.6, 0.76


def nml(d):
    s = open(os.path.join(d, 't9.nml')).read()
    gp = [float(x) for x in re.search(r'gravity_params=([^\n]+)', s).group(1).split(',')]
    lu = float(re.search(r'units_length=([^\n]+)', s).group(1))
    du = float(re.search(r'units_density=([^\n]+)', s).group(1))
    tu = float(re.search(r'units_time=([^\n]+)', s).group(1))
    mbh = float(open(os.path.join(d, 'ic_sink')).read().split()[1].split(',')[0])
    r1, r2 = (gp[5], gp[6]) if len(gp) >= 7 else (0.0, 0.0)
    return dict(GM=gp[0], a=gp[1], xc=np.array(gp[2:5]), r1=r1, r2=r2, lu=lu, du=du, tu=tu, mbh=mbh)


def gext(p, r):
    """|g| of the (tapered) Hernquist potential, as sub2_extpot (code units)"""
    g = p['GM'] / (r + p['a']) ** 2
    if p['r2'] > p['r1'] > 0 and r > p['r1']:
        g = p['GM'] / (p['r1'] + p['a']) ** 2 * max(1.0 - (min(r, p['r2']) - p['r1']) / (p['r2'] - p['r1']), 0.0)
    return g


def leaf(d, nnn=None):
    fs = sorted(glob.glob(os.path.join(d, 't9_leaf_*_00001.bin')))
    if not fs:
        sys.exit('no t9_leaf dumps in ' + d)
    if nnn is None:
        nnn = re.search(r't9_leaf_(\d+)_', fs[-1]).group(1)
    cols = []
    t = None
    for fn in sorted(glob.glob(os.path.join(d, 't9_leaf_%s_*.bin' % nnn))):
        b = open(fn, 'rb').read()
        n = struct.unpack('<i', b[:4])[0]
        t, bl, gam, sl, sd, st = struct.unpack('<6d', b[4:52])
        cols.append(np.frombuffer(b[52:52 + 44 * n], np.float32).reshape(n, 11).astype(float))
    return nnn, t, gam, np.concatenate(cols)


def prof(d, nnn=None):
    p = nml(d)
    nnn, t, gam, c = leaf(d, nnn)
    lu, du, tu = p['lu'], p['du'], p['tu']
    mu_ = du * lu ** 3
    x, dx, rho, v, P, cr, cov = c[:, 0:3], c[:, 3], c[:, 4], c[:, 5:8], c[:, 8], c[:, 9], c[:, 10]
    dr = x - p['xc']
    dr -= np.round(dr)
    r = np.sqrt((dr ** 2).sum(1))
    vol = dx ** 3
    vr = (v * dr).sum(1) / np.maximum(r, 1e-30)
    eint = P / (gam - 1.0)
    T = P / rho * (lu / tu) ** 2 * MU * MH / KB
    nH = rho * du * XH / MH
    rmin = max(dx.min(), 1e-4)
    edges = np.logspace(np.log10(rmin), np.log10(0.5), 25)
    mgas = np.array([(rho * vol)[r < e].sum() for e in edges[1:]])
    print('%s  t = %.2f Myr  (leaf dump %s, %d cells)' % (d, t * tu / MYR, nnn, len(r)))
    print('%9s %10s %10s %10s %10s %10s %8s %11s' % ('r[kpc]', 'n_H', 'T[K]', 'K[keVcm2]',
                                                    't_cool[Myr]', 't_ff[Myr]', 'tc/tff', 'Mdot[Ms/yr]'))
    for i in range(len(edges) - 1):
        m = (r >= edges[i]) & (r < edges[i + 1])
        if m.sum() == 0:
            continue
        rc = np.sqrt(edges[i] * edges[i + 1])
        V = vol[m].sum()
        n_ = (nH[m] * vol[m]).sum() / V
        T_ = (T[m] * rho[m] * vol[m]).sum() / (rho[m] * vol[m]).sum()
        ne = n_ * 1.2
        K = KB * T_ / 1.602e-9 / ne ** (2.0 / 3.0)
        mc = m & (cov == 0)
        lc = (cr[mc] * vol[mc]).sum()
        tc = (eint[mc] * vol[mc]).sum() / lc * tu / MYR if lc > 0 else np.inf
        rr = rc
        g = gext(p, rr) + (p['mbh'] * MSUN / mu_ + mgas[i]) / rr ** 2   # code units, G = 1
        tff = np.sqrt(2 * rr / g) * tu / MYR if g > 0 else np.inf
        mdot = -(rho[m] * vr[m] * vol[m]).sum() / (edges[i + 1] - edges[i]) * mu_ / MSUN / (tu / 3.15576e7)
        print('%9.4f %10.3e %10.3e %10.3e %10.3e %10.3e %8.2f %11.3e' % (rc * lu / KPC, n_, T_, K, tc, tff,
                                                                     tc / tff, mdot))


def ts(dirs):
    import matplotlib
    matplotlib.use('Agg')
    import matplotlib.pyplot as plt
    fig, ax = plt.subplots(5, 1, figsize=(8, 13), sharex=True, constrained_layout=True)
    for d in dirs:
        p = nml(d)
        lu, du, tu = p['lu'], p['du'], p['tu']
        mu_ = du * lu ** 3
        lab = os.path.basename(os.path.normpath(d))
        s = np.loadtxt(os.path.join(d, 't9_sink.txt'))
        ts_ = s[:, 0] * tu / MYR
        mb = s[:, 2] * mu_ / MSUN
        ax[0].plot(ts_, mb, label=lab)
        # Eddington ratio from the BH growth over ~1 Myr windows
        if len(ts_) > 2:
            tg = np.linspace(ts_[0], ts_[-1], max(int(ts_[-1] - ts_[0]), 2) + 1)
            mg = np.interp(tg, ts_, mb)
            mdot = np.diff(mg) / np.diff(tg) / 1e6                      # M_sun/yr
            medd = 2.2e-8 * mg[:-1]                                      # eps = 0.1
            ax[1].step(tg[:-1], mdot / medd, where='post', label=lab)
        f = os.path.join(d, 't9_reg.txt')
        if os.path.exists(f):
            rk = [float(x) for x in open(f).readlines()[1].split('=')[1].split()]
            nr = len(rk)
            a = np.loadtxt(f)
            tr = a[:, 0] * tu / MYR
            for k in range(nr):
                ls = ['-', '--', ':', '-.', (0, (1, 3))][k % 5]
                rl = '%s r<%.2g kpc' % (lab, rk[k] * lu / KPC)
                ax[2].plot(tr, a[:, 1 + 2 * nr + k] * mu_ * (lu / tu) ** 2 / tu, ls=ls, label=rl)
                ax[3].plot(tr, a[:, 1 + nr + k] * mu_ / MSUN, ls=ls, label=rl)
                ax[4].plot(tr, a[:, 1 + 3 * nr + k] * mu_ / MSUN / (tu / 3.15576e7), ls=ls, label=rl)
    ax[0].set_ylabel(r'$M_{\rm BH}$ [M$_\odot$]')
    ax[1].set_ylabel(r'$\dot M/\dot M_{\rm Edd}$'); ax[1].set_yscale('log')
    ax[2].set_ylabel(r'$L_{\rm cool}(<r)$ [erg/s]'); ax[2].set_yscale('log')
    ax[3].set_ylabel(r'$M_{\rm cold}(<r)$ [M$_\odot$]'); ax[3].set_yscale('symlog', linthresh=1e3)
    ax[4].set_ylabel(r'$\dot M_{\rm in}(r)$ [M$_\odot$/yr]'); ax[4].set_yscale('symlog', linthresh=1e-4)
    ax[4].set_xlabel('t [Myr]')
    for a_ in ax:
        a_.legend(fontsize=6, ncol=2)
    out = os.path.join(dirs[0], 'reg_ts.png')
    fig.savefig(out, dpi=110)
    print('wrote', out)


if __name__ == '__main__':
    if len(sys.argv) < 3:
        sys.exit(__doc__)
    if sys.argv[1] == 'prof':
        prof(sys.argv[2], sys.argv[3] if len(sys.argv) > 3 else None)
    else:
        ts(sys.argv[2:])
