#!/usr/bin/env python3
"""Reader of the SUB2 grid snapshots (sub2_foutput; core routine sub2_snapshot).

Files: <run>/sub2_snap/snap_<nstep_coarse, 7 digits>.out<rank, 5 digits>, one per rank,
and <run>/sub2_snap/index.txt (nstep_coarse, t, aexp, number of grids).

    import sub2_snap as S
    steps = S.steps(run)                 # coarse steps with a snapshot
    snap = S.read(run, steps[-1])        # all ranks of that step
    snap['t'], snap['L'], snap['dx']
    g = snap['grids'][sink_id]           # one grid
    g['rho'][i, j, k], g['v'][d, i, j, k], g['P'], g['phi']
    g['x_sink'], g['v_sink'], g['m_sink'], g['acc_m'], g['fb_e'], ...

Cell (i, j, k) has its centre at x_sink + ((i, j, k) + 0.5) dx - L/2 (code units).
Velocities are in the lab frame. Command line: sub2_snap.py RUN [STEP] prints a summary.
"""
import os, sys, glob, struct
import numpy as np

_SCAL = ['x_sink', 'x_sink', 'x_sink', 'v_sink', 'v_sink', 'v_sink', 'm_sink', 'v_frame', 'v_frame', 'v_frame',
         'acc_m', 'acc_mdotstep', 'fb_x', 'fb_e', 'fb_ewait', 'fb_esave', 'fb_ejet', 'fb_mjet', 'cool_e']


def steps(run):
    fs = glob.glob(os.path.join(run, 'sub2_snap', 'snap_*.out*'))
    return sorted({int(os.path.basename(f)[5:12]) for f in fs})


def read_file(fn):
    b = open(fn, 'rb').read()
    ver, ng, nn, ndim, step, rank = struct.unpack('<6i', b[:24])
    if ver != 1:
        raise ValueError('%s: version %d' % (fn, ver))
    t, aexp, L, dx = struct.unpack('<4d', b[24:56])
    shape = (nn, nn if ndim >= 2 else 1, nn if ndim >= 3 else 1)
    n3 = shape[0] * shape[1] * shape[2]
    out = dict(step=step, rank=rank, t=t, aexp=aexp, L=L, dx=dx, N=nn, ndim=ndim, grids={})
    p = 56
    for _ in range(ng):
        sid = struct.unpack('<i', b[p:p + 4])[0]; p += 4
        s = np.frombuffer(b[p:p + 8 * 19], '<f8'); p += 8 * 19
        f = np.frombuffer(b[p:p + 4 * 6 * n3], '<f4').reshape(6, shape[2], shape[1], shape[0]); p += 4 * 6 * n3
        f = f.transpose(0, 3, 2, 1)                       # -> var, i, j, k (x fastest in the file)
        g = dict(x_sink=s[0:3].copy(), v_sink=s[3:6].copy(), m_sink=s[6], v_frame=s[7:10].copy())
        for k, name in enumerate(_SCAL[10:]):
            g[name] = s[10 + k]
        g.update(rho=f[0], v=f[1:4], P=f[4], phi=f[5])
        out['grids'][sid] = g
    return out


def read(run, step):
    """All rank files of one coarse step, grids merged by sink id."""
    fs = sorted(glob.glob(os.path.join(run, 'sub2_snap', 'snap_%07d.out*' % step)))
    if not fs:
        raise FileNotFoundError('no snapshot of step %d in %s' % (step, run))
    snap = None
    for fn in fs:
        d = read_file(fn)
        if snap is None:
            snap = d
        else:
            snap['grids'].update(d['grids'])
    return snap


if __name__ == '__main__':
    run = sys.argv[1]
    st = steps(run)
    step = int(sys.argv[2]) if len(sys.argv) > 2 else st[-1]
    s = read(run, step)
    print('step %d  t = %.6g  aexp = %.4g  L = %.4g  dx = %.4g  N = %d  grids = %d' %
          (step, s['t'], s['aexp'], s['L'], s['dx'], s['N'], len(s['grids'])))
    for sid, g in s['grids'].items():
        m = g['rho'].sum() * s['dx'] ** s['ndim']
        print('  sink %d: M_sink %.6g  M_grid %.6g  rho [%.3g, %.3g]  acc_m %.4g  fb_e %.4g' %
              (sid, g['m_sink'], m, g['rho'].min(), g['rho'].max(), g['acc_m'], g['fb_e']))
