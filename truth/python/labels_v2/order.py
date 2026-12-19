"""labels_v2.order -- one time order of an event's deposits (labels_v2 --step-order, default off; pr_ml doc 109, Xin 2026-12-19).

The depo file stores the G4 time as float32 (aux/src/DepoTools.cxx): at ms times one step is 0.06-0.25 ns, 19-75 mm of flight, so the
deposits of a cosmic or out-of-time particle share one stored time over centimetres and "the first in time" is the first in FILE order.
The order itself is not lost: a deposit's id is its index in LArSoft's step list (id_is_track false), which runs along each particle, and
truth_pf keeps every particle's start time as float64.

step_key gives every deposit one unique key; sorting by it is sorting by
  1. the stored time,
  2. within one stored time, the rebuilt time = the particle's G4 start time + (the way from its G4 start to its first deposit + the path
     along its deposits in step order) / c,
  3. the step number.
So within one particle the order is the step order exactly; the rebuilt time only decides between particles, and only inside one stored time.
A particle without a truth_pf row of its own (a daughter folded into its mother) starts from the G4 start of the row its id is folded into: for
a photon's conversion pair that is the photon's straight flight to the conversion.  With neither row: from its first deposit's stored time.
Both are counted.  The key is a float64 rank, so every np.argsort / np.argmin / lexsort on times works on it unchanged, and
steiner_truth.tie_order, which acts on equal times only, has nothing left to do."""
import numpy as np

C_LIGHT = 299.792458     # mm / ns


def step_key(ev, T):
    """T = objects.Truth -> (key (n,) float64, all different; log: tied = deposits that share the stored time with the step before them in
    their particle, folded / norow = deposits of particles placed by the two fallbacks, back = steps at which the stored time goes back)"""
    n = ev.n
    if not n:
        return np.zeros(0), dict(step_tied=0, step_folded=0, step_norow=0, step_back=0)
    ids = np.asarray(ev.I[:, 0], np.int64); o = np.lexsort((ids, ev.otid)); g = ev.otid[o]
    new = np.r_[True, g[1:] != g[:-1]]; first = np.flatnonzero(new); grp = np.cumsum(new) - 1
    P = ev.P3[o]; t = ev.T0[o]
    d = np.r_[0.0, np.linalg.norm(P[1:] - P[:-1], axis=1)]; d[new | ~np.isfinite(d)] = 0.0
    path = np.cumsum(d); path = path - path[first][grp]
    own = np.array([T.row.get(int(k), -1) for k in g[first].tolist()], np.int64)
    fold = np.array([T.row.get(int(k), -1) for k in ev.tid[o[first]].tolist()], np.int64)
    r = np.where(own >= 0, own, fold); r0 = np.maximum(r, 0)
    if len(T.t_start):
        way = np.linalg.norm(P[first] - T.S0[r0], axis=1); way[~np.isfinite(way)] = 0.0
        t1 = np.where(r >= 0, T.t_start[r0] + way / C_LIGHT, t[first])
    else:
        t1 = t[first]
    tex = np.empty(n); tex[o] = t1[grp] + path / C_LIGHT
    key = np.empty(n); key[np.lexsort((ids, tex, ev.T0))] = np.arange(n, dtype=np.float64)
    cnt = np.diff(np.r_[first, n]); same = ~new[1:]
    return key, dict(step_tied=int((same & (t[1:] == t[:-1])).sum()), step_folded=int(cnt[(own < 0) & (fold >= 0)].sum()), step_norow=int(cnt[r < 0].sum()),
                     step_back=int((same & (t[1:] < t[:-1])).sum()))
