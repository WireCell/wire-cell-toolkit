#!/usr/bin/env python3
"""pr_ml doc 87 realdata O282 test 2 (O293): steiner_truth.steiner_to_raw (--steiner-raw) on synthetic trees.

A tree whose clusters carry a nonzero T0Correction (x_t0cor = x_raw - dir v (t0 + offset), one constant per cluster and face) must
give, after steiner_to_raw, the Steiner coordinates of the same tree with no correction (x_t0cor = x_raw) -- the only input
label_cluster reads from the Steiner cloud's x, so the labels are those of the uncorrected tree.  Also: a zero shift is the
identity (the knob changes nothing on today's MC trees); a non-constant shift on a face and a Steiner point on a face without 3d
points of its cluster are refused.  Prints one line per check; exit 1 on any FAIL.
"""
import os, sys
import numpy as np
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "python"))
from steiner_truth import steiner_to_raw, per_node   # noqa: E402

A, B = 7, 31                     # two faces' wpids (PD-HD a0f0, a1f1)


def tree(shift_a, shift_b, sp_wpid=(A, A, B, B), jitter=0.0):
    """nodes: 0 root, 1 cluster, 2 blob on face A, 3 blob on face B, 4 cluster, 5 blob on face A"""
    xa = np.array([10.0, 11.0, 12.0]); xb = np.array([-20.0, -21.0]); xc = np.array([5.0, 6.0])
    d3 = dict(x=np.r_[xa, xb, xc], y=np.zeros(7), z=np.arange(7.0), wpid=np.array([A, A, A, B, B, A, A]),
              x_t0cor=np.r_[xa - shift_a, xb - shift_b, xc - 2.5])
    d3["x_t0cor"][0] += jitter
    raw_sp = np.array([10.5, 11.5, -20.5, -21.5]); wp = np.array(sp_wpid)
    sh = np.where(wp == A, shift_a, shift_b)
    sp = dict(x_t0cor=raw_sp - sh, y=np.zeros(4), z=np.arange(4.0), wpid=wp, flag_steiner_terminal=np.array([1, 0, 0, 1]))
    sp4 = dict(x_t0cor=np.array([5.5]) - 2.5, y=np.zeros(1), z=np.zeros(1), wpid=np.array([A]), flag_steiner_terminal=np.array([1]))
    t = dict(parentage=np.array([0, 0, 1, 1, 0, 4]), cluster_of=np.array([0, 1, 1, 1, 4, 4]),
             sizes={"3d": np.array([0, 0, 3, 2, 0, 2]), "steiner_pc": np.array([0, 4, 0, 0, 1, 0])},
             arrays={"3d": d3, "steiner_pc": {k: np.r_[sp[k], sp4[k]] for k in sp}})
    return t, raw_sp


def main():
    ok = []
    t, raw = tree(393.3, -393.3); out = steiner_to_raw(t, per_node(t, "steiner_pc"))
    ok.append(("a per-face shift (+393.3 / -393.3 mm) is undone: Steiner x = the uncorrected tree's", np.allclose(out[1]["x_t0cor"], raw) and np.allclose(out[4]["x_t0cor"], [5.5])))
    t0, _ = tree(393.3, -393.3); u = per_node(t0, "steiner_pc")
    ok.append(("the other keys are untouched", all(np.array_equal(out[1][k], u[1][k]) for k in ("y", "z", "wpid", "flag_steiner_terminal"))))
    tz2, _ = tree(0.0, 0.0)                        # cluster 4 carries its own 2.5 mm shift: zero it too
    tz2["arrays"]["3d"]["x_t0cor"][5:] = tz2["arrays"]["3d"]["x"][5:]; tz2["arrays"]["steiner_pc"]["x_t0cor"][4] = 5.5
    outz2 = steiner_to_raw(tz2, per_node(tz2, "steiner_pc"))
    ok.append(("a zero shift is the identity (today's MC trees)", np.array_equal(outz2[1]["x_t0cor"], per_node(tz2, "steiner_pc")[1]["x_t0cor"]) and np.array_equal(outz2[4]["x_t0cor"], [5.5])))
    def refused(t):
        try:
            steiner_to_raw(t, per_node(t, "steiner_pc")); return False
        except SystemExit:
            return True
    ok.append(("refused: a non-constant shift on a face", refused(tree(393.3, -393.3, jitter=0.01)[0])))
    tb, _ = tree(393.3, -393.3); tb["arrays"]["steiner_pc"]["wpid"][0] = 63
    ok.append(("refused: a Steiner point on a face with no 3d points of its cluster", refused(tb)))
    for s, v in ok:
        print(f"steiner_raw: {s} -> {'ok' if v else 'FAIL'}")
    return 0 if all(v for _, v in ok) else 1


if __name__ == "__main__":
    sys.exit(main())
