"""Python 3 port of GlobPlot 2.3 (GlobPipe.py) disorder / globular-domain calling.

Original: Rune Linding, EMBL, 2003 (Academic Free License); Python 2 code as updated in
https://github.com/mkuhn/globplot. Reference: Linding R, Russell RB, Neduva V, Gibson TJ (2003)
Nucleic Acids Res 31:3701-3708. https://doi.org/10.1093/nar/gkg519

What is ported unchanged: the Russell/Linding propensity scale, the cumulative sum, the
replacement of the first and last `smooth_frame` derivative values, and the slice calling and
joining rules (getSlices). Disordered ("DIS", the "weak linkage" segments) are runs of positive
slope; globular domains ("DOM") are runs of negative slope.

What is substituted: the original calls the external Numerical Recipes `sav_gol` binary with
`-n frame,frame` (symmetric window of 2*frame+1 points). Here scipy.signal.savgol_filter is used
with the same window; the polynomial order is not recorded in GlobPipe.py, so it is a parameter
(default 2) and a sensitivity check with order 4 is reported in the QC output.
"""
from __future__ import annotations

from scipy.signal import savgol_filter

# Russell/Linding propensity scale, copied from GlobPipe.py
RL = {'N': 0.229885057471264, 'P': 0.552316012226663, 'Q': -0.187676577424997, 'A': -0.261538461538462,
      'R': -0.176592654077609, 'S': 0.142883029808825, 'C': -0.0151515151515152, 'T': 0.00887797506611258,
      'D': 0.227629796839729, 'E': -0.204684629516228, 'V': -0.386174834235195, 'F': -0.225572305974316,
      'W': -0.243375458622095, 'G': 0.433225711769886, 'H': -0.00121743364986608, 'Y': -0.20750516775322,
      'I': -0.422234699606962, 'K': -0.100092289621613, 'L': -0.337933495925287, 'M': -0.225903614457831}

# Web-server settings given in GlobPipe.py: SmoothFrame 10, DOMjoin 15, DOMpeak 74, DISjoin 4, DISpeak 5
WEBSERVER = dict(smooth_frame=10, dom_join=15, dom_peak=74, dis_join=4, dis_peak=5)


def cumulative(seq: str) -> list[float]:
    out, s = [], 0.0
    for aa in seq:
        s += RL.get(aa, 0.0)
        out.append(s)
    return out


def get_slices(dydx, dom_join, dom_peak, dis_join, dis_peak):
    """Faithful port of getSlices() from GlobPipe.py (0-based inclusive slices)."""
    dom, dis = [], []
    in_dom = in_dis = False
    b_dom = e_dom = b_dis = e_dis = 0
    for i, d in enumerate(dydx):
        if in_dom and d > 0:
            dom.append([b_dom, e_dom]); in_dom = False
        elif in_dis and d < 0:
            dis.append([b_dis, e_dis]); in_dis = False
        elif in_dom:
            e_dom += 1
        elif in_dis:
            e_dis += 1
        if d > 0 and not in_dis:
            b_dis = e_dis = i; in_dis = True
        elif d < 0 and not in_dom:
            b_dom = e_dom = i; in_dom = True
    if in_dom:
        dom.append([b_dom, e_dom])
    if in_dis:
        dis.append([b_dis, e_dis])

    def merge(sl, join, peak):
        k = 0
        while k < len(sl):
            if k + 1 < len(sl) and sl[k + 1][0] - sl[k][1] < join:
                sl[k] = [sl[k][0], sl[k + 1][1]]
                del sl[k + 1]
            elif sl[k][1] - sl[k][0] + 1 < peak:
                del sl[k]
            else:
                k += 1
        return sl
    return merge(dom, dom_join, dom_peak), merge(dis, dis_join, dis_peak)


def globplot(seq: str, smooth_frame=10, dom_join=15, dom_peak=74, dis_join=4, dis_peak=5, polyorder=2):
    """Return (dydx, dom_slices, dis_slices, dis_mask, dom_mask); masks are per-residue booleans."""
    seq = seq.upper()
    s = cumulative(seq)
    win = 2 * smooth_frame + 1
    if len(s) < win:
        raise ValueError("sequence shorter than the smoothing window")
    dydx = list(savgol_filter(s, win, polyorder, deriv=1, mode="interp"))
    head, tail = s[:smooth_frame], s[len(s) - smooth_frame:]
    new_head, new_tail = [], []
    for i in range(len(head)):  # same edge rule as GlobPipe.py (including its index quirks)
        try:
            dh = (head[i + 1] - head[i]) / 2
        except IndexError:
            dh = (head[i] - head[i - 1]) / 2
        try:
            dt = (tail[i + 1] - tail[i]) / 2
        except IndexError:
            dt = (tail[i] - tail[i - 1]) / 2
        new_head.append(dh); new_tail.append(dt)
    dydx[:smooth_frame] = new_head
    dydx[len(dydx) - smooth_frame:] = new_tail
    dom, dis = get_slices(dydx, dom_join, dom_peak, dis_join, dis_peak)
    dis_mask = [False] * len(seq)
    dom_mask = [False] * len(seq)
    for a, b in dis:
        for i in range(a, b + 1):
            dis_mask[i] = True
    for a, b in dom:
        for i in range(a, b + 1):
            dom_mask[i] = True
    return dydx, dom, dis, dis_mask, dom_mask
