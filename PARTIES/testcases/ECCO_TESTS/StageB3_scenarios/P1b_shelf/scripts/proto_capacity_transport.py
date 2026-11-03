#!/usr/bin/env python3
"""Offline 2-D prototype: scalar transport past a moving body on a fixed MAC grid.

  python scripts/proto_capacity_transport.py --out <file.json> [--res 16 24 32 48]

Purpose (October 27, 2026): choose an interior treatment for the resolved grain
before touching the solver.  The solver's sealed support (capacity 1 inside
r <= R, central fluxes, diffusion sealed on support faces) captures tracer
through the staircase "conveyor" and converges slowly (dev5, repair32).

Model.  A disk of radius R = 0.5 accelerates downward from rest
(U = U_max (1 - exp(-t/tau))) out of a tracer layer that decays below y_int,
in a box periodic in x with walls in y.  The velocity comes from a stream
function psi = U (x - X) g(r): rigid translation inside the disk, no slip at
r = R, decay over L outside.  MAC velocities are differences of corner psi, so
the discrete divergence is zero to round-off.  Fluxes use the solver's
central face average; time stepping is SSP-RK3; diffusion is explicit.

Schemes:
  S0  current: capacity 1, support = cell centre at r <= R, diffusion sealed on
      faces touching the support, support starts empty;
  S1  capacity form: content q = theta c, fluxes A u c_f and A kappa grad c,
      theta = smooth fluid fraction 0.5 (1 + tanh((r - R)/w)) (floored),
      A = theta at face centres, c = q / theta;
  S2  as S1 but advective form, consistent for a uniform field:
      d(q)/dt = -div(A u c_f) + c div(A u);
  S3  as S1 with exact cut-cell area/aperture fractions (sub-sampled);
  S5p/S5q  smooth indicator (tanh, width 1.5 cells, centred at R) with the
      open-face flux; point values (p) or Gauss cell/face averages (q); no merging;
  S5s S5q with diffusion sealed on faces touching the support (r <= R), as now;
  S5o smooth indicator centred at R + 2w (zero capacity inside the body, the
      transition in the fluid just outside), Gauss averages, open-face flux;
  S6  S4 with Wray RK3 and the blocking correction applied per stage as the exact
      swept volume (exact GCL in time; run_s6);
  S4  exact cut cells with the open-face flux F = u_f - (1 - A) U.n (exact GCL
      for any divergence-free MAC velocity) plus cell merging: after each stage
      every cut cell with theta < 0.5 shares c with its most-fluid neighbour.
S2 and S3 are unstable (small cut cells: effective CFL A/theta >> 1) and are
kept only to document that.
Each scheme also runs once with no body (background) and once with c = 1
everywhere (consistency test).
"""
import argparse
import json
from pathlib import Path

import numpy as np

R, LX, LY = 0.5, 6.0, 13.0
X0, Y0, Y_INT = 3.0, 10.15, 11.0
U_MAX, TAU, L_FLOW = 1.8, 0.3, 0.5
PE, DELTA_C = 56.8, 0.5
T_END, CFL = 3.0, 0.25
THETA_MIN = 1e-6


def body_y(t):
    return Y0 - U_MAX * (t - TAU * (1 - np.exp(-t / TAU)))


def body_u(t):
    return U_MAX * (1 - np.exp(-t / TAU))


class Grid:
    def __init__(self, n):
        self.n, self.dx = n, 1.0 / n
        self.nx, self.ny = int(round(LX * n)), int(round(LY * n))
        dx = self.dx
        self.xc = (np.arange(self.nx) + .5) * dx; self.yc = (np.arange(self.ny) + .5) * dx
        self.xn = np.arange(self.nx + 1) * dx; self.yn = np.arange(self.ny + 1) * dx
        self.Xc, self.Yc = np.meshgrid(self.xc, self.yc)          # cells (ny, nx)
        self.Xu, self.Yu = np.meshgrid(self.xn[:-1], self.yc)     # x-faces (west face of cell i)
        self.Xv, self.Yv = np.meshgrid(self.xc, self.yn)          # y-faces (south face of cell j), (ny+1, nx)
        self.Xn, self.Yn = np.meshgrid(self.xn, self.yn)          # corners (ny+1, nx+1)


def pdx(x):
    return (x - X0 + LX / 2) % LX - LX / 2


def radius(x, y, yb):
    return np.sqrt(pdx(x) ** 2 + (y - yb) ** 2)


def velocity(g, t, body=True):
    if not body:
        return np.zeros((g.ny, g.nx)), np.zeros((g.ny + 1, g.nx))
    yb, U = body_y(t), body_u(t)
    r = radius(g.Xn, g.Yn, yb)
    gg = np.where(r <= R, 1.0, np.exp(-((r - R) / L_FLOW) ** 2))
    psi = U * pdx(g.Xn) * gg
    psi[:, -1] = psi[:, 0]                                         # periodic corner column
    u = (psi[1:, :-1] - psi[:-1, :-1]) / g.dx                      # (ny, nx)
    v = -(psi[:, 1:] - psi[:, :-1]) / g.dx                         # (ny+1, nx)
    v[0] = 0.; v[-1] = 0.
    return u, v


def smooth_theta(r, w, r0=None):
    return np.maximum(.5 * (1 + np.tanh((r - (R if r0 is None else r0)) / w)), THETA_MIN)


GL_X, GL_W = np.polynomial.legendre.leggauss(32)


def chord_inside(a1, a2, d, yb_or_x0, lo, hi):
    """Length of [lo, hi] inside the disk along a line at offset d from the centre."""
    h = np.sqrt(np.maximum(R * R - d * d, 0.0))
    return np.maximum(0.0, np.minimum(hi, yb_or_x0 + h) - np.maximum(lo, yb_or_x0 - h)) * (np.abs(d) < R)


def _G(t):
    t = np.clip(t, -R, R)
    return .5 * (t * np.sqrt(np.maximum(R * R - t * t, 0.0)) + R * R * np.arcsin(t / R))


def rect_disk_area(x1, x2, y1, y2, yb):
    """Exact area of [x1, x2] x [y1, y2] inside the disk of radius R centred at
    (0, yb): split at every breakpoint of the chord and integrate each piece
    analytically (integral of sqrt(R^2 - t^2) is _G)."""
    hy1 = np.sqrt(np.maximum(R * R - (y1 - yb) ** 2, 0.0)); hy2 = np.sqrt(np.maximum(R * R - (y2 - yb) ** 2, 0.0))
    cand = np.stack([x1, x2, -R + 0 * x1, R + 0 * x1, -hy1, hy1, -hy2, hy2], axis=1)
    cand = np.sort(np.clip(cand, x1[:, None], x2[:, None]), axis=1)
    area = np.zeros_like(x1)
    for k in range(cand.shape[1] - 1):
        a, b = cand[:, k], cand[:, k + 1]
        m = .5 * (a + b)
        ok = (b > a) & (np.abs(m) < R)
        hm = np.sqrt(np.maximum(R * R - m * m, 0.0))
        up_h = yb + hm < y2; lo_h = yb - hm > y1
        width = b - a; dg = _G(b) - _G(a)
        up = np.where(up_h, yb * width + dg, y2 * width)
        lo = np.where(lo_h, yb * width - dg, y1 * width)
        pos = np.minimum(y2, yb + hm) > np.maximum(y1, yb - hm)
        area += np.where(ok & pos, up - lo, 0.0)
    return area


def cut_fraction(x, y, yb, dx, along=None):
    """Exact fluid fractions: cells (along=None, area by 32-point Gauss quadrature of
    the analytic chord), x-faces (along='y', vertical segment) or y-faces
    (along='x', horizontal segment).  x is periodic; the body stays far from the
    wrap point, so local coordinates relative to X0 are used."""
    xl = pdx(x)                                            # x relative to the body centre
    if along == 'y':                                       # vertical face at x, y in [y - dx/2, y + dx/2]
        ins = chord_inside(None, None, xl, yb, y - dx / 2, y + dx / 2) / dx
    elif along == 'x':                                     # horizontal face at y, x in [x - dx/2, x + dx/2]
        ins = chord_inside(None, None, y - yb, 0.0, xl - dx / 2, xl + dx / 2) / dx
    else:
        r = radius(x, y, yb)
        ins = (r <= R).astype(float)
        near = np.abs(r - R) < .75 * dx
        if near.any():
            ins[near] = rect_disk_area(xl[near] - dx / 2, xl[near] + dx / 2,
                                       y[near] - dx / 2, y[near] + dx / 2, yb) / dx ** 2
    return np.maximum(1.0 - ins, THETA_MIN)


GQ_X, GQ_W = np.polynomial.legendre.leggauss(6)


def smooth_avg(x, y, yb, dx, w, along, r0=None):
    """Exact-to-quadrature averages of the smooth indicator over cells
    (along=None, 6x6 Gauss), x-faces (along='y') or y-faces (along='x').  Cell and
    face averages of one field satisfy the rigid-motion identity
    d(theta)/dt + div(A U) = 0 exactly; only cells near the body are integrated."""
    r = radius(x, y, yb)
    rc0 = R if r0 is None else r0
    out = smooth_theta(r, w, r0)
    near = np.abs(r - rc0) < 8 * w + dx
    xs, ys = x[near], y[near]
    o = .5 * dx * GQ_X
    if along is None:
        X = xs[:, None, None] + o[None, :, None]; Y = ys[:, None, None] + o[None, None, :]
        val = (smooth_theta(radius(X, Y, yb), w, r0) * (GQ_W[:, None] * GQ_W[None, :])[None]).sum((1, 2)) / 4
    elif along == 'y':
        val = (smooth_theta(radius(xs[:, None] + 0 * o[None], ys[:, None] + o[None], yb), w, r0) * GQ_W[None]).sum(1) / 2
    else:
        val = (smooth_theta(radius(xs[:, None] + o[None], ys[:, None] + 0 * o[None], yb), w, r0) * GQ_W[None]).sum(1) / 2
    out[near] = val
    return out


def geometry(g, t, scheme, w, body=True):
    """theta (cells), Ax (x-faces), Ay (y-faces), support mask (cells)."""
    if not body:
        one = np.ones((g.ny, g.nx))
        return one, one.copy(), np.ones((g.ny + 1, g.nx)), np.zeros((g.ny, g.nx), bool)
    yb = body_y(t)
    rc = radius(g.Xc, g.Yc, yb)
    sup = rc <= R
    if scheme == 'S0':
        one = np.ones((g.ny, g.nx))
        return one, one.copy(), np.ones((g.ny + 1, g.nx)), sup
    if scheme == 'S5o':                                         # transition outside r = R
        r0 = R + 2 * w
        th = smooth_avg(g.Xc, g.Yc, yb, g.dx, w, None, r0)
        ax = smooth_avg(g.Xu, g.Yu, yb, g.dx, w, 'y', r0)
        ay = smooth_avg(g.Xv, g.Yv, yb, g.dx, w, 'x', r0)
        return th, ax, ay, sup
    if scheme in ('S5p', 'S5q', 'S5s'):
        if scheme == 'S5p':
            th = smooth_theta(rc, w)
            ax = smooth_theta(radius(g.Xu, g.Yu, yb), w)
            ay = smooth_theta(radius(g.Xv, g.Yv, yb), w)
        else:
            th = smooth_avg(g.Xc, g.Yc, yb, g.dx, w, None)
            ax = smooth_avg(g.Xu, g.Yu, yb, g.dx, w, 'y')
            ay = smooth_avg(g.Xv, g.Yv, yb, g.dx, w, 'x')
        return th, ax, ay, sup
    if scheme in ('S1', 'S2'):
        th = smooth_theta(rc, w)
        ax = smooth_theta(radius(g.Xu, g.Yu, yb), w)
        ay = smooth_theta(radius(g.Xv, g.Yv, yb), w)
        return th, ax, ay, sup
    th = cut_fraction(g.Xc, g.Yc, yb, g.dx)
    ax = cut_fraction(g.Xu, g.Yu, yb, g.dx, along='y')
    ay = cut_fraction(g.Xv, g.Yv, yb, g.dx, along='x')
    return th, ax, ay, sup


THETA_C = 0.5


def merge(q, th, ax, ay):
    """Cell merging.  A cell is open if it or any of its faces has fluid; every
    open cell with theta < THETA_C joins its most-fluid neighbour (8-neighbourhood,
    periodic in x, walls in y), chained until the target has theta >= THETA_C.
    Each group takes c = sum q / sum theta: conservative and consistent.  Closed
    cells holding content join a group too; empty closed cells keep c = 0."""
    ny, nx = th.shape
    face_open = np.maximum.reduce([ax, np.roll(ax, -1, 1), ay[:-1], ay[1:]]) > 10 * THETA_MIN
    open_ = (th > 10 * THETA_MIN) | face_open
    c = np.where(open_, q / th, 0.0)
    # closed cells that still hold content (a front cell that closed during the
    # stage) are merged too, so no content is ever discarded
    small = (open_ | (q != 0.0)) & (th < THETA_C)
    if not small.any():
        return c
    js, is_ = np.nonzero(small)
    def best_neighbour(jv, iv):
        best = np.full(len(jv), -1.0); tj = jv.copy(); ti = iv.copy()
        for dj in (-1, 0, 1):
            for di in (-1, 0, 1):
                if dj == 0 and di == 0:
                    continue
                jj = np.clip(jv + dj, 0, ny - 1); ii = (iv + di) % nx
                val = th[jj, ii] * (1.0 if dj * di == 0 else 0.999)
                better = val > best
                best[better] = val[better]; tj[better] = jj[better]; ti[better] = ii[better]
        return tj, ti
    tj, ti = best_neighbour(js, is_)
    for _ in range(4):                                      # chain small targets to a full cell
        weak = th[tj, ti] < THETA_C
        if not weak.any():
            break
        tj[weak], ti[weak] = best_neighbour(tj[weak], ti[weak])
    qs, ts = np.where(small, 0.0, q), np.where(small, 0.0, th)
    np.add.at(qs, (tj, ti), q[js, is_]); np.add.at(ts, (tj, ti), th[js, is_])
    tgt = np.zeros_like(small); tgt[tj, ti] = True
    c[tgt] = qs[tgt] / ts[tgt]
    c[js, is_] = c[tj, ti]
    return c


def rhs(g, c, u, v, ax, ay, sup, scheme, kappa, ub=0.0):
    dx = g.dx
    cw = .5 * (np.roll(c, 1, 1) + c)                               # west faces
    if scheme in ('S4', 'S5p', 'S5q', 'S5s', 'S5o'):
        # exact open-face flux: u_f is the whole-face average and the covered part
        # moves rigidly with the body (velocity (0, -ub)): F = u_f - (1 - A) U.n,
        # whose divergence is div(A U), the geometric rate (exact GCL).
        fx = u * cw
        fy = np.zeros((g.ny + 1, g.nx))
        fy[1:-1] = (v[1:-1] + (1 - ay[1:-1]) * ub) * .5 * (c[:-1] + c[1:])
    else:
        fx = ax * u * cw
        fy = np.zeros((g.ny + 1, g.nx))
        fy[1:-1] = ay[1:-1] * v[1:-1] * .5 * (c[:-1] + c[1:])
    div = (np.roll(fx, -1, 1) - fx + fy[1:] - fy[:-1]) / dx
    kx = kappa * ax; ky = kappa * ay
    if scheme in ('S0', 'S5s'):                                    # seal faces touching the support
        kx = kx * ~(sup | np.roll(sup, 1, 1))
        ky = ky.copy(); ky[1:-1] *= ~(sup[:-1] | sup[1:])
    dfx = kx * (c - np.roll(c, 1, 1)) / dx
    dfy = np.zeros((g.ny + 1, g.nx))
    dfy[1:-1] = ky[1:-1] * (c[1:] - c[:-1]) / dx
    out = -div + (np.roll(dfx, -1, 1) - dfx + dfy[1:] - dfy[:-1]) / dx
    if scheme == 'S2':                                             # advective (consistent) form
        out += c * (np.roll(ax * u, -1, 1) - ax * u + ay[1:] * v[1:] - ay[:-1] * v[:-1]) / dx
    return out


def run(n, scheme, w_cells=None, body=True, uniform=False):
    g = Grid(n)
    if w_cells is None:
        w_cells = 1.5 if scheme.startswith('S5') else 1.0
    w = w_cells * g.dx
    kappa = 1.0 / PE
    dt = min(CFL * g.dx / U_MAX, .2 * g.dx ** 2 / kappa)
    nsteps = int(np.ceil(T_END / dt)); dt = T_END / nsteps
    c = np.ones((g.ny, g.nx)) if uniform else np.where(g.Yc >= Y_INT, 1.0, np.exp(-(Y_INT - g.Yc) / DELTA_C))
    th, ax, ay, sup = geometry(g, 0., scheme, w, body)
    if body and not uniform:
        c = np.where(radius(g.Xc, g.Yc, body_y(0.)) <= R, 0.0, c)
    q = th * c
    dv = g.dx ** 2
    q_tot0 = q.sum() * dv
    hist = []
    every = max(1, nsteps // 30)
    for s in range(nsteps + 1):
        t = s * dt
        if s % every == 0 or s == nsteps:
            th, ax, ay, sup = geometry(g, t, scheme, w, body)
            yb = body_y(t)
            rc = radius(g.Xc, g.Yc, yb)
            inside = rc <= R
            fluid = th > .5 if scheme != 'S0' else ~sup
            e = dict(t=t, yb=yb, total=q.sum() * dv,
                     retained=float(q[inside].sum() * dv),
                     shell=float(q[rc <= R + .15].sum() * dv),
                     below2=float(q[g.Yc < Y_INT - 2].sum() * dv), below4=float(q[g.Yc < Y_INT - 4].sum() * dv),
                     below2_fluid=float(q[(g.Yc < Y_INT - 2) & ~inside].sum() * dv),
                     below4_fluid=float(q[(g.Yc < Y_INT - 4) & ~inside].sum() * dv),
                     cmin_fluid=float(c[fluid].min()), cmax_fluid=float(c[fluid].max()))
            if uniform:
                act = th > .05 if scheme != 'S0' else np.ones_like(th, bool)
                e['consistency_max'] = float(np.abs(c[act] - 1).max())
                e['content_minus_capacity'] = float((q - th).sum() * dv)
            hist.append(e)
        if s == nsteps:
            break
        # SSP-RK3 on the content q; c = q / theta at each stage time
        def L(cc, tt):
            th_, ax_, ay_, sup_ = geometry(g, tt, scheme, w, body)
            u_, v_ = velocity(g, tt, body)
            return rhs(g, cc, u_, v_, ax_, ay_, sup_, scheme, kappa, body_u(tt) if body else 0.0)
        th1 = geometry(g, t + dt, scheme, w, body)[0]; thh = geometry(g, t + .5 * dt, scheme, w, body)[0]
        def div_(qq, tt_time, tt):
            if scheme != 'S4':
                return qq / tt
            _, ax_, ay_, _ = geometry(g, tt_time, scheme, w, body)
            return merge(qq, tt, ax_, ay_)
        q1 = q + dt * L(c, t); c1 = div_(q1, t + dt, th1); q1 = th1 * c1
        q2 = .75 * q + .25 * (q1 + dt * L(c1, t + dt)); c2 = div_(q2, t + .5 * dt, thh); q2 = thh * c2
        q = q / 3 + 2 / 3 * (q2 + dt * L(c2, t + .5 * dt)); c = div_(q, t + dt, th1); q = th1 * c
    return dict(n=n, scheme=scheme, w_cells=w_cells, body=body, uniform=uniform, dt=dt, steps=nsteps,
                total_rel_drift=float(abs(hist[-1]['total'] / q_tot0 - 1)) if q_tot0 else None, hist=hist)


GT_X, GT_W = np.polynomial.legendre.leggauss(6)
WRAY_G, WRAY_Z = (8 / 15, 5 / 12, 3 / 4), (0.0, -17 / 60, -5 / 12)


def run_s6(n, body=True, uniform=False):
    """S6: exact cut cells, merging, and PARTIES' low-storage RK3 (Wray).  The flux
    is split into the face velocity u_f (RK3) and the blocking correction
    -(1 - A) U.n, applied per stage as the exact swept volume
    B = int (1 - A(t)) U(t).n dt over the stage (6-point Gauss in time).  Then
    q^k - q^(k-1) = div(B) = d(theta) for c = 1, at every stage (exact GCL in
    time).  Faces closed at both stage ends carry nothing."""
    g = Grid(n)
    kappa = 1.0 / PE
    dt = min(CFL * g.dx / U_MAX, .2 * g.dx ** 2 / kappa)
    nsteps = int(np.ceil(T_END / dt)); dt = T_END / nsteps
    geo = lambda tt: geometry(g, tt, 'S4', g.dx, body)
    c = np.ones((g.ny, g.nx)) if uniform else np.where(g.Yc >= Y_INT, 1.0, np.exp(-(Y_INT - g.Yc) / DELTA_C))
    th, ax, ay, sup = geo(0.)
    if body and not uniform:
        c = np.where(radius(g.Xc, g.Yc, body_y(0.)) <= R, 0.0, c)
    q = th * c; dv = g.dx ** 2; q0 = q.sum() * dv
    hist = []; every = max(1, nsteps // 30)

    def rk_rhs(cc, tt, open_x, open_y):
        th_, ax_, ay_, sup_ = geo(tt); u_, v_ = velocity(g, tt, body)
        cw = .5 * (np.roll(cc, 1, 1) + cc)
        fx = u_ * cw * open_x
        fy = np.zeros((g.ny + 1, g.nx)); fy[1:-1] = v_[1:-1] * .5 * (cc[:-1] + cc[1:]) * open_y[1:-1]
        dfx = kappa * ax_ * (cc - np.roll(cc, 1, 1)) / g.dx
        dfy = np.zeros((g.ny + 1, g.nx)); dfy[1:-1] = kappa * ay_[1:-1] * (cc[1:] - cc[:-1]) / g.dx
        return (-(np.roll(fx, -1, 1) - fx + fy[1:] - fy[:-1]) + np.roll(dfx, -1, 1) - dfx + dfy[1:] - dfy[:-1]) / g.dx

    for st in range(nsteps + 1):
        t = st * dt
        if st % every == 0 or st == nsteps:
            th, ax, ay, sup = geo(t); yb = body_y(t); rc = radius(g.Xc, g.Yc, yb); inside = rc <= R
            e = dict(t=t, total=q.sum() * dv, retained=float(q[inside].sum() * dv), shell=float(q[rc <= R + .15].sum() * dv),
                     below2=float(q[g.Yc < Y_INT - 2].sum() * dv), below4=float(q[g.Yc < Y_INT - 4].sum() * dv),
                     below2_fluid=float(q[(g.Yc < Y_INT - 2) & ~inside].sum() * dv),
                     below4_fluid=float(q[(g.Yc < Y_INT - 4) & ~inside].sum() * dv),
                     cmin_fluid=float(c[th > .5].min()), cmax_fluid=float(c[th > .5].max()))
            if uniform:
                e['consistency_max'] = float(np.abs(c[th > .05] - 1).max())
            hist.append(e)
        if st == nsteps:
            break
        r_prev = None; t0 = t
        # one open-face mask for the whole step: the low-storage stages reuse the
        # previous stage's right-hand side, so the mask must not change between stages
        stage_t = [t + dt * f for f in (0.0, 8 / 15, 2 / 3, 1.0)]
        geos = [geo(tt) for tt in stage_t]
        open_x = np.logical_or.reduce([gg[1] > 10 * THETA_MIN for gg in geos]).astype(float)
        open_y = np.logical_or.reduce([gg[2] > 10 * THETA_MIN for gg in geos]).astype(float)
        for k in range(3):
            t1 = stage_t[k + 1]
            th1, ax1, ay1, _ = geos[k + 1]
            r_now = rk_rhs(c, t0, open_x, open_y)
            inc = dt * WRAY_G[k] * r_now + (dt * WRAY_Z[k] * r_prev if r_prev is not None else 0.0)
            # exact swept blocking volume through y-faces (U.n = -U for n = +y)
            B = np.zeros((g.ny + 1, g.nx))
            for xg, wg in zip(GT_X, GT_W):
                tq = .5 * (t0 + t1) + .5 * (t1 - t0) * xg
                ayq = cut_fraction(g.Xv, g.Yv, body_y(tq), g.dx, along='x') if body else np.ones((g.ny + 1, g.nx))
                B += .5 * (t1 - t0) * wg * (1 - ayq) * (-body_u(tq) if body else 0.0)
            B *= open_y
            cy = np.zeros((g.ny + 1, g.nx)); cy[1:-1] = .5 * (c[:-1] + c[1:])
            blk = (B[1:] * cy[1:] - B[:-1] * cy[:-1]) / g.dx      # + div(B c_f)
            q = q + inc + blk
            c = merge(q, th1, ax1, ay1); q = th1 * c
            r_prev = r_now; t0 = t1
    return dict(n=n, scheme='S6', body=body, uniform=uniform, dt=dt, steps=nsteps,
                total_rel_drift=float(abs(hist[-1]['total'] / q0 - 1)) if q0 else None, hist=hist)


def main():
    p = argparse.ArgumentParser()
    p.add_argument('--out', type=Path, required=True)
    p.add_argument('--res', type=int, nargs='+', default=[16, 24, 32, 48])
    p.add_argument('--schemes', nargs='+', default=['S0', 'S1', 'S4'])
    a = p.parse_args()
    res = {}
    for n in a.res:
        for sc in a.schemes:
            for kind, kw in (('body', {}), ('background', dict(body=False)), ('uniform', dict(uniform=True))):
                if kind == 'background' and sc != 'S0':
                    continue                        # without a body every scheme is the same
                r = run(n, sc, **kw)
                res[f'{sc}_{n}_{kind}'] = r
                h = r['hist'][-1]
                print(f"{sc} n={n:2d} {kind:10s} steps={r['steps']:5d} drift={r['total_rel_drift']:.2e} "
                      f"retained={h['retained']:.5f} below2={h['below2']:.5f} cmin={h['cmin_fluid']:+.4f}"
                      + (f" consist={h['consistency_max']:.2e}" if 'consistency_max' in h else ''), flush=True)
    a.out.parent.mkdir(parents=True, exist_ok=True)
    a.out.write_text(json.dumps(res) + '\n')


if __name__ == '__main__':
    main()
