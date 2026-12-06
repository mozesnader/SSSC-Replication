"""SSSC replication: phasor-domain (dq-averaged) model of the control scheme in the
Simulink diagram, run for the load-step / grid-sag / grid-swell scenario and for a
steady-state injection-limit study. Outputs go to results/.

Run:  python sssc_sim.py
"""
import json
import os

import numpy as np
import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt

import params as P

HERE = os.path.dirname(os.path.abspath(__file__))
RES = os.path.join(HERE, "results")


def clamp(x, lo, hi):
    return lo if x < lo else hi if x > hi else x


def load_impedance(scale=1.0):
    """Per-phase load impedance Z = V_rms^2 / conj(S) at the given power scale."""
    v_rms = P.V_PEAK / np.sqrt(2)
    p = P.P_LOAD_PH * scale
    q = P.Q_LOAD_PH * scale
    return v_rms**2 * (p + 1j * q) / (p * p + q * q)


def schedule_value(events, t, default):
    val = default
    for te, v in events:
        if t >= te:
            val = v
    return val


def simulate(compensate=True, t_end=P.T_END, dt=P.DT):
    n = int(round(t_end / dt))
    t = np.arange(n) * dt
    a_lag = 1.0 - np.exp(-dt / P.TAU_INJ)

    vinj = 0j
    iv_int = 0.0      # V-loop integrator
    idc_int = 0.0     # DC-loop integrator
    vdc = P.VDC_REF

    rec = {k: np.zeros(n) for k in ("v2pu", "vdc", "imag", "vinj_mag", "vp", "vq")}

    for k in range(n):
        tk = t[k]
        grid_dev = schedule_value(P.GRID_EVENTS, tk, 0.0)
        load_scale = schedule_value(P.LOAD_EVENTS, tk, 1.0)
        v1 = P.V_PEAK * (1.0 + grid_dev)
        zl = load_impedance(load_scale)
        zs = P.Z_SRC + P.Z_LINE + zl

        # Plant (quasi-static series path): i = (V1 + v_inj) / Zs ; V2 = Zl * i
        i = (v1 + vinj) / zs
        v2 = zl * i
        imag = abs(i)
        ihat = i / (imag + P.EPS)
        vmag = abs(v2)

        vp = vq = 0.0
        if compensate:
            # Voltage loop: error = V2ref - |V2|, gated by |i| > I_on, then PI.
            e_v = P.V2_REF - vmag
            if imag > P.I_ON:
                iv_int = clamp(iv_int + P.KI_V * e_v * dt, -P.V_AXIS_MAX, P.V_AXIS_MAX)
                vq_pi = P.KP_V * e_v + iv_int
            else:
                iv_int = 0.0
                vq_pi = 0.0
            vq_x = P.XC * imag                     # X-control branch
            vq = clamp(vq_pi if P.MODE == 1 else vq_x, -P.V_AXIS_MAX, P.V_AXIS_MAX)

            # DC-link loop: error = Vdc* - Vdc, PI -> V_p*
            e_dc = P.VDC_REF - vdc
            idc_int = clamp(idc_int + P.KI_DC * e_dc * dt, -P.V_AXIS_MAX, P.V_AXIS_MAX)
            vp = clamp(P.KP_DC * e_dc + idc_int, -P.V_AXIS_MAX, P.V_AXIS_MAX)

            # Injection law: v_inj* = (-V_p* + j V_q*) * i_hat
            vinj_ref = (-vp + 1j * vq) * ihat
        else:
            vinj_ref = 0j

        # Converter / filter lag (first order)
        vinj += a_lag * (vinj_ref - vinj)

        # DC-link power balance: DC supplies -P_out (injection absorbs P from line)
        # plus the series-filter losses.
        p_out = 1.5 * np.real(vinj * np.conj(i))
        p_loss = 1.5 * imag**2 * P.R_F
        vdc += dt * (-p_out - p_loss) / (P.C_DC * vdc)

        rec["v2pu"][k] = vmag / P.V2_REF
        rec["vdc"][k] = vdc
        rec["imag"][k] = imag
        rec["vinj_mag"][k] = abs(vinj)
        rec["vp"][k] = vp
        rec["vq"][k] = vq

    rec["t"] = t
    return rec


def settling_time(t, v2pu, event_t, next_event_t, band=0.02):
    """First time after event_t from which |V2pu - 1| stays inside the band until the next event."""
    mask = (t >= event_t) & (t < next_event_t)
    tt, vv = t[mask], v2pu[mask]
    inside = np.abs(vv - 1.0) <= band
    # find the last index that is outside the band; settling is the sample after it
    outside_idx = np.where(~inside)[0]
    if len(outside_idx) == 0:
        return 0.0
    last_out = outside_idx[-1]
    if last_out + 1 >= len(tt):
        return float("nan")
    return float(tt[last_out + 1] - event_t)


def event_metrics(rec):
    t, v2 = rec["t"], rec["v2pu"]
    kinds = {}
    for te, _ in P.LOAD_EVENTS:
        kinds.setdefault(round(te, 6), set()).add("load")
    for te, _ in P.GRID_EVENTS:
        kinds.setdefault(round(te, 6), set()).add("grid")
    times = sorted(kinds)
    out = []
    for idx, te in enumerate(times):
        next_te = times[idx + 1] if idx + 1 < len(times) else P.T_END + 1e-9
        ts = settling_time(t, v2, te, next_te)
        window = (t >= te) & (t < next_te)
        out.append({
            "event_s": round(float(te), 3),
            "kind": "+".join(sorted(kinds[te])),
            "settling_ms": round(ts * 1e3, 2) if np.isfinite(ts) else None,
            "v2_min_pu": round(float(v2[window].min()), 4),
            "v2_max_pu": round(float(v2[window].max()), 4),
        })
    return out


def limit_study(load_scale, sags):
    """Steady state: quadrature injection demand needed to hold |V2| = V2_REF.

    The injection is written in the current frame, w = v_inj * conj(i_hat), which is what
    the controller clamps (w = -V_p + j V_q). In steady state the DC link is lossless
    apart from the series-filter loss, so Re(w) = -V_p must be ~0: the SSSC cannot
    supply real power on its own. The V2 phase delta is therefore the root of Re(w)=0,
    and the demand is |Im(w)| at that root (the smallest one if there are several).
    Returns np.inf where no root exists (no steady-state solution).
    """
    from scipy.optimize import brentq

    zl = load_impedance(load_scale)
    zs = P.Z_SRC + P.Z_LINE + zl
    deltas = np.linspace(-np.pi, np.pi, 4001)

    def w_of(d):
        i = P.V2_REF * np.exp(1j * d) / zl
        vinj = i * zs - P.V_PEAK * (1.0 - s_now[0])
        return vinj * np.conj(i / np.abs(i))

    req = []
    for s in sags:
        s_now = [s]
        re = np.array([w_of(d).real for d in deltas])
        roots = []
        for a, b, ra, rb in zip(deltas[:-1], deltas[1:], re[:-1], re[1:]):
            if ra * rb < 0:
                roots.append(brentq(lambda x: w_of(x).real, a, b))
        if roots:
            req.append(float(min(abs(w_of(r).imag) for r in roots)))
        else:
            req.append(float("inf"))
    return np.array(req)


def plot_results(comp, base, limits):
    t = comp["t"]
    fig, ax = plt.subplots(3, 1, figsize=(9, 9), sharex=True)
    ax[0].plot(t, base["v2pu"], color="gray", label="No compensation")
    ax[0].plot(t, comp["v2pu"], color="tab:blue", label="SSSC (V-control)")
    ax[0].axhline(1.0, ls="--", color="k", lw=0.8)
    ax[0].axhspan(0.98, 1.02, color="tab:green", alpha=0.08)
    ax[0].set_ylabel("Load voltage (pu)")
    ax[0].legend(loc="lower left")
    ax[1].plot(t, comp["vdc"], color="tab:orange")
    ax[1].axhline(P.VDC_REF, ls="--", color="k", lw=0.8)
    ax[1].set_ylabel("DC-link voltage (V)")
    ax[2].plot(t, comp["vinj_mag"], color="tab:purple", label="|v_inj|")
    ax[2].axhline(P.V_AXIS_MAX * np.sqrt(2), ls=":", color="r", label="magnitude at both axes saturated")
    ax[2].set_ylabel("Injected voltage (V)")
    ax[2].set_xlabel("Time (s)")
    ax[2].legend(loc="upper right")
    for tt in sorted({te for te, _ in P.LOAD_EVENTS} | {te for te, _ in P.GRID_EVENTS}):
        for a in ax:
            a.axvline(tt, color="k", lw=0.5, alpha=0.3)
    fig.suptitle("SSSC scenario: load step +50 %, grid sag -5 %, swell +5 %")
    fig.tight_layout()
    fig.savefig(os.path.join(RES, "scenario_timeseries.png"), dpi=150)
    plt.close(fig)

    fig, ax = plt.subplots(figsize=(7, 4.5))
    for label, (sags, req) in limits.items():
        ax.plot(sags * 100, req, label=label)
    ax.axhline(P.V_AXIS_MAX, ls=":", color="r", label="0.2 pu per-axis limit")
    ax.set_xlabel("Grid voltage sag (%)")
    ax.set_ylabel("Minimum per-axis injection demand (V peak)")
    ax.set_ylim(0, 2 * P.V_AXIS_MAX)
    ax.legend()
    ax.grid(alpha=0.3)
    fig.tight_layout()
    fig.savefig(os.path.join(RES, "sag_limit_curve.png"), dpi=150)
    plt.close(fig)


def main():
    os.makedirs(RES, exist_ok=True)
    comp = simulate(compensate=True)
    base = simulate(compensate=False)
    metrics = event_metrics(comp)
    dc = comp["vdc"][comp["t"] >= 0.2]          # skip start-up transient
    summary = {
        "events": metrics,
        "dc_link_min_V": round(float(dc.min()), 2),
        "dc_link_max_V": round(float(dc.max()), 2),
        "v2_pu_min_after_0p2s": round(float(comp["v2pu"][comp["t"] >= 0.2].min()), 4),
        "v2_pu_max_after_0p2s": round(float(comp["v2pu"][comp["t"] >= 0.2].max()), 4),
        "uncompensated_v2_pu_min": round(float(base["v2pu"][base["t"] >= 0.2].min()), 4),
        "uncompensated_v2_pu_max": round(float(base["v2pu"][base["t"] >= 0.2].max()), 4),
    }

    sags = np.linspace(0.0, 0.10, 201)           # 0.05 % steps
    limits = {}
    max_sag = {}
    for label, scale in [("Nominal load", 1.0), ("Load +50 %", 1.5)]:
        req = limit_study(scale, sags)
        limits[label] = (sags, req)
        ok = sags[req <= P.V_AXIS_MAX]
        max_sag[label] = round(float(ok.max()) * 100, 1) if len(ok) else 0.0
    summary["max_sag_compensable_pct"] = max_sag

    plot_results(comp, base, limits)
    with open(os.path.join(RES, "summary.json"), "w", encoding="utf-8") as fh:
        json.dump(summary, fh, indent=2)

    print(json.dumps(summary, indent=2))


if __name__ == "__main__":
    main()
