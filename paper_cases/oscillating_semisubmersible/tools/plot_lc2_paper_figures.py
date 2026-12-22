"""Paper figures for the OC6 Phase Ia prescribed-surge cases LC2.1 and LC2.3 (final runs).

Final runs: LC2.1 and LC2.3 (fine Kynema-UGF near-body mesh, second-order upwind momentum, laminar),
6 periods each; the first period is discarded (window 1T-6T).
All loads are full scale (Froude scaling, rho = 1025 kg/m^3), as in the OC6 data. The pitch moment My is
taken about the displaced body origin (main-column centre at the still water level), as in the OC6 data.

Usage (from paper_cases/oscillating_semisubmersible):
    python tools/plot_lc2_paper_figures.py                   paper figures, figures/lc2_*.pdf/png
    python tools/plot_lc2_paper_figures.py --with-original   same plus the earlier runs, figures/lc2_*_with_original.*;
                                                             not for the paper. 'orig': original (Nov 2026) runs on the
                                                             baseline mesh; 'mid' (LC2.3 only): fine mesh v8 before the
                                                             change to second-order upwind momentum (LC2.3_ugf_fine)
Prints the table of first-harmonic coefficients.
"""
import os
import sys

import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
import numpy as np

HERE = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
sys.path.insert(0, os.path.join(HERE, 'LC2.1', 'post_processing'))
import lc21_analysis as la  # noqa: E402

RHO_MODEL = 998.6
NB = 50   # phase bins: the Kynema-UGF force output has 67 (LC2.3) to 248 (LC2.1) samples per cycle
CASES = [
    dict(name='LC2.1', A=0.8022, T=14.84924,
         run='LC2.1/post_processing/results/floater_forces.dat',
         orig='LC2.1/post_processing/results/lc21/floater_forces.dat',
         exp='LC2.1/post_processing/reference_data/oc6.phase1a.exp0.lc21.hyd',
         nrel='LC2.1/post_processing/reference_data/oc6.phase1a.nrel.lc21.hyd',
         csv='LC2.1/post_processing/reference_data/oc6_lc21_participant_metrics.csv'),
    dict(name='LC2.3', A=0.19202, T=4.410932,
         run='LC2.3/post_processing/results/floater_forces.dat',
         orig='LC2.3/post_processing/results/original_baseline_mesh/floater_forces.dat',
         mid='LC2.3_ugf_fine/post_processing/results/floater_forces.dat',
         exp='LC2.3/post_processing/reference_data/oc6.phase1a.exp0.lc23.hyd',
         nrel='LC2.3/post_processing/reference_data/oc6.phase1a.nrel.lc23.hyd',
         csv='LC2.3/post_processing/reference_data/oc6_lc23_participant_metrics.csv'),
]
C_EXP, C_SIM, C_OTH, C_NREL, C_ORIG, C_MID = '#1a1a1a', '#1f6fd0', '#a9adb3', '#d1670b', '#2f9461', '#8a56c2'
INK, MUTED = '#1a1a1a', '#5f646b'
L_NREL = 'OpenFAST (NREL, OC6 Phase Ia)'
L_ORIG = 'Original: baseline mesh (cycles 2$-$6)'
L_MID = 'Fine mesh, original numerics (cycles 2$-$6)'
LS = {'exp': '-', 'sim': (0, (5, 1.5)), 'nrel': (0, (1, 1.2)), 'orig': (0, (4, 1.2, 1, 1.2)),
      'mid': (0, (4, 1.2, 1, 1.2, 1, 1.2))}
# quantity: attribute, scale, axis label, short name, coefficient rows (key, label)
Q = {
    'Fx': dict(scale=1e6, label='Surge force $F_x$ (MN)', unit='MN', stem=('surge_force', 'force'),
               rows=[('H', 'Force amplitude $|F_1|/A$'), ('inertia', 'Added mass $C_a$'), ('damping', 'Damping $B$')]),
    'My': dict(scale=1e6, label='Pitch moment $M_y$ (MN m)', unit='MN m', stem=('pitch_moment', 'moment'),
               rows=[('H', 'Moment amplitude $|M_1|/A$'), ('inertia', 'In phase with acceleration'),
                     ('damping', 'In phase with velocity')]),
}
plt.rcParams.update({
    'font.size': 8, 'axes.labelsize': 8, 'axes.titlesize': 8.5, 'xtick.labelsize': 7.5, 'ytick.labelsize': 7.5,
    'legend.fontsize': 7.5, 'font.family': 'sans-serif', 'axes.spines.top': False, 'axes.spines.right': False,
    'axes.linewidth': 0.6, 'xtick.major.width': 0.6, 'ytick.major.width': 0.6, 'axes.edgecolor': MUTED,
    'xtick.color': MUTED, 'ytick.color': MUTED, 'axes.labelcolor': INK, 'text.color': INK,
    'pdf.fonttype': 42, 'savefig.dpi': 300, 'savefig.bbox': 'tight', 'savefig.pad_inches': 0.03,
})


def metrics(s, w):
    """First-harmonic transfer function of Fx and My relative to the motion: amplitude, phase, and the
    parts in phase with -acceleration (inertia) and -velocity (damping)."""
    r = la.analyze(s, w)
    return {q: dict(H=r[q]['amp'][0] / r['A'], phase=r[q]['phase_deg'], inertia=r[q]['inertia'],
                    damping=r[q]['damping']) for q in ('Fx', 'My')}


def load(c):
    Tfs = c['T'] * np.sqrt(la.LF)
    w = 2 * np.pi / Tfs
    out = dict(c, Tfs=Tfs, w=w)
    for k in ('run', 'orig', 'mid'):
        if k not in c:
            continue
        s = la.load_kynema(os.path.join(HERE, c[k]), k, c['A'], c['T'], rho_model=RHO_MODEL)
        key = 'sim' if k == 'run' else k
        out[key] = s.window(Tfs, 6 * Tfs)
        out['per_' + key] = [metrics(s.window(n * Tfs, (n + 1) * Tfs), w) for n in range(1, 6)]
    out['exp'] = la.load_oc6(os.path.join(HERE, c['exp']), 'experiment')
    out['nrel'] = la.load_oc6(os.path.join(HERE, c['nrel']), 'nrel')
    out['m'] = {k: metrics(out[k], w) for k in ('sim', 'orig', 'mid', 'exp', 'nrel') if k in out}
    return out


def save(fig, name, orig):
    for ext in ('pdf', 'png'):
        fig.savefig(os.path.join(HERE, 'figures', f"{name}{'_with_original' if orig else ''}.{ext}"),
                    metadata={'CreationDate': None} if ext == 'pdf' else None)
    plt.close(fig)


def title(c):
    return f"{c['name']}:  A = {c['A'] * la.LF:.2f} m,  T = {c['Tfs']:.1f} s"


def series(orig, c):
    s = [('exp', C_EXP, 'Experiment'), ('nrel', C_NREL, L_NREL)]
    if orig:
        s.append(('orig', C_ORIG, L_ORIG))
        if 'mid' in c:
            s.append(('mid', C_MID, L_MID))
    return s + [('sim', C_SIM, 'Present')]


def legend_items(axes):
    """Handles and labels gathered over all panels (LC2.3 has one more series), without duplicates."""
    H, Lb = [], []
    for a in axes:
        for h, l in zip(*a.get_legend_handles_labels()):
            if l not in Lb:
                H.append(h); Lb.append(l)
    pre = ['Experiment', 'OpenFAST', 'Original', 'Fine mesh', 'Present, cycles', 'Present, single', 'Present', 'Other']
    o = sorted(range(len(Lb)), key=lambda i: pre.index(next(p for p in pre if Lb[i].startswith(p))))
    return [H[i] for i in o], [Lb[i] for i in o]


def fig_phase(D, q, orig):
    """Phase-averaged load over one oscillation, with the difference from the experiment below."""
    P = Q[q]
    fig, ax = plt.subplots(2, 2, figsize=(6.5, 3.5), sharex=True, gridspec_kw=dict(height_ratios=[3, 1.15], hspace=0.12, wspace=0.36))
    for j, c in enumerate(D):
        a, b = ax[0, j], ax[1, j]
        a.axhline(0, color=C_OTH, lw=0.5); b.axhline(0, color=C_OTH, lw=0.5)
        th, me, se = la.phase_average(c['exp'], getattr(c['exp'], q) / P['scale'], NB, c['w'])
        lim = 0
        for k, col, lab in series(orig, c):
            _, m, sd = la.phase_average(c[k], getattr(c[k], q) / P['scale'], NB, c['w'])
            thin = k in ('nrel', 'orig', 'mid')
            if k == 'exp':
                lab = 'Experiment (20 cycles, mean $\\pm$ s.d.)'
            if k == 'sim':
                lab = 'Present (cycles 2$-$6, mean $\\pm$ s.d.)'
            if not thin:
                a.fill_between(th, m - sd, m + sd, color=col, alpha=0.17, lw=0)
            a.plot(th, m, color=col, lw=1.0 if thin else 1.2, ls=LS[k], label=lab)
            if k != 'exp':
                b.plot(th, m - me, color=col, lw=1.0, ls=LS[k] if thin else '-')
                lim = max(lim, np.nanmax(np.abs(m - me)))
        a.set_title(title(c), loc='left'); a.set_ylabel(P['label'])
        b.set_ylabel(f"Model $-$ exp. ({P['unit']})")
        b.set_xlabel('Phase $t/T$  (surge $x = A\\,\\sin 2\\pi t/T$)')
        b.set_xlim(0, 1); b.set_xticks(np.linspace(0, 1, 5)); b.set_xticklabels(['0', '0.25', '0.5', '0.75', '1'])
        b.set_ylim(-1.15 * lim, 1.15 * lim)
    h, l = legend_items(ax[0])
    fig.legend(h, l, frameon=False, loc='upper center', bbox_to_anchor=(0.5, 1.16 if orig else 1.1), ncol=2, handlelength=3.4)
    fig.align_ylabels(ax[:, 0]); fig.align_ylabels(ax[:, 1])
    save(fig, f"lc2_{P['stem'][0]}_phase_average", orig)


def fig_loop(D, q, orig):
    """Load-displacement loops. For the surge force the enclosed area is the work done per cycle (damping)."""
    P = Q[q]
    fig, ax = plt.subplots(1, 2, figsize=(6.5, 2.9), gridspec_kw=dict(wspace=0.32))
    for a, c in zip(ax, D):
        for k, col, lab in series(orig, c):
            _, x, _ = la.phase_average(c[k], c[k].x, NB, c['w'])
            _, f, _ = la.phase_average(c[k], getattr(c[k], q) / P['scale'], NB, c['w'])
            a.plot(np.r_[x, x[0]], np.r_[f, f[0]], color=col, lw=1.0 if k in ('nrel', 'orig', 'mid') else 1.2, ls=LS[k],
                   label=lab.split(' (cycles')[0])
        a.axhline(0, color=C_OTH, lw=0.5, zorder=0); a.axvline(0, color=C_OTH, lw=0.5, zorder=0)
        a.set_title(title(c), loc='left')
        a.set_xlabel('Surge displacement $x$ (m)'); a.set_ylabel(P['label'])
    h, l = legend_items(ax)
    fig.legend(h, l, frameon=False, loc='upper center', bbox_to_anchor=(0.5, 1.2 if orig else 1.07), ncol=2 if orig else 3, handlelength=3.4, columnspacing=1.4)
    save(fig, f"lc2_{P['stem'][1]}_displacement_loops", orig)


def participants(c, q):
    """First-harmonic metrics of the OC6 participants from the condensed table (amplitude and phase)."""
    raw = np.genfromtxt(os.path.join(HERE, c['csv']), delimiter=',', names=True, dtype=None, encoding='utf-8')
    amp, ph = (raw['Fx1'], raw['Fx1_phase_deg']) if q == 'Fx' else (raw['My1'], raw['My1_phase_deg'])
    H = amp / raw['A'] * np.exp(1j * np.radians(ph))
    return raw['participant'], {'H': np.abs(H), 'inertia': H.real / c['w']**2, 'damping': -H.imag / c['w']}


def fig_coeff(D, q, orig):
    """First-harmonic amplitude and its two components as ratios to the experiment."""
    P = Q[q]
    fig, ax = plt.subplots(1, 2, figsize=(6.5, 2.3), sharey=True, sharex=True, gridspec_kw=dict(wspace=0.12))
    for a, c in zip(ax, D):
        a.axvline(1, color=C_EXP, lw=1.0)
        a.axvspan(0.95, 1.05, color=C_EXP, alpha=0.06, lw=0)
        name, oth = participants(c, q)
        keep = (name != 'exp0') & (name != 'nrel')
        e = c['m']['exp'][q]
        for i, (k, lab) in enumerate(P['rows']):
            y = len(P['rows']) - 1 - i
            first = i == 0
            r = oth[k][keep] / e[k]
            r = r[(r > 0.5) & (r < 1.5)]
            a.plot(r, np.full_like(r, y + 0.2), 'o', ms=3.2, mfc='none', mec=C_OTH, mew=0.8,
                   label='Other OC6 Phase Ia participants' if first else None)
            a.plot(c['m']['nrel'][q][k] / e[k], y + 0.2, 'D', ms=4, color=C_NREL, mec='white', mew=0.6,
                   label=L_NREL if first else None, zorder=4)
            rp = np.array([p[q][k] for p in c['per_sim']]) / e[k]
            a.plot(rp, np.full_like(rp, y - 0.2), '|', ms=7, color=C_SIM, mew=0.9,
                   label='Present, single cycles 2$-$6' if first else None)
            if orig:
                vo = c['m']['orig'][q][k] / e[k]
                path = [vo] + ([c['m']['mid'][q][k] / e[k]] if 'mid' in c else []) + [c['m']['sim'][q][k] / e[k]]
                a.plot(path, [y] * len(path), '-', color=C_OTH, lw=0.8, zorder=3)
                a.plot(vo, y, 's', ms=5, mfc='white', mec=C_ORIG, mew=1.2, label=L_ORIG if first else None, zorder=4)
                if 'mid' in c:
                    a.plot(path[1], y, '^', ms=5.5, mfc='white', mec=C_MID, mew=1.2, label=L_MID if first else None, zorder=4)
            v = c['m']['sim'][q][k] / e[k]
            a.plot(v, y, 'o', ms=6, color=C_SIM, mec='white', mew=0.8, label='Present, cycles 2$-$6' if first else None, zorder=5)
            side = -1 if (orig and max(path[:-1]) > v) else 1
            a.annotate(f'{100 * (v - 1):+.1f}%'.replace('-', '−'), (v, y), xytext=(7 * side, 0),
                       textcoords='offset points', va='center', ha='left' if side > 0 else 'right', fontsize=7.5,
                       color=INK, zorder=6, bbox=dict(fc='white', ec='none', pad=0.6, alpha=0.85))
        a.set_yticks(range(len(P['rows']))); a.set_yticklabels([k[1] for k in P['rows']][::-1], color=INK)
        a.set_ylim(-0.55, len(P['rows']) - 0.45)
        hi = 1.6 if orig else 1.4
        a.set_xlim(0.6, hi); a.set_xticks(np.arange(0.6, hi + 0.01, 0.2)); a.set_xlabel('Ratio to experiment')
        a.set_title(title(c), loc='left')
        a.tick_params(axis='y', length=0)
        a.grid(axis='x', color=C_OTH, lw=0.3, alpha=0.6)
    h, l = legend_items(ax)
    pre = ['Present, cycles', 'Present, single', 'Fine mesh', 'Original', 'OpenFAST', 'Other']
    order = sorted(range(len(l)), key=lambda i: pre.index(next(p for p in pre if l[i].startswith(p))))
    fig.legend([h[i] for i in order], [l[i] for i in order], frameon=False, loc='upper center',
               bbox_to_anchor=(0.5, 1.28 if orig else 1.2), ncol=2, handletextpad=0.3, columnspacing=1.6)
    save(fig, f"lc2_{P['stem'][1]}_coefficients_vs_experiment", orig)


if __name__ == '__main__':
    orig = '--with-original' in sys.argv
    os.makedirs(os.path.join(HERE, 'figures'), exist_ok=True)
    D = [load(c) for c in CASES]
    for c in D:
        for q in ('Fx', 'My'):
            e = c['m']['exp'][q]
            print(f"{c['name']} {q}  experiment: |H| {e['H']:.4e}  phase {e['phase']:.2f}  inertia {e['inertia']:.4e}  damping {e['damping']:.4e}")
            for k in ('sim', 'mid', 'orig', 'nrel'):
                if k not in c['m']:
                    continue
                s = c['m'][k][q]
                print(f"    {k:5s} |H| {100 * (s['H'] / e['H'] - 1):+6.1f}%  phase {s['phase'] - e['phase']:+6.2f} deg"
                      f"  inertia {100 * (s['inertia'] / e['inertia'] - 1):+6.1f}%  damping {100 * (s['damping'] / e['damping'] - 1):+6.1f}%")
    for q in ('Fx', 'My'):
        fig_phase(D, q, orig); fig_loop(D, q, orig); fig_coeff(D, q, orig)
