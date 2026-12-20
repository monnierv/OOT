from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np

ROOT = Path(__file__).resolve().parent
TIM = np.linspace(0, 100, 1001)
MASS = 171 * 1.66053906660e-27
KB = 1.380649e-23
RADIUS = 350e-6
CASES = [(str(i), x) for i, x in enumerate([0, .0035*np.pi, .022, .044, .088, .176, .055, .066, .077], 1)]
BASE = np.loadtxt(ROOT / 'optics_1.csv', delimiter=',')
ORIGIN = BASE[0, 1:4]
GRADIENT = BASE[0, 5:]
TAIL = TIM >= 80


def case(name):
    atoms = np.fromfile(ROOT / f'atoms_{name}.f32', dtype='<f4').reshape((100, 1001, 6)).astype(float)
    optics = np.loadtxt(ROOT / f'optics_{name}.csv', delimiter=',')
    keep = np.linalg.norm(atoms[:, :, :3] - ORIGIN, axis=2) <= RADIUS
    masked = np.where(keep[:, :, None], atoms, np.nan)
    centroid = np.nanmean(masked[:, :, :3], axis=0)
    rms = np.sqrt(np.nansum(np.nanvar(masked[:, :, :3], axis=0), axis=1)) * 1e6
    temperature = np.nanvar(masked[:, :, 3:], axis=0).mean(axis=1) * MASS / KB * 1e6
    rms[keep.sum(axis=0) < 5] = np.nan
    temperature[keep.sum(axis=0) < 5] = np.nan
    center = np.linalg.norm(optics[:, 1:4] - ORIGIN, axis=1) * 1e6
    gradient = np.linalg.norm(optics[:, 5:] - GRADIENT, axis=1) / np.linalg.norm(GRADIENT) * 100
    return (keep.sum(axis=0), np.logical_and.accumulate(keep, axis=1).sum(axis=0),
            temperature, rms, center, gradient, optics[:, 0] * 1000,
            np.linalg.norm(centroid - ORIGIN, axis=1) * 1e6)


runs = {name: case(name) for name, _ in CASES + [('common', .044)]}
with (ROOT / 'summary.csv').open('w') as out:
    print('case,input_mrad,retained_100ms,sustained_100ms,temperature_80_to_100ms_uK,cloud_rms_80_to_100ms_um,center_rms_um,center_peak_um,gradient_rms_percent,stable_snapshot_percent', file=out)
    for name, amp in CASES + [('common', .044)]:
        retention, sustained, temp, rms, center, grad, times, centroid = runs[name]
        print(','.join(map(str, (name, amp*1000, retention[-1], sustained[-1],
                                np.nanmean(temp[TAIL]), np.nanmean(rms[TAIL]), np.sqrt(np.nanmean(center**2)),
                                np.nanmax(center), np.sqrt(np.mean(grad**2)), np.isfinite(center).mean()*100))), file=out)
        np.savetxt(ROOT / f'metrics_{name}.csv',
                   np.column_stack((TIM, retention, sustained, temp, rms, center, grad, centroid)),
                   delimiter=',', header='time_ms,retained,sustained,temp_uK,rms_um,center_shift_um,gradient_change_percent,cloud_centroid_shift_um',
                   comments='')

plt.rcParams.update({'font.size': 11, 'axes.spines.top': False, 'axes.spines.right': False})
fig, panels = plt.subplot_mosaic([['ret', 'ret'], ['temp', 'rms'], ['center', 'gradient']],
                                 figsize=(10, 8), layout='constrained')
for name, label, color in [('1', 'No flicker', '#343e4d'), ('2', 'Realistic · 11 mrad', '#1976b1'),
                           ('4', 'Elevated · 44 mrad', '#d75a29')]:
    count, sustained, temp, rms, center, grad, times, _ = runs[name]
    panels['ret'].plot(TIM, count, label=label, color=color, lw=1.8)
    panels['ret'].plot(TIM, sustained, color=color, lw=1.1, ls='--')
    for key, values in [('temp', temp), ('rms', rms), ('center', center), ('gradient', grad)]:
        panels[key].plot(TIM, values, color=color, alpha=.9, lw=1.15)
panels['ret'].legend(frameon=False, ncol=3, loc='lower left')
panels['ret'].set_title('Solid  within 350 µm   ·   Dashed  continuously within 350 µm', loc='right', fontsize=10)
for key, label in [('ret', 'Retention (%)'), ('temp', 'Temperature (µK)'), ('rms', 'Centered RMS radius (µm)'),
                   ('center', 'Equilibrium displacement (µm)'), ('gradient', 'Fixed-point gradient change (%)')]:
    panels[key].set(xlim=(0, 100), ylabel=label)
    panels[key].grid(axis='y', alpha=.22)
for key in ('center', 'gradient'):
    panels[key].set_xlabel('Time (ms)')
fig.suptitle('SLM phase flicker in the green OOT', fontsize=16, fontweight='bold')
fig.savefig(ROOT / 'phase_flicker.png', dpi=250)
fig.savefig(ROOT / 'phase_flicker.pdf')

fig, axes = plt.subplots(1, 3, figsize=(11, 3.2), layout='constrained')
x = np.array([amp*1000 for _, amp in CASES])
rows = np.genfromtxt(ROOT / 'summary.csv', delimiter=',', skip_header=1)[:len(CASES)]
order = np.argsort(x)
x, rows = x[order], rows[order]
axes[0].plot(x, rows[:, 2], 'o-', label='Endpoint')
axes[0].plot(x, rows[:, 3], 'o--', label='Sustained')
axes[0].legend(frameon=False)
axes[0].set_ylabel('Retention (%)')
axes[1].plot(x, rows[:, 6], 'o-', color='#b65028')
axes[1].set_ylabel('Equilibrium displacement RMS (µm)')
axes[2].plot(x, rows[:, 9], 'o-', color='#26785e')
axes[2].set_ylabel('Grid solver found stable root (%)')
for ax in axes:
    ax.axvline(.0035*np.pi*1000, alpha=.45, ls=':', color='#333')
    ax.set_xlabel('Input phase flicker (mrad RMS)')
    ax.grid(axis='y', alpha=.2)
fig.savefig(ROOT / 'flicker_tolerance.png', dpi=250)
fig.savefig(ROOT / 'flicker_tolerance.pdf')
