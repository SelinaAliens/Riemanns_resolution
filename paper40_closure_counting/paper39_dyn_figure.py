#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""Paper 39 — Dynamical simulation figure: trajectories and event/γ_n comparison."""
import os
import json
import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt

OUT = ("C:/Users/selin/OneDrive/Desktop/The merkabit workspace/"
       "Science papers/Paper 39")

data = np.load(os.path.join(OUT, "paper39_dyn_data.npz"))
with open(os.path.join(OUT, "paper39_dyn_results.json")) as f:
    rep = json.load(f)

t = data['t']
p_RRR = data['p_RRR']
p_W_plus = data['p_W_plus']
drive = data['drive']
events_RRR = data['events_RRR']
events_W = data['events_W']
gammas = data['gammas_in_range']

fig, axes = plt.subplots(3, 1, figsize=(15, 11), sharex=True)

# Panel 1: drive function
ax = axes[0]
ax.plot(t, drive, '-', color='#7f8c8d', linewidth=0.6, alpha=0.85,
        label='log-prime drive D(t)')
for g_ in gammas:
    ax.axvline(g_, color='red', alpha=0.3, linewidth=0.4)
ax.set_ylabel('D(t) = Σ_p (1/√p) cos(t log p)')
ax.set_title('The drive function (cached γ_n shown as red vertical lines)')
ax.legend(loc='upper right', fontsize=9)
ax.grid(alpha=0.3)

# Panel 2: NEUTRAL return probability with events and γ_n
ax = axes[1]
ax.plot(t, p_RRR, '-', color='#2c5aa0', linewidth=0.7,
        label='|⟨RRR|ψ(t)⟩|²')
for g_ in gammas:
    ax.axvline(g_, color='red', alpha=0.4, linewidth=0.5,
               label='γ_n (cached)' if g_ == gammas[0] else None)
for e in events_RRR:
    ax.axvline(e, color='#27ae60', alpha=0.5, linewidth=0.7,
               linestyle='--',
               label=f'RRR event' if e == events_RRR[0] else None)
ax.set_ylabel('|⟨RRR|ψ(t)⟩|²')
ax.set_title(f'NEUTRAL return probability with detected pivot events '
             f'({len(events_RRR)} events, {len(gammas)} γ_n in range)')
ax.legend(loc='upper right', fontsize=9)
ax.grid(alpha=0.3)

# Panel 3: chirality-balanced pivot probability
ax = axes[2]
ax.plot(t, p_W_plus, '-', color='#8e44ad', linewidth=0.7,
        label='|⟨W+|ψ(t)⟩|² (chirality-balanced pivot)')
for g_ in gammas:
    ax.axvline(g_, color='red', alpha=0.4, linewidth=0.5,
               label='γ_n (cached)' if g_ == gammas[0] else None)
for e in events_W:
    ax.axvline(e, color='#27ae60', alpha=0.5, linewidth=0.7,
               linestyle='--',
               label='W+ event' if e == events_W[0] else None)
ax.set_xlabel('t (architecture\'s natural period units = γ in classical units)')
ax.set_ylabel('|⟨W+|ψ(t)⟩|²')
ax.set_title(f'Chirality-balanced pivot probability '
             f'({len(events_W)} events)')
ax.legend(loc='upper right', fontsize=9)
ax.grid(alpha=0.3)

mean_spacing = rep['mean_gamma_spacing_in_range']
fig.suptitle(f'Paper 39 — The watch ticking: dynamical evolution under log-prime drive\n'
             f'h_F = {rep["parameters"]["h_F"]}, h_P = {rep["parameters"]["h_P"]}, '
             f'g = {rep["parameters"]["g"]}, {rep["parameters"]["n_primes"]} primes, '
             f'T_max = {rep["parameters"]["T_max"]}\n'
             f'Mean spacing of cached γ_n in range: {mean_spacing:.3f}; '
             f'mean event-to-γ distance: '
             f'RRR={rep["RRR_events"]["mean_abs_distance"]:.3f}, '
             f'W+={rep["W_plus_events"]["mean_abs_distance"]:.3f}',
             fontsize=11)
plt.tight_layout()
out_path = os.path.join(OUT, "paper39_dyn_fig.png")
plt.savefig(out_path, dpi=150, bbox_inches='tight')
print(f"✓ wrote {out_path}")
plt.close()


# Second figure: scatter / histogram of event-to-γ distances
fig, axes = plt.subplots(1, 2, figsize=(13, 5))

for ax, ev_times, dist_label, color in [
    (axes[0], events_RRR, 'RRR return events', '#2c5aa0'),
    (axes[1], events_W, 'W+ chirality-balanced events', '#8e44ad'),
]:
    distances = []
    for ev in ev_times:
        idx = np.argmin(np.abs(gammas - ev))
        distances.append(ev - gammas[idx])
    distances = np.array(distances)

    # Histogram of signed distances
    ax.hist(distances, bins=21, range=(-mean_spacing, mean_spacing),
            color=color, alpha=0.75, edgecolor='black')
    ax.axvline(0, color='red', linewidth=2, label='zero distance')
    ax.axvline(-mean_spacing/2, color='gray', linestyle='--',
               linewidth=1.2, label='±½ × mean spacing')
    ax.axvline(+mean_spacing/2, color='gray', linestyle='--', linewidth=1.2)
    ax.set_xlabel('Event time − closest γ_n')
    ax.set_ylabel('Count')
    ax.set_title(f'{dist_label}: {len(distances)} events\n'
                 f'mean |distance| = {np.mean(np.abs(distances)):.3f} '
                 f'(uniform random would give ≈{mean_spacing/4:.3f})')
    ax.legend(fontsize=9)
    ax.grid(alpha=0.3)

fig.suptitle('Distribution of event-time offsets from nearest cached γ_n',
             fontsize=11)
plt.tight_layout()
out_path2 = os.path.join(OUT, "paper39_dyn_offset_fig.png")
plt.savefig(out_path2, dpi=150, bbox_inches='tight')
print(f"✓ wrote {out_path2}")
plt.close()
