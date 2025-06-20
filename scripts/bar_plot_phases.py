#!/usr/bin/env python3

import matplotlib.pyplot as plt

# plotting setup
import matplotlib as mpl
mpl.rcParams.update({
    'font.family': 'sans-serif',
    'font.size': 12,
    'axes.spines.right': False,
    'axes.spines.left': False,
    'axes.spines.top': False,
})

phases = [("Force Calculation", 0.9938423645), ("Tree Building", 0.00615763547)]

# Daten extrahieren
labels = [f"{p[0]} ({p[1]:.1%})" for p in phases]
values = [p[1] for p in phases]

# Farben für die Phasen (optional anpassen)
colors = ['#4daf4a', '#377eb8']

# Gestapeltes horizontales Balkendiagramm
fig, ax = plt.subplots(figsize=(7, 2))
left = 0
for value, label, color in zip(values, labels, colors):
    ax.barh(['Phasen'], [value], left=left, label=label, color=color, height=0.3)
    left += value

ax.barh([""], [0], color='white', height=0.1)  # Leerer Balken für die Y-Achse

# Legende und Achsen
plt.legend(loc='best')  # oder z.B. loc='upper right', 'lower left', etc.
ax.set_xlabel('Runtime')
ax.set_xlim(0, 1)
ax.set_yticks([])  # Nur ein Balken, daher Y-Achse ausblenden
ax.set_title(
    'Shares of Total Runtime',
    loc='left',
    fontweight='bold',
    pad=12
)
plt.tight_layout()
#plt.show()
plt.savefig("bar_plot_phases_base.pdf")


