"""Generate neutral-element X-ray reference data for offline validation.

xraylib 4.3.0 CSb_Total (barn/atom) and Gemmi 0.7.5 Cromer–Liberman
(real and imaginary anomalous scattering in electrons). Add points on
both sides of each represented absorption edge to prevent interpolation
across a jump. Mass-independent atomic counts also apply to deuterium.
"""
import json
from pathlib import Path

import gemmi
import xraylib

assert xraylib.__version__ == "4.3.0" and gemmi.__version__ == "0.7.5"
hc = 12.39841984332  # keV Å
lines = [0.51350, 0.55941, 0.56087, 0.70930, 0.71073, 0.71359,
         0.895, 1.0, 1.34139, 1.54056, 1.54178, 1.54439, 1.78897, 1.93735, 2.29090]
data = {}
for z in range(1, 93):
    waves = set(lines) | {i / 100 for i in range(25, 251)}
    edges = []
    for shell in range(xraylib.K_SHELL, xraylib.M5_SHELL + 1):
        try:
            energy = xraylib.EdgeEnergy(z, shell)
        except ValueError:
            continue
        if energy <= 0 or not .25 < hc / energy < 2.5:
            continue
        edges.append(hc / energy)
        for f in [0.999, 0.9999, 1.0001, 1.001]:
            waves.add(hc / energy * f)
    rows = []
    for wl in sorted(waves):
        energy = hc / wl
        total = xraylib.CSb_Total(z, energy)
        real, imag = gemmi.cromer_liberman(z, 1000 * energy) if z >= 3 else (0., 0.)
        rows.append([float(f"{x:.10g}") for x in (wl, total, real, imag)])
    data[gemmi.Element(z).name] = dict(edges=sorted(edges), values=rows)

dest = Path(__file__).resolve().parents[1] / "assets" / "xray.json"
dest.write_text(json.dumps(data, separators=(",", ":"), allow_nan=False) + "\n")

