"""Rebuild the bilingual README figure from the four released Touchstone files."""

from math import hypot
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
DATA = ROOT / "artifacts/coupling"
FIGURE = ROOT / "docs/spacing.svg"
FREQUENCIES = list(range(250_000_000, 2_000_000_001, 12_500_000))


def next_percent(path):
    """This reader is restricted to the specific 50-ohm 4-port fixtures."""
    rows = path.read_text(encoding="utf8").splitlines()
    if "# Hz S RI R 50" not in rows or "! Ports: near1, near2, far1, far2" not in rows:
        raise ValueError(f"Unexpected port order or format in {path.name}")
    values = [float(x) for row in rows if not row.startswith(("!", "#")) for x in row.split()]
    if len(values) % 33:
        raise ValueError("Missing four-port values")
    points = {}
    for start in range(0, len(values), 33):
        # 1 frequency, then 16 (real, imaginary) pairs stored row by row.
        f = values[start]
        if f >= FREQUENCIES[0]:
            points[f] = 100 * hypot(values[start + 9], values[start + 10])
    if list(points) != FREQUENCIES:
        raise ValueError("Unexpected common frequencies")
    return list(points.values())


def render():
    parts = [
        """<svg xmlns="http://www.w3.org/2000/svg" viewBox="0 0 1160 400" width="1160" height="400">
<title>PCBPhys | Changing the gap on a four-layer PCB</title>
<desc>For 12 mm of parallel routing, increasing the edge gap from 0.27 to 0.67 mm
reduces simulated near-end crosstalk at the 141 common frequency samples.</desc>
<defs><pattern id="dots" width="17" height="17" patternUnits="userSpaceOnUse">
<circle cx="3" cy="3" r="1.2" fill="#356263"/></pattern></defs>
<rect width="1160" height="400" rx="18" fill="#f4f8f7"/>
<path d="M18 0H411V400H18Q0 400 0 382V18Q0 0 18 0" fill="#102f32"/>
<g font-family="Arial,Helvetica,sans-serif" font-size="19" fill="#173337">
<text x="32" y="45" fill="#eefffb" font-size="25" font-weight="700">Four-layer PCB</text>
<text x="32" y="76" fill="#b8d8d4">12 mm overlap · top layer</text>
<text x="446" y="45" font-size="25" font-weight="700">Near-end crosstalk  |S₂₁|</text>
<path d="M448 74h32" stroke="#2b4852" stroke-width="3.2"/>
<text x="490" y="80">PCBPhys</text>
<circle cx="627" cy="74" r="5" fill="#fff" stroke="#2b4852" stroke-width="2.5"/>
<text x="643" y="80">openEMS · fine mesh</text>
<text x="1127" y="80" text-anchor="end" fill="#52706e">50 Ω ports</text>
<rect x="24" y="94" width="362" height="246" fill="url(#dots)"/>
<text x="32" y="376" fill="#b8d8d4" font-size="17">Top view · spacing exaggerated</text>
<text x="779" y="383" text-anchor="middle" fill="#496660">Frequency (GHz)</text>"""
    ]

    def xy(i, value):
        return 503 + 504 * i / 140, 322 - 21 * value

    for v in range(0, 11, 2):
        _, y = xy(0, v)
        parts.append(f'<path d="M503 {y}h504" stroke="#cbdad7"/>')
        parts.append(f'<text x="489" y="{y + 6}" text-anchor="end" fill="#496660">{v}%</text>')
    for i in (0, 20, 60, 100, 140):
        x, _ = xy(i, 0)
        label = f"{FREQUENCIES[i] / 1e9:g}"
        parts.append(f'<text x="{x}" y="350" text-anchor="middle" fill="#496660">{label}</text>')

    cases = [
        ("partial-4", "0.27", "#efba72", "#aa520f", 140, 28),
        ("partial-4-wide", "0.67", "#72ddc6", "#047268", 260, 55),
    ]
    for name, gap, copper, color, top, offset in cases:
        a = next_percent(DATA / f"{name}.s4p")
        b = next_percent(DATA / f"reference/{name}-fdtd.s4p")
        path = " ".join(f"{x:.2f},{y:.2f}" for x, y in (xy(i, v) for i, v in enumerate(a)))
        parts.append(f'<polyline fill="none" stroke="{color}" stroke-width="4" points="{path}"/>')
        for i in range(0, 141, 10):
            x, y = xy(i, b[i])
            parts.append(
                f'<circle cx="{x}" cy="{y:.2f}" r="4.8" fill="white" stroke="{color}" stroke-width="2.4"/>'
            )
        _, end = xy(140, a[-1])
        bottom = top + offset
        parts.append(f'''<g fill="{copper}">
<text x="32" y="{top - 21}" font-weight="700">{gap} mm gap</text>
<path d="M137 {top}h136" stroke="{copper}" stroke-width="12"/>
<path d="M52 {bottom}h307" stroke="{copper}" stroke-width="8"/>
<path d="M205 {top + 6}V{bottom - 4}" stroke="white" stroke-width="2"/>
<path d="M198 {top + 6}h14 M198 {bottom - 4}h14" stroke="white" stroke-width="2"/>
<g stroke="{copper}" fill="#102f32" stroke-width="6">
<circle cx="137" cy="{top}" r="10"/><circle cx="273" cy="{top}" r="10"/>
<circle cx="52" cy="{bottom}" r="10"/><circle cx="359" cy="{bottom}" r="10"/>
</g></g>
<text x="1024" y="{end + 4:.2f}" font-weight="700" fill="{color}">{gap} mm</text>''')
    parts.append("</g></svg>")
    return "\n".join(parts) + "\n"


if __name__ == "__main__":
    FIGURE.write_text(render(), encoding="utf-8", newline="\n")
