# SPDX-License-Identifier: BSD-3-Clause
# Copyright (c) 2026 RotorDyn Studio contributors
"""Writes the SVG icons of the RotorDyn workbench (simple line drawings, 64 x 64).

usage: python make_icons.py      -> icons/*.svg
"""
import os

HERE = os.path.dirname(os.path.abspath(__file__))
OUT = os.path.join(HERE, "icons")

HEAD = ('<svg xmlns="http://www.w3.org/2000/svg" width="64" height="64" viewBox="0 0 64 64">\n'
        '<g fill="none" stroke-linecap="round" stroke-linejoin="round">\n')
TAIL = '</g>\n</svg>\n'

BLUE, DARK, RED, GREEN, GREY, ORANGE = "#1f5fa8", "#222222", "#c0392b", "#2e8b57", "#888888", "#e08a1e"


def shaft(y=32, c=BLUE):
    """Stepped shaft with a disk, side view."""
    return (f'<path d="M6 {y-5} H22 V{y-16} H30 V{y-5} H58 V{y+5} H30 V{y+16} H22 V{y+5} H6 Z" '
            f'stroke="{c}" stroke-width="3" fill="#cfe0f5"/>\n'
            f'<path d="M3 {y} H61" stroke="{DARK}" stroke-width="1.5" stroke-dasharray="4 3"/>\n')


def spring(x, y0, y1, c=DARK, w=6):
    n = 6
    pts = [f"{x},{y0}"]
    for k in range(n):
        yy = y0 + (y1 - y0) * (k + 0.5) / n
        pts.append(f"{x + (w if k % 2 == 0 else -w)},{yy:.1f}")
    pts.append(f"{x},{y1}")
    return f'<polyline points="{" ".join(pts)}" stroke="{c}" stroke-width="2.5"/>\n'


def ground(x, y, c=DARK):
    s = f'<path d="M{x-10} {y} H{x+10}" stroke="{c}" stroke-width="3"/>\n'
    for k in range(-8, 9, 6):
        s += f'<path d="M{x+k} {y} l-4 5" stroke="{c}" stroke-width="1.5"/>\n'
    return s


def pencil():
    return (f'<path d="M40 56 L58 38 L62 42 L44 60 Z" stroke="{ORANGE}" stroke-width="2.5" fill="#fbe3c0"/>\n'
            f'<path d="M40 56 L38 62 L44 60" stroke="{ORANGE}" stroke-width="2.5"/>\n')


ICONS = {
    "RotorDynWorkbench": shaft() + f'<circle cx="26" cy="32" r="22" stroke="{RED}" stroke-width="2.5" '
                                   f'stroke-dasharray="6 4"/>\n',
    "Rotor": shaft() + pencil(),
    "Casing": (f'<rect x="6" y="10" width="52" height="8" stroke="{GREY}" stroke-width="3" fill="#e2e2e2"/>\n'
               f'<rect x="6" y="46" width="52" height="8" stroke="{GREY}" stroke-width="3" fill="#e2e2e2"/>\n'
               f'<path d="M3 32 H61" stroke="{DARK}" stroke-width="1.5" stroke-dasharray="4 3"/>\n' + pencil()),
    "Disk": (f'<rect x="26" y="6" width="12" height="52" rx="2" stroke="{BLUE}" stroke-width="3" fill="#cfe0f5"/>\n'
             f'<path d="M3 32 H61" stroke="{DARK}" stroke-width="2"/>\n'),
    "BearingSupport": (f'<path d="M4 32 H60" stroke="{BLUE}" stroke-width="5"/>\n'
                       f'<circle cx="32" cy="32" r="9" stroke="{DARK}" stroke-width="2.5"/>\n'
                       + spring(32, 41, 56) + f'<path d="M18 8 H46" stroke="{DARK}" stroke-width="3"/>\n'
                       + spring(32, 9, 23)),
    "StrutFrame": (f'<circle cx="32" cy="32" r="26" stroke="{GREY}" stroke-width="4"/>\n'
                   f'<circle cx="32" cy="32" r="8" stroke="{DARK}" stroke-width="3"/>\n'
                   + "".join(f'<path d="M{32 + 8 * c:.1f} {32 + 8 * s:.1f} L{32 + 26 * c:.1f} {32 + 26 * s:.1f}" '
                             f'stroke="{GREEN}" stroke-width="3"/>\n'
                             for c, s in ((1, 0), (0.5, 0.866), (-0.5, 0.866), (-1, 0), (-0.5, -0.866),
                                          (0.5, -0.866)))),
    "MountLink": (f'<rect x="6" y="6" width="52" height="10" stroke="{GREY}" stroke-width="3" fill="#e2e2e2"/>\n'
                  + spring(32, 16, 50) + ground(32, 52)),
    "Unbalance": (f'<circle cx="32" cy="32" r="22" stroke="{BLUE}" stroke-width="3" fill="#cfe0f5"/>\n'
                  f'<circle cx="44" cy="20" r="6" fill="{RED}" stroke="{RED}"/>\n'
                  f'<path d="M32 32 L44 20" stroke="{DARK}" stroke-width="2"/>\n'
                  f'<path d="M50 8 L58 2 M58 2 L52 2 M58 2 L57 8" stroke="{RED}" stroke-width="2"/>\n'),
    "Sensor": (f'<path d="M4 44 H60" stroke="{BLUE}" stroke-width="6"/>\n'
               f'<rect x="24" y="8" width="16" height="22" rx="3" stroke="{DARK}" stroke-width="3" fill="#ffe9a8"/>\n'
               f'<path d="M32 30 V40" stroke="{RED}" stroke-width="3"/>\n'),
    "ImportStep": (f'<path d="M10 6 H40 L52 18 V58 H10 Z" stroke="{DARK}" stroke-width="3" fill="#ffffff"/>\n'
                   f'<text x="14" y="44" font-family="sans-serif" font-size="14" fill="{BLUE}" '
                   f'stroke="none" font-weight="bold">STEP</text>\n'),
    "Convert": (f'<rect x="4" y="18" width="20" height="28" stroke="{GREY}" stroke-width="3" fill="#e2e2e2"/>\n'
                f'<path d="M28 32 H40 M34 26 L40 32 L34 38" stroke="{RED}" stroke-width="3"/>\n'
                + spring(52, 12, 52)),
    "BuildModel": (f'<path d="M4 32 H60" stroke="{BLUE}" stroke-width="2"/>\n'
                   + "".join(f'<circle cx="{x}" cy="32" r="3.5" fill="{BLUE}" stroke="{BLUE}"/>\n'
                             for x in range(6, 62, 9))
                   + f'<rect x="20" y="14" width="8" height="36" stroke="{RED}" stroke-width="2.5"/>\n'),
    "Campbell": (f'<path d="M6 58 V6 M6 58 H60" stroke="{DARK}" stroke-width="2.5"/>\n'
                 f'<path d="M6 58 L58 8" stroke="{RED}" stroke-width="2.5" stroke-dasharray="5 3"/>\n'
                 f'<path d="M6 40 C20 38 40 34 60 30" stroke="{BLUE}" stroke-width="3"/>\n'
                 f'<path d="M6 40 C20 42 40 46 60 50" stroke="{BLUE}" stroke-width="3" stroke-dasharray="4 3"/>\n'
                 f'<path d="M6 20 C20 18 40 14 60 12" stroke="{GREEN}" stroke-width="3"/>\n'),
    "Unbalance_resp": (f'<path d="M6 58 V6 M6 58 H60" stroke="{DARK}" stroke-width="2.5"/>\n'
                       f'<path d="M6 54 C16 52 20 44 24 14 C28 44 32 50 40 46 C44 44 46 30 48 26 C50 34 54 46 60 48"'
                       f' stroke="{BLUE}" stroke-width="3"/>\n'),
    "FRF": (f'<path d="M6 30 V4 M6 30 H60 M6 60 V36 M6 60 H60" stroke="{DARK}" stroke-width="2"/>\n'
            f'<path d="M6 26 C18 24 22 8 26 6 C30 8 34 24 60 26" stroke="{BLUE}" stroke-width="3"/>\n'
            f'<path d="M6 40 C18 40 22 44 26 48 C30 52 34 56 60 56" stroke="{GREEN}" stroke-width="3"/>\n'),
    "ModeShape": (f'<path d="M4 32 H60" stroke="{GREY}" stroke-width="1.5" stroke-dasharray="4 3"/>\n'
                  f'<path d="M4 32 C16 10 26 10 32 32 C38 54 48 54 60 32" stroke="{RED}" stroke-width="3.5"/>\n'
                  f'<path d="M4 32 C16 54 26 54 32 32 C38 10 48 10 60 32" stroke="{BLUE}" stroke-width="2" '
                  f'stroke-dasharray="4 3"/>\n'),
    "Export": (f'<path d="M10 6 H40 L52 18 V58 H10 Z" stroke="{DARK}" stroke-width="3" fill="#ffffff"/>\n'
               f'<path d="M20 36 H44 M36 28 L44 36 L36 44" stroke="{GREEN}" stroke-width="3"/>\n'),
    "Example": shaft(y=38) + (f'<text x="6" y="16" font-family="sans-serif" font-size="14" fill="{RED}" '
                              f'stroke="none" font-weight="bold">F404</text>\n'),
    "ClearOverlay": (f'<path d="M4 32 H60" stroke="{BLUE}" stroke-width="3"/>\n'
                     f'<path d="M14 14 L50 50 M50 14 L14 50" stroke="{RED}" stroke-width="4"/>\n'),
    "Model": (f'<rect x="6" y="10" width="52" height="44" rx="4" stroke="{DARK}" stroke-width="2.5" '
              f'fill="#f4f4f4"/>\n' + shaft(y=32)),
}


def main():
    os.makedirs(OUT, exist_ok=True)
    for name, body in ICONS.items():
        with open(os.path.join(OUT, name + ".svg"), "w", encoding="utf-8") as fh:
            fh.write(HEAD + body + TAIL)
    print("wrote %d icons to %s" % (len(ICONS), OUT))


if __name__ == "__main__":
    main()
