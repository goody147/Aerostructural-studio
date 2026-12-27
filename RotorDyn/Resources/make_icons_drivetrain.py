# SPDX-License-Identifier: BSD-3-Clause
# Copyright (c) 2026 RotorDyn Studio contributors
"""Writes the SVG icons of the drive-train objects and of the multibody commands (same style as make_icons.py; only the
new icons are written, the existing ones are left as they are).

usage: python make_icons_drivetrain.py      -> icons/<new>.svg
"""
import math
import os

from make_icons import BLUE, DARK, GREEN, GREY, HEAD, ORANGE, OUT, RED, TAIL, shaft


def gear(cx, cy, r, n, c=DARK, fill="#e8e8e8", sw=2.5):
    """toothed wheel outline (n teeth) with a hub circle"""
    pts = []
    for k in range(4 * n):
        a = 2 * math.pi * k / (4 * n)
        rr = r if (k % 4) in (0, 1) else 0.8 * r
        pts.append("%.1f,%.1f" % (cx + rr * math.cos(a), cy + rr * math.sin(a)))
    return (f'<polygon points="{" ".join(pts)}" stroke="{c}" stroke-width="{sw}" fill="{fill}"/>\n'
            f'<circle cx="{cx}" cy="{cy}" r="{0.25 * r:.1f}" stroke="{c}" stroke-width="2"/>\n')


def blade(cx, cy, ang, L, c=BLUE):
    a = math.radians(ang)
    ux, uy = math.cos(a), math.sin(a)
    nx, ny = -uy, ux
    p = [(cx + 4 * ux + 3 * nx, cy + 4 * uy + 3 * ny), (cx + 0.55 * L * ux + 6 * nx, cy + 0.55 * L * uy + 6 * ny),
         (cx + L * ux + 2 * nx, cy + L * uy + 2 * ny), (cx + L * ux - 2 * nx, cy + L * uy - 2 * ny),
         (cx + 0.5 * L * ux - 4 * nx, cy + 0.5 * L * uy - 4 * ny), (cx + 4 * ux - 3 * nx, cy + 4 * uy - 3 * ny)]
    return f'<polygon points="{" ".join("%.1f,%.1f" % q for q in p)}" stroke="{c}" stroke-width="2" fill="#cfe0f5"/>\n'


ICONS = {
    "Shaft": (f'<rect x="8" y="26" width="48" height="12" rx="2" stroke="{BLUE}" stroke-width="3" fill="#cfe0f5"/>\n'
              f'<rect x="24" y="12" width="10" height="40" rx="2" stroke="{BLUE}" stroke-width="3" fill="#cfe0f5"/>\n'
              f'<path d="M3 32 H61" stroke="{DARK}" stroke-width="1.5" stroke-dasharray="4 3"/>\n'),
    "GearPair": gear(22, 36, 16, 10) + gear(46, 22, 11, 7, c=BLUE, fill="#cfe0f5"),
    "Engine": (f'<rect x="10" y="16" width="34" height="32" rx="3" stroke="{GREY}" stroke-width="3" fill="#ececec"/>\n'
               f'<path d="M44 22 L56 26 V38 L44 42" stroke="{GREY}" stroke-width="3" fill="#ececec"/>\n'
               f'<path d="M4 32 H10 M56 32 H62" stroke="{DARK}" stroke-width="3"/>\n'
               f'<path d="M18 24 Q24 32 18 40 M26 24 Q32 32 26 40 M34 24 Q40 32 34 40" stroke="{ORANGE}" '
               f'stroke-width="2.5"/>\n'),
    "Propeller": blade(32, 32, -90, 28) + blade(32, 32, 30, 28) + blade(32, 32, 150, 28) +
                 f'<circle cx="32" cy="32" r="6" stroke="{DARK}" stroke-width="2.5" fill="#ffffff"/>\n',
    "Governor": (f'<circle cx="32" cy="34" r="22" stroke="{DARK}" stroke-width="2.5" fill="#ffffff"/>\n'
                 f'<path d="M14 34 A18 18 0 0 1 50 34" stroke="{GREY}" stroke-width="2"/>\n'
                 f'<path d="M32 34 L44 20" stroke="{RED}" stroke-width="3.5"/>\n'
                 f'<circle cx="32" cy="34" r="3" stroke="{DARK}" stroke-width="2" fill="{DARK}"/>\n'
                 f'<path d="M8 58 H56" stroke="{GREEN}" stroke-width="3"/>\n'),
    "Flight": (f'<path d="M6 36 L30 30 L44 10 L50 10 L42 30 L56 28 L60 32 L56 36 L42 34 L50 54 L44 54 L30 34 L6 30 Z" '
               f'stroke="{BLUE}" stroke-width="2.5" fill="#cfe0f5"/>\n'
               f'<path d="M4 50 H22 M4 58 H30" stroke="{GREY}" stroke-width="2"/>\n'),
    "Multibody": (gear(20, 42, 12, 8) + f'<path d="M30 42 H60" stroke="{BLUE}" stroke-width="4"/>\n'
              f'<path d="M6 22 C14 6 22 6 28 22 C34 38 42 38 50 22 C54 14 58 12 60 14" stroke="{RED}" '
              f'stroke-width="3"/>\n'),
    "Settings": (gear(32, 32, 22, 8, c=DARK, fill="#f0f0f0") +
                 f'<circle cx="32" cy="32" r="8" stroke="{BLUE}" stroke-width="3" fill="#cfe0f5"/>\n'),
    "ExampleTurboprop": (blade(18, 32, -90, 22) + blade(18, 32, 30, 16) + blade(18, 32, 150, 16) +
                         f'<rect x="28" y="22" width="30" height="20" rx="3" stroke="{GREY}" stroke-width="3" '
                         f'fill="#ececec"/>\n'),
    "ExampleGear": gear(22, 36, 16, 10) + gear(46, 22, 11, 7, c=RED, fill="#f5d0cc"),
    "ExampleF404Engine": shaft(y=40) + (f'<rect x="38" y="6" width="22" height="16" rx="2" stroke="{GREY}" '
                                        f'stroke-width="3" fill="#ececec"/>\n'
                                        f'<path d="M49 22 V30" stroke="{ORANGE}" stroke-width="3"/>\n'),
}


def main():
    os.makedirs(OUT, exist_ok=True)
    for name, body in ICONS.items():
        with open(os.path.join(OUT, name + ".svg"), "w", encoding="utf-8") as fh:
            fh.write(HEAD + body + TAIL)
    print("wrote %d icons to %s" % (len(ICONS), OUT))


if __name__ == "__main__":
    main()
