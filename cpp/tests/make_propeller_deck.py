# SPDX-License-Identifier: BSD-3-Clause
# Copyright (c) 2026 RotorDyn Studio contributors
#
# make_propeller_deck.py - input deck of the MQ-9A-class propeller v2 (tests/data/mq9_prop_v2, inferred data) at the
# 25,000 ft trim point of ref_propeller_bem.py: three flexible blades of 4 beams each in a frame turning with the
# propeller, roots clamped at the pitch of 0.75 R, the aerodynamic stations and band thickness ratios of the reference,
# annulus inflow. The section of each beam is that of the propeller file at the beam center, with the inertia turned by
# the twist there. The test t_aero builds the same model in code and compares the two.
#
# The turboprop examples (examples/tpe331_*.rdk) contain the propeller that the functions below write.
#
#   python make_propeller_deck.py [output deck]     (default: decks/propeller.rdk beside this script)
import json
import math
import os
import sys

import numpy as np

import ref_propeller_bem as R

HERE = os.path.dirname(os.path.abspath(__file__))
NEL = 4


def g(x):
    return "%.17g" % x


def model():
    with open(os.path.join(R.DATA, "prop_v2.json")) as f:
        return json.load(f)


def sections(m, L):
    """@SECTION_DEFINITION: section of each beam at its center radius, inertia turned by the twist there"""
    rows = m["sections"]["rows"]
    s = np.array([x["s"] for x in rows])
    geo = m["geometry"]
    L += ["! section of each blade beam at its center radius; the mass matrix holds the section inertia turned by the",
          "! twist (relative to 0.75 R) at that radius"]
    L.append("@SECTION_DEFINITION {")
    Le = (m["R"] - m["r_root"]) / NEL
    for j in range(NEL):
        rc = m["r_root"] + (j + 0.5) * Le
        v = {key: float(np.interp(rc, s, [x[key] for x in rows])) for key in
             ("EA", "GA", "EI2", "EI3", "GJ", "m", "i11", "i22", "i33")}
        tw = float(np.interp(rc, geo["r"], geo["twist_deg_rel_75"])) * math.pi / 180.0
        c, sn = math.cos(tw), math.sin(tw)
        Rx = np.array([[1.0, 0.0, 0.0], [0.0, c, -sn], [0.0, sn, c]])
        J = Rx @ np.diag([v["i11"], v["i22"], v["i33"]]) @ Rx.T
        M = np.zeros((6, 6))
        M[:3, :3] = v["m"] * np.eye(3)
        M[3:, 3:] = J
        upper = [M[i, jj] for i in range(6) for jj in range(i, 6)]
        L.append("    @SECTION_NAME {S%d} {   ! r = %.4f m" % (j + 1, rc))
        L.append("        @AXIAL_STIFFNESS {%s} @SHEAR_STIFFNESS {%s, %s}" % (g(v["EA"]), g(v["GA"]), g(v["GA"])))
        L.append("        @TORSIONAL_STIFFNESS {%s} @BENDING_STIFFNESS {%s, %s}" %
                 (g(v["GJ"]), g(v["EI2"]), g(v["EI3"])))
        L.append("        @MASS_MATRIX {%s}" % ", ".join(g(x) for x in upper))
        L.append("    }")
    L.append("}")


def blades(L, theta, fixed_root, comment_nodes):
    """@NODE_DEFINITION and @BEAM_DEFINITION of the three blades; section axis 2 at the pitch parameter theta"""
    L.append(comment_nodes)
    L.append("@NODE_DEFINITION {")
    for b in range(3):
        psi = "2 * PI * %d / 3" % b
        for j in range(NEL + 1):
            rad = "R_ROOT + %d * LE" % j
            name = "B%d_N%d" % (b + 1, j)
            fixed = " @FIXED {YES}" if (j == 0 and fixed_root) else ""
            L.append("    @NODE_NAME {%s} { @POSITION {0, (%s) * cos(%s), (%s) * sin(%s)}%s }"
                     % (name, rad, psi, rad, psi, fixed))
    L.append("}")
    L.append("! section axis 2 along the chord at the pitch of 0.75 R: cos(%s) e_rot + sin(%s) e_x" % (theta, theta))
    L.append("@BEAM_DEFINITION {")
    for b in range(3):
        psi = "2 * PI * %d / 3" % b
        for j in range(NEL):
            L.append("    @BEAM_NAME {B%d_%d} { @NODES {B%d_N%d, B%d_N%d} @NUMBER_OF_ELEMENTS {1} @SECTION_NAME {S%d}"
                     % (b + 1, j + 1, b + 1, j, b + 1, j + 1, j + 1))
            L.append("        @ORIENTATION {sin(%s), -cos(%s) * sin(%s), cos(%s) * cos(%s)} }"
                     % (theta, theta, psi, theta, psi))
    L.append("}")


def airfoil(L, c81_dir):
    L.append("@AIRFOIL_DEFINITION {")
    L.append("    @AIRFOIL_NAME {NACA16} {")
    f = ["%s/naca16_%s.c81" % (c81_dir, t) for t in ("306", "309", "312", "315", "321")]
    L.append("        @FILES {%s, %s," % (f[0], f[1]))
    L.append("                %s, %s," % (f[2], f[3]))
    L.append("                %s}" % f[4])
    L.append("        @THICKNESS_RATIOS {6, 9, 12, 15, 21}")
    L.append("    }")
    L.append("}")


def rotor(m, L, extra):
    """@ROTOR_DEFINITION of PROP (annulus inflow); extra: lines after the airfoil (pitch, governor, hub)"""
    rr, ww = R.stations(m)
    e = np.linspace(m["r_root"], m["R"], 9)
    k = np.clip(np.searchsorted(e, rr, side="right") - 1, 0, 7)
    tcb = R.geom(m, 0.5 * (e[k] + e[k + 1]))[2]
    geo = m["geometry"]
    L.append("! stations: 2 Gauss points in each third of 4 equal blade elements; thickness ratio of 8 equal bands")
    L.append("@ROTOR_DEFINITION {")
    L.append("    @ROTOR_NAME {PROP} {")
    for b in range(3):
        L.append("        @BLADE {%s}" % ", ".join("B%d_%d" % (b + 1, j + 1) for j in range(NEL)))
    L.append("        @AXIS {1, 0, 0} @RADIUS {R_TIP} @ROOT_RADIUS {R_ROOT}")
    L.append("        @AIR_DENSITY {RHO} @SPEED_OF_SOUND {A_SOUND} @AIR_VELOCITY {-V, 0, 0}")
    L.append("        @INFLOW {ANNULUS} @TIP_LOSS {YES} @SWIRL {YES}")
    L.append("        @AIRFOIL_NAME {NACA16}")
    for ln in extra:
        L.append("        " + ln)

    def block(key, vals, per=4):
        L.append("        @%s {" % key)
        for i in range(0, len(vals), per):
            L.append("            " + ", ".join(vals[i:i + per]) + ("," if i + per < len(vals) else ""))
        L.append("        }")
    block("STATIONS", [g(x) for x in rr])
    block("WEIGHTS", [g(x) for x in ww])
    block("STATION_THICKNESS_RATIOS", [g(x) for x in tcb])
    block("CHORD", ["%s, %s" % (g(a), g(c)) for a, c in zip(geo["r"], geo["chord"])], 2)
    block("TWIST", ["%s, %s * DEG" % (g(a), g(t)) for a, t in zip(geo["r"], geo["twist_deg_rel_75"])], 2)
    L.append("    }")
    L.append("}")


def main():
    path = sys.argv[1] if len(sys.argv) > 1 else os.path.join(HERE, "decks", "propeller.rdk")
    m = model()
    L = []
    L += ["! propeller.rdk - MQ-9A-class propeller v2 (inferred public data, see tests/data/mq9_prop_v2/NOTICE.md) at",
          "! 25,000 ft ISA, 160 KEAS, 1,591 rpm and 38.374 deg at 0.75 R: three flexible blades in a frame turning "
          "with",
          "! the propeller, annulus inflow with swirl and Prandtl tip factor. Written by make_propeller_deck.py."]
    L.append("@PARAMETERS {")
    for name, val in (("RPM_PROP", "1591"), ("OMEGA", "RPM_PROP * RPM"), ("THETA75", "38.374 * DEG"),
                      ("V", g(R.V)), ("RHO", g(R.RHO)), ("A_SOUND", g(R.A_SOUND)), ("R_TIP", g(m["R"])),
                      ("R_ROOT", g(m["r_root"])), ("LE", "(R_TIP - R_ROOT) / %d" % NEL)):
        L.append("    @%s {%s}" % (name, val))
    L.append("}")
    L.append("@ENVIRONMENT { @FRAME_ANGULAR_VELOCITY {OMEGA, 0, 0} }")
    L.append("")
    sections(m, L)
    L.append("")
    blades(L, "THETA75", True,
           "! blade b along (0, cos psi_b, sin psi_b), psi_b = 2 pi b / 3; root nodes clamped in the turning frame")
    L.append("")
    airfoil(L, "../data/mq9_prop_v2/c81")
    rotor(m, L, [])
    L.append("")
    L.append("@SENSOR_DEFINITION {")
    L.append("    @SENSOR_NAME {PROP} { @SENSOR_TYPE {ROTOR} @OBJECT_NAME {PROP} }")
    L.append("    @SENSOR_NAME {ST12} { @SENSOR_TYPE {ROTOR_STATION} @OBJECT_NAME {PROP} @STATION {12} }")
    L.append("    @SENSOR_NAME {ST24B3} { @SENSOR_TYPE {ROTOR_STATION} @OBJECT_NAME {PROP} @STATION {24} @BLADE {3} }")
    L.append("    @SENSOR_NAME {TIP} { @SENSOR_TYPE {DISPLACEMENT} @OBJECT_NAME {B1_N4} }")
    L.append("}")
    L.append("@ANALYSIS_DEFINITION {")
    L.append("    @ANALYSIS_NAME {STEADY} { @ANALYSIS_TYPE {STATIC} @RELATIVE_TOLERANCE {1e-12} }")
    L.append("    @ANALYSIS_NAME {MODES} { @ANALYSIS_TYPE {MODES} @NUMBER_OF_MODES {12} @MODE_SHAPES {6} }")
    L.append("}")
    with open(path, "w", newline="\n") as f:
        f.write("\n".join(L) + "\n")
    print("wrote", path)


if __name__ == "__main__":
    main()
