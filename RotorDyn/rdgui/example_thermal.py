# SPDX-License-Identifier: BSD-3-Clause
# Copyright (c) 2026 RotorDyn Studio contributors
"""Thermal cases of the example engines: gas-generator rotor of the T700-class engine and shaft of the P400-class micro
turbojet (no FreeCAD). The outlines, films, temperatures and clearances are inferred or assumed; none of the inputs is
a measurement of the engine. The two cases show what the study gives for a rotor inside a casing.
"""
from __future__ import annotations

from .thermalcase import default_case, default_cavity, default_region


def t700_case(body="GG") -> dict:
    """Gas-generator rotor of the T700-class model in its casings: compressor and turbine stand in open gas paths, the
    shaft between them in a closed annulus; the bore of the compressor drum exchanges radiation."""
    casing = dict(eps_rotor=0.55, eps_casing=0.55, casing_wall=0.003, casing_k=15.0, casing_rho_c=4.0e6,
                  casing_capacity_factor=3.0,           # casing with blading, flanges and accessories
                  casing_ratio=0.8, h_amb=9.0)
    wide = dict(eps=[0.30, 0.80], h_amb=[3.0, 15.0], casing_ratio=[0.6, 1.0])
    c = default_case(body)
    for name, x0, x1, di, do, situation in (("C compressor", None, 0.500, 0.105, 0.200, "open_gas_path"),
                                            ("M mid shaft", 0.500, 0.690, 0.058, 0.180, "sealed_annulus"),
                                            ("T turbine", 0.690, None, 0.130, 0.230, "open_gas_path")):
        bands = dict(wide)
        extra = {}
        if situation == "open_gas_path":                # share of the draft unknown: its whole range
            bands["draft"] = [0.0, 1.0]
            extra = dict(draft=0.5, draft_gain=1.5)
        c["regions"].append(default_region(situation, name=name, x0=x0, x1=x1, rotor_d=di, casing_d=do, bands=bands,
                                           **casing, **extra))
    c["cavities"].append(default_cavity(name="compressor drum", x0=0.2214, x1=0.4734, eps=0.55))
    c["state"] = dict(table=[[0.136, 80.0], [0.222, 120.0], [0.480, 380.0], [0.560, 480.0], [0.700, 650.0],
                             [0.781, 650.0]], T_amb=30.0)
    # disks of the rotor: impeller (with the solid block behind it) and the two turbine disks
    c["core_radius"] = [[0.473426, 0.482880, 0.047596], [0.482880, 0.500158, 0.029340],
                        [0.695758, 0.715318, 0.034882], [0.750200, 0.769760, 0.034882]]
    c["clearances"] = [[0.2247, 0.40e-3, "stage 1 tip (assumed)"], [0.4790, 0.50e-3, "impeller (assumed)"],
                       [0.7600, 0.60e-3, "turbine 2 tip (assumed)"]]
    c["settings"].update(t_end=3 * 3600.0, dt=30.0, out_every=2, h=0.006, rpm0=500.0, rpm_step=250.0)
    return c


def p400_case(body="ROT") -> dict:
    """Shaft of the P400-class micro turbojet inside its shaft tunnel."""
    c = default_case(body)
    c["regions"].append(default_region("sealed_annulus", name="shaft tunnel", x0=0.1477, x1=0.2547, casing_d=0.030,
                                       eps_rotor=0.6, eps_casing=0.6, casing_wall=0.002, casing_k=45.0,
                                       casing_rho_c=7850.0 * 500.0, casing_capacity_factor=1.0, casing_ratio=0.9,
                                       h_amb=10.0, casing_still_air=False))
    c["state"] = dict(table=[[0.0752, 60.0], [0.1477, 90.0], [0.2547, 250.0], [0.2968, 450.0]], T_amb=20.0)
    c["clearances"] = [[0.1016, 0.20e-3, "impeller (assumed)"], [0.2744, 0.30e-3, "turbine wheel (assumed)"]]
    c["settings"].update(t_end=3600.0, dt=10.0, out_every=3, h=0.003, rpm0=2000.0, rpm_step=500.0)
    return c
