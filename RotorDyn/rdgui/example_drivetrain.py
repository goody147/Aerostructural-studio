# SPDX-License-Identifier: BSD-3-Clause
# Copyright (c) 2026 RotorDyn Studio contributors
"""Example documents with a drive train for the multibody analysis (FreeCAD App only, run headless or in the GUI).

    build_turboprop(path)   TPE331-class engine with inferred data -> rigid 26.2287 gearbox -> hub -> MQ-9A-class
                            propeller (inferred planform, public NACA 16-3xx tables) with a pitch governor; 25,000 ft,
                            160 KEAS
    build_gear_pair(path)   two shaft bodies on rigid bearings and a spur gear pair (base radii 30 and 50 mm, mesh
                            stiffness 2e8 N/m), whose torsional frequency has the closed form gear_pair_frequency()
    build_f404_engine(path) the three-bearing test model of example_f404 with the TPE331-class engine as a drive: a
                            spool of its own with a ratio of 3.5 and a quill shaft to the station of the low-pressure
                            turbine, and a dynamometer
"""
from __future__ import annotations

import math

from . import factory as F

GEAR = 26.2287                    # 41,730 rpm of the spool / 1,591 rpm of the propeller
J_SPOOL = 0.08                    # kg m^2
N_PROP = 1591.0                   # rpm
PITCH = 38.374                    # deg, collective pitch at the start
PITCH_OFFSET = 38.52              # deg, offset of the pitch governor
FUEL = 0.03355307618822754        # kg/s, fuel flow near the equilibrium at this pitch
NOTES_TURBOPROP = (
    "Turboprop drive train in a held airframe at 25,000 ft of the standard atmosphere and 160 KEAS. Engine: "
    "gaspath/data/tpe331qp5.gpe (blade rows inferred from the design point of the cycle and the public compressor map "
    "of NASA CR-120943, not manufacturer data), geared 26.2287:1 to the hub. Propeller: MQ-9A class, a design of this "
    "project with the NACA 16-3xx section tables of NACA TN 1546 and TN 3607. Pitch governor: 0.012 rad per rad/s, "
    "0.05 rad per rad, lag 0.05 s, +-20 deg about the offset.")
# data files of the examples, relative to the root folder of the package (locations.engine_file, propeller_file)
ENGINE_FILE = "gaspath/data/tpe331qp5.gpe"
PROP_FILE = "RotorDyn/Resources/propellers/mq9_prop_v2/prop_v2.json"


def build_turboprop(path=None, name="turboprop_tpe331", inflow="bem"):
    """inflow: 'bem' (momentum balance of the annuli with swirl and the tip loss), 'uniform' (one induced velocity over
    the disk), 'dynamic inflow' (finite-state wake) or 'no'."""
    doc = F.example_document(name)
    cont = F.container(doc)
    cont.ModelName = "turboprop_tpe331"
    cont.RpmMax = N_PROP
    cont.Notes = NOTES_TURBOPROP
    fl = F.make_flight(doc, "FLIGHT_25K", Altitude=25000 * 0.3048, SpeedInput="KEAS", KEAS=160.0)
    J = 2.0 + (GEAR * GEAR * J_SPOOL)               # hub with the spool referred to its speed
    hub = F.make_shaft(doc, 0.0, 0.0, 0.0, "HUB", Mass=25.0, Ip=2.0, It=0.5 * J + 1.0, Support="hinge",
                       InitialSpeed="value", InitialRpm=N_PROP, DrawRadius=180.0, DrawLength=250.0)
    gov = F.make_governor(doc, hub, "GOV", Output="pitch", ReferenceRpm=N_PROP, Kp=0.012, Ki=0.05, Lag=0.05,
                          Offset=PITCH_OFFSET, Limits=True, LimitMode="relative to the offset", LimitLow=-20.0,
                          LimitHigh=20.0, LimitAt="output", InitialOutputMode="value", InitialOutput=PITCH,
                          OffsetFromTrim=True)
    F.make_engine(doc, hub, "ENG", EngineFile=ENGINE_FILE, SpoolMode="geared", Ratio=GEAR, SpoolInertia=J_SPOOL,
                  AddReflectedInertia=True, FuelMode="constant", Fuel=FUEL, Flight=fl, DrawX=-850.0, DrawLength=1100.0,
                  DrawDiameter=520.0)
    F.make_propeller(doc, hub, "PROP", ModelFile=PROP_FILE, PitchMode="governor", Pitch=PITCH, Governor=gov, Flight=fl,
                     Inflow=inflow, TableMode="bands", Bands=8, Elements=4, Stations=6, StiffnessFactor=1.0)
    doc.recompute()
    if path:
        doc.saveAs(path)
    return doc


# gear pair: base radii [m], inertias [kg m^2], mesh stiffness [N/m], pressure angle [deg], numbers of teeth
GEARS = dict(rb1=0.030, rb2=0.050, J1=2e-3, J2=8e-3, kn=2e8, alpha=20.0, z1=24, z2=40)


def gear_pair_frequency():
    """Torsional frequency [Hz] of the two gears on their mesh."""
    rb1, rb2, J1, J2, kn = GEARS["rb1"], GEARS["rb2"], GEARS["J1"], GEARS["J2"], GEARS["kn"]
    return math.sqrt(kn * (rb1 ** 2 / J1 + rb2 ** 2 / J2)) / (2 * math.pi)


def build_gear_pair(path=None, name="gear_pair_c1"):
    g = GEARS
    doc = F.example_document(name)
    cont = F.container(doc)
    cont.ModelName = "gear_pair_c1"
    cont.RpmMax = 3000.0
    cont.Notes = ("Spur gear pair on rigid bearings: base radii 30 and 50 mm, inertias 2e-3 and 8e-3 kg m^2, mesh "
                  "stiffness 2e8 N/m; torsional frequency sqrt(k (rb1^2/J1 + rb2^2/J2)) / 2 pi = %.4f Hz"
                  % gear_pair_frequency())
    g1 = F.make_shaft(doc, 0.0, 0.0, 0.0, "PINION", Mass=1.0, Ip=g["J1"], It=g["J1"] / 2, Support="hinge",
                      InitialSpeed="value", InitialRpm=0.0, DrawRadius=10.0, DrawLength=24.0)
    g2 = F.make_shaft(doc, 0.0, 0.0, 0.0, "WHEEL", Mass=1.0, Ip=g["J2"], It=g["J2"] / 2, Support="hinge",
                      InitialSpeed="from gear kinematics", DrawRadius=14.0, DrawLength=24.0)
    F.make_gear_pair(doc, g1, g2, "MESH", RadiusInput="base radii", BaseRadius1=g["rb1"] * 1000.0,
                     BaseRadius2=g["rb2"] * 1000.0, PressureAngle=g["alpha"], Teeth1=g["z1"], Teeth2=g["z2"],
                     StiffnessModel="mean", MeshStiffness=g["kn"], PlaceGear2=True, CentreLineAngle=0.0,
                     FaceWidth=20.0, Module=2.5)
    doc.recompute()
    doc.recompute()
    if path:
        doc.saveAs(path)
    return doc


F404_RATIO = 3.5                  # spool speed / rotor speed
F404_FUEL = 0.07106668896473085   # kg/s, fuel flow of the design point of the engine file
F404_SPOOL_RPM = 41730.0


def build_f404_engine(path=None, name="f404_engine"):
    from . import example_f404
    from . import objects as O
    doc = example_f404.build_document(None, name)
    cont = O.first_of(doc, "RotorDynModel")
    cont.Notes = (cont.Notes + " Drive: TPE331-class engine (gaspath/data/tpe331qp5.gpe, inferred data) with a spool "
                  "of its own, ratio 3.5 and a quill shaft (195 N m/rad and 0.031 N m s/rad at the spool, torsional "
                  "mode near 40 Hz) at the station of the low-pressure turbine (x 0.82 m); dynamometer with a load "
                  "that grows with the square of the speed.")
    rot = O.first_of(doc, "Rotor")
    F.make_engine(doc, rot, "ENG", EngineFile=ENGINE_FILE, TargetX=820.0, SpoolMode="internal", Ratio=F404_RATIO,
                  SpoolInertia=J_SPOOL, Coupling=True, QuillStiffness=195.0, QuillDamping=0.031,
                  QuillTwist="equilibrium at the start", InitialSpoolRpm=F404_SPOOL_RPM, FuelMode="constant",
                  Fuel=F404_FUEL, Dynamometer=True, DrawX=820.0, DrawZ=-260.0, DrawLength=300.0, DrawDiameter=140.0)
    doc.recompute()
    if path:
        doc.saveAs(path)
    return doc
