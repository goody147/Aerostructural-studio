# MQ-9A-class propeller: origin of the data

The propeller is inferred model data and not manufacturer data.

- Planform, twist, thickness and structure: a design of this project for minimum induced loss (Adkins and Liebeck) at an
  inferred flight point of the MQ-9A class.
- Section tables `c81/naca16_3xx.c81`: digitized from public NACA reports. TN 1546 gives the 16-series sections at Mach
  numbers from 0.3 to 0.8, TN 3607 the drag of the 64A206 section up to a Mach number of 0.97, and TN 2881 the thickness
  distribution. Entries outside the tested range are extrapolated: compressibility correction by the Glauert rule,
  constant values beyond the last tested Mach number, and a blend to a flat plate after the stall.
