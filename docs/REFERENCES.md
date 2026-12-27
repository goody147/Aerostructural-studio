# References: methods and software

Literature behind the methods of RotorDyn Studio and the software that it uses. The data sources of each example
(engine reports, data sheets, section tables) are listed in the README of the example folder. Titles, numbers, years
and DOIs were checked against the publisher records (Crossref), the NASA Technical Reports Server (NTRS) and the
official pages named; entries marked [not verified] could not be confirmed there. Entries marked (background) are
standard references for a method of the program; the others are named in the source or in the input description
`cpp/doc/INPUT.md`.

## 1. Rotordynamics finite elements, critical speeds, unbalance

1. Nelson, H. D., and McVaugh, J. M., "The Dynamics of Rotor-Bearing Systems Using Finite Elements," *Journal of
   Engineering for Industry*, Vol. 98, No. 2, 1976, pp. 593-600 (background). https://doi.org/10.1115/1.3438942
2. Nelson, H. D., "A Finite Rotating Shaft Element Using Timoshenko Beam Theory," *Journal of Mechanical Design*,
   Vol. 102, No. 4, 1980, pp. 793-803 (background). https://doi.org/10.1115/1.3254824
3. Cowper, G. R., "The Shear Coefficient in Timoshenko's Beam Theory," *Journal of Applied Mechanics*, Vol. 33,
   No. 2, 1966, pp. 335-340. https://doi.org/10.1115/1.3625046
4. Friswell, M. I., Penny, J. E. T., Garvey, S. D., and Lees, A. W., *Dynamics of Rotating Machines*, Cambridge
   University Press, Cambridge, 2010 (background). https://doi.org/10.1017/CBO9780511780509
5. Vance, J. M., Zeidan, F. Y., and Murphy, B. G., *Machinery Vibration and Rotordynamics*, Wiley, Hoboken, NJ, 2010
   (background; squeeze-film damper chapter). https://doi.org/10.1002/9780470903704
6. ISO 21940-11:2016, *Mechanical vibration - Rotor balancing - Part 11: Procedures and tolerances for rotors with
   rigid behaviour*, International Organization for Standardization, Geneva, 2016 (replaces ISO 1940-1:2003; balance
   quality grade G2.5 of the examples). https://www.iso.org/standard/54074.html

## 2. Flexible multibody dynamics

7. Hodges, D. H., "A Mixed Variational Formulation Based on Exact Intrinsic Equations for Dynamics of Moving Beams,"
   *International Journal of Solids and Structures*, Vol. 26, No. 11, 1990, pp. 1253-1273 (mixed form of the beam
   element). https://doi.org/10.1016/0020-7683(90)90060-9
8. Bauchau, O. A., *Flexible Multibody Dynamics*, Springer, Dordrecht, 2011 (background).
   https://doi.org/10.1007/978-94-007-0335-3
9. Jansen, K. E., Whiting, C. H., and Hulbert, G. M., "A Generalized-alpha Method for Integrating the Filtered
   Navier-Stokes Equations with a Stabilized Finite Element Method," *Computer Methods in Applied Mechanics and
   Engineering*, Vol. 190, Nos. 3-4, 2000, pp. 305-319 (time integration of first-order systems).
   https://doi.org/10.1016/S0045-7825(00)00203-6
10. Arnold, M., and Brüls, O., "Convergence of the Generalized-alpha Scheme for Constrained Mechanical Systems,"
    *Multibody System Dynamics*, Vol. 18, No. 2, 2007, pp. 185-202 (start values of the time integration).
    https://doi.org/10.1007/s11044-007-9084-0

## 3. Model reduction and time integration of the lateral model

11. Guyan, R. J., "Reduction of Stiffness and Mass Matrices," *AIAA Journal*, Vol. 3, No. 2, 1965, p. 380 (static
    condensation of the support FEM models). https://doi.org/10.2514/3.2874
12. Craig, R. R., Jr., and Bampton, M. C. C., "Coupling of Substructures for Dynamic Analyses," *AIAA Journal*,
    Vol. 6, No. 7, 1968, pp. 1313-1319 (fixed-interface modes of the nonlinear run-up).
    https://doi.org/10.2514/3.4741
13. Newmark, N. M., "A Method of Computation for Structural Dynamics," *Journal of the Engineering Mechanics
    Division*, Vol. 85, No. 3, 1959, pp. 67-94. https://doi.org/10.1061/JMCEA3.0000098

## 4. Squeeze-film dampers and contact

14. Zeidan, F. Y., San Andrés, L., and Vance, J. M., "Design and Application of Squeeze Film Dampers in Rotating
    Machinery," *Proceedings of the Twenty-Fifth Turbomachinery Symposium*, Turbomachinery Laboratory, Texas A&M
    University, College Station, TX, 1996 (background) [page numbers not verified].
    https://rotorlab.tamu.edu/TRIBGROUP/TPS%20papers/1996%20TPS%20v25%20SFD%20vance%20zeidan%20LSA.pdf
15. San Andrés, L. A., and Vance, J. M., "Force Coefficients for Open-Ended Squeeze-Film Dampers Executing
    Small-Amplitude Motions About an Off-Center Equilibrium Position," *ASLE Transactions*, Vol. 30, No. 1, 1987,
    pp. 69-76 (background; off-center damper coefficients). https://doi.org/10.1080/05698198708981732
16. Adams, M. L., Padovan, J., and Fertis, D. G., "Engine Dynamic Analysis with General Nonlinear Finite Element
    Codes," NASA CR-187222, University of Akron, 1991 (finite-difference squeeze-film element used to check the
    damper coefficients). https://ntrs.nasa.gov/citations/19920002161
17. Hunt, K. H., and Crossley, F. R. E., "Coefficient of Restitution Interpreted as Damping in Vibroimpact,"
    *Journal of Applied Mechanics*, Vol. 42, No. 2, 1975, pp. 440-445 (bore and rub contact damping).
    https://doi.org/10.1115/1.3423596

## 5. Gear mesh

18. Özgüven, H. N., and Houser, D. R., "Mathematical Models Used in Gear Dynamics - A Review," *Journal of Sound and
    Vibration*, Vol. 121, No. 3, 1988, pp. 383-411 (background). https://doi.org/10.1016/S0022-460X(88)80365-1
19. Kahraman, A., Özgüven, H. N., Houser, D. R., and Zakrajsek, J. J., "Dynamic Analysis of Geared Rotors by Finite
    Elements," NASA TM-102349 (AVSCOM TM-89-C-006), NASA Lewis Research Center, 1990.
    https://ntrs.nasa.gov/citations/19900006970
20. Lin, J., and Parker, R. G., "Analytical Characterization of the Unique Properties of Planetary Gear Free
    Vibration," *Journal of Vibration and Acoustics*, Vol. 121, No. 3, 1999, pp. 316-321 (modes of a planetary set,
    used as a check). https://doi.org/10.1115/1.2893982

## 6. Gas path and atmosphere

21. Walsh, P. P., and Fletcher, P., *Gas Turbine Performance*, 2nd ed., Blackwell Science, Oxford, 2004 (polynomial
    gas properties of the gas-path library). https://doi.org/10.1002/9780470774533
22. Galvas, M. R., "FORTRAN Program for Predicting Off-Design Performance of Centrifugal Compressors," NASA TN
    D-7487, NASA Lewis Research Center, 1973 (loss set of the centrifugal rows).
    https://ntrs.nasa.gov/citations/19740001912
23. Wiesner, F. J., "A Review of Slip Factors for Centrifugal Impellers," *Journal of Engineering for Power*,
    Vol. 89, No. 4, 1967, pp. 558-566. https://doi.org/10.1115/1.3616734
24. Dixon, S. L., and Hall, C. A., *Fluid Mechanics and Thermodynamics of Turbomachinery*, 7th ed.,
    Butterworth-Heinemann (Elsevier), Oxford, 2014 (Soderberg loss correlation of the turbine rows). ISBN
    978-0-12-415954-9.
25. Ballin, M. G., "A High Fidelity Real-Time Simulation of a Small Turboshaft Engine," NASA TM-100991, NASA Ames
    Research Center, 1988. https://ntrs.nasa.gov/citations/19880016994
26. Duyar, A., Gu, Z., and Litt, J. S., "A Simplified Dynamic Model of the T700 Turboshaft Engine," NASA TM-105805
    (AVSCOM TR-92-C-024), NASA Lewis Research Center, 1992. https://ntrs.nasa.gov/citations/19920021654
27. *U.S. Standard Atmosphere, 1976*, NOAA-S/T 76-1562 (NASA TM-X-74335), NOAA, NASA and U.S. Air Force, Washington,
    DC, 1976. https://ntrs.nasa.gov/citations/19770009539

## 7. Propellers, wings and airfoil sections

28. Glauert, H., *The Elements of Aerofoil and Airscrew Theory*, 2nd ed., Cambridge University Press, Cambridge,
    1947 (reissued 1983). https://doi.org/10.1017/CBO9780511574481
29. Leishman, J. G., *Principles of Helicopter Aerodynamics*, 2nd ed., Cambridge University Press, Cambridge, 2006
    ISBN 0-521-85860-7 (blade-element momentum theory with Prandtl's tip-loss factor).
30. Burton, T., Jenkins, N., Sharpe, D., and Bossanyi, E., *Wind Energy Handbook*, 2nd ed., Wiley, Chichester, 2011
    (annulus momentum with swirl). https://doi.org/10.1002/9781119992714
31. Adkins, C. N., and Liebeck, R. H., "Design of Optimum Propellers," *Journal of Propulsion and Power*, Vol. 10,
    No. 5, 1994, pp. 676-682 (design of the example propeller blade). https://doi.org/10.2514/3.23779
32. Peters, D. A., Boyd, D. D., and He, C. J., "Finite-State Induced-Flow Model for Rotors in Hover and Forward
    Flight," *Journal of the American Helicopter Society*, Vol. 34, No. 4, 1989, pp. 5-17 (finite-state wake).
    https://doi.org/10.4050/JAHS.34.5
33. Petot, D., "Modélisation du décrochage dynamique," *La Recherche Aérospatiale*, No. 5, 1989, pp. 60-72 (dynamic
    stall, ONERA model).
34. Adema, N., Kloosterman, M., and Schepers, G., "Development of a Second-Order Dynamic Stall Model," *Wind Energy
    Science*, Vol. 5, No. 2, 2020, pp. 577-590 (dynamic stall, modified Snel model).
    https://doi.org/10.5194/wes-5-577-2020
35. Theodorsen, T., "General Theory of Aerodynamic Instability and the Mechanism of Flutter," NACA Report 496, 1935
    (oscillating airfoil, used as a check). https://ntrs.nasa.gov/citations/19930090935
36. Katz, J., and Plotkin, A., *Low-Speed Aerodynamics*, 2nd ed., Cambridge University Press, Cambridge, 2001
    (straight vortices and lifting lines; background). https://doi.org/10.1017/CBO9780511810329
37. Phillips, W. F., and Snyder, D. O., "Modern Adaptation of Prandtl's Classic Lifting-Line Theory," *Journal of
    Aircraft*, Vol. 37, No. 4, 2000, pp. 662-670 (lifting line with section data; background).
    https://doi.org/10.2514/2.2649
38. Celi, R., "State-Space Representation of Vortex Wakes by the Method of Lines," *Journal of the American
    Helicopter Society*, Vol. 50, No. 2, 2005, pp. 195-205 (motion of the free wake at fixed ages).
    https://doi.org/10.4050/1.3092855
39. Scully, M., "Computation of Helicopter Rotor Wake Geometry and Its Influence on Rotor Harmonic Airloads," Ph.D.
    thesis, Department of Aeronautics and Astronautics, Massachusetts Institute of Technology, Cambridge, MA, 1975
    (velocity in the core of a vortex). http://hdl.handle.net/1721.1/64826
40. Hardin, J. C., "The Velocity Field Induced by a Helical Vortex Filament," *The Physics of Fluids*, Vol. 25,
    No. 11, 1982, pp. 1949-1952 (helical wakes, used as a check). https://doi.org/10.1063/1.863684
41. Munk, M. M., "The Minimum Induced Drag of Aerofoils," NACA Report 121, 1921 (induced drag of lifting lines one
    behind the other, used as a check). https://ntrs.nasa.gov/citations/19800006779

## 8. Numerical methods

42. Stewart, G. W., "A Krylov-Schur Algorithm for Large Eigenproblems," *SIAM Journal on Matrix Analysis and
    Applications*, Vol. 23, No. 3, 2002, pp. 601-614 (sparse eigenvalue solver).
    https://doi.org/10.1137/S0895479800371529
43. Brent, R. P., *Algorithms for Minimization without Derivatives*, Prentice-Hall, Englewood Cliffs, NJ, 1973 (root
    and minimum searches). ISBN 0-13-022335-2.
44. Nakatsukasa, Y., Sète, O., and Trefethen, L. N., "The AAA Algorithm for Rational Approximation," *SIAM Journal on
    Scientific Computing*, Vol. 40, No. 3, 2018, pp. A1494-A1522 (resonance peaks between the speeds of a list).
    https://doi.org/10.1137/16M1106122
45. Bowyer, A., "Computing Dirichlet Tessellations," *The Computer Journal*, Vol. 24, No. 2, 1981, pp. 162-166
    (triangulation of a section). https://doi.org/10.1093/comjnl/24.2.162
46. Watson, D. F., "Computing the n-Dimensional Delaunay Tessellation with Application to Voronoi Polytopes," *The
    Computer Journal*, Vol. 24, No. 2, 1981, pp. 167-172. https://doi.org/10.1093/comjnl/24.2.167
47. Shewchuk, J. R., "Adaptive Precision Floating-Point Arithmetic and Fast Robust Geometric Predicates," *Discrete
    & Computational Geometry*, Vol. 18, No. 3, 1997, pp. 305-363 (tests of the triangulation without rounding).
    https://doi.org/10.1007/PL00009321
48. McKay, M. D., Beckman, R. J., and Conover, W. J., "A Comparison of Three Methods for Selecting Values of Input
    Variables in the Analysis of Output from a Computer Code," *Technometrics*, Vol. 21, No. 2, 1979, pp. 239-245
    (Latin hypercube sample). https://doi.org/10.1080/00401706.1979.10489755

## 9. Software

49. Masarati, P., Morandini, M., and Mantegazza, P., "An Efficient Formulation for General-Purpose
    Multibody/Multiphysics Analysis," *Journal of Computational and Nonlinear Dynamics*, Vol. 9, No. 4, 2014,
    041001. https://doi.org/10.1115/1.4025628 (MBDyn, Politecnico di Milano: https://www.mbdyn.org/; its free format of
    C81 tables is one of the formats that the program reads)
50. Guennebaud, G., Jacob, B., and others, Eigen, C++ template library for linear algebra, version 3.4.0.
    https://eigen.tuxfamily.org/
51. FreeCAD, open-source parametric 3-D modeler, version 1.1.4, The FreeCAD project. https://www.freecad.org/
52. Geuzaine, C., and Remacle, J.-F., "Gmsh: A 3-D Finite Element Mesh Generator with Built-in Pre- and
    Post-Processing Facilities," *International Journal for Numerical Methods in Engineering*, Vol. 79, No. 11,
    2009, pp. 1309-1331. https://doi.org/10.1002/nme.2579
53. Dhondt, G., *The Finite Element Method for Three-Dimensional Thermomechanical Applications*, Wiley, Chichester,
    2004 (CalculiX). https://doi.org/10.1002/0470021217

## 10. Thermal bow after shutdown

The technical document of the thermal-bow model (`docs/thermal_bow.pdf`) states what each entry supplies to the
model.

Natural convection (mean coefficients and their circumferential distribution):

54. Kuehn, T. H., and Goldstein, R. J., "Correlating Equations for Natural Convection Heat Transfer Between
    Horizontal Circular Cylinders," *International Journal of Heat and Mass Transfer*, Vol. 19, No. 10, 1976,
    pp. 1127-1134 (mean exchange of the annulus). https://doi.org/10.1016/0017-9310(76)90145-9
55. Kuehn, T. H., and Goldstein, R. J., "An Experimental and Theoretical Study of Natural Convection in the Annulus
    Between Horizontal Concentric Cylinders," *Journal of Fluid Mechanics*, Vol. 74, No. 4, 1976, pp. 695-719 (local
    values at a diameter ratio of 2.6). https://doi.org/10.1017/S0022112076002012
56. Kuehn, T. H., and Goldstein, R. J., "An Experimental Study of Natural Convection Heat Transfer in Concentric and
    Eccentric Horizontal Cylindrical Annuli," *Journal of Heat Transfer*, Vol. 100, No. 4, 1978, pp. 635-640 (local
    values at a higher Rayleigh number; read in part). https://doi.org/10.1115/1.3450869
57. Kuehn, T. H., and Goldstein, R. J., "Numerical Solution to the Navier-Stokes Equations for Laminar Natural
    Convection About a Horizontal Isothermal Circular Cylinder," *International Journal of Heat and Mass Transfer*,
    Vol. 23, No. 7, 1980, pp. 971-979 (rotor without a casing: h1/h0 -0.37).
    https://doi.org/10.1016/0017-9310(80)90071-X
58. Churchill, S. W., and Chu, H. H. S., "Correlating Equations for Laminar and Turbulent Free Convection from a
    Horizontal Cylinder," *International Journal of Heat and Mass Transfer*, Vol. 18, No. 9, 1975, pp. 1049-1053.
    https://doi.org/10.1016/0017-9310(75)90222-7
59. Morgan, V. T., "The Overall Convective Heat Transfer from Smooth Circular Cylinders," *Advances in Heat
    Transfer*, Vol. 11, 1975, pp. 199-264 (power laws of the horizontal cylinder).
    https://doi.org/10.1016/S0065-2717(08)70075-3

Shutdown cooling of gas-turbine rotors (rigs and models behind the recommended values and their ranges):

60. Fahy, D. D., "On Natural Convection in a Large Civil Gas Turbine," DPhil thesis, University of Oxford, 2020
    (annulus measurements, deposit on the outer wall, radiation, draft share 0.93; Oxford University Research
    Archive).
61. Fahy, D. D., and Ireland, P., "The Effect of Wall Thermal Boundary Condition on Natural Convective Shutdown
    Cooling in a Gas Turbine," *Journal of Turbomachinery*, Vol. 143, No. 11, 2021, 111011 (sealed annulus rig).
    https://doi.org/10.1115/1.4051272
62. Fahy, D. D., and Ireland, P., "Axial Ventilation and Blade Row Effects on Transient Natural Convective Shutdown
    Cooling in a Gas Turbine," *Journal of Turbomachinery*, Vol. 145, No. 11, 2023, 111003 (open end, draft).
    https://doi.org/10.1115/1.4063246
63. Smith, E. O., Neely, A. J., and Butcher, A. P., "Experimental Observations of Thermal Bow Due to Natural
    Convection on a Gas Turbine Compressor Rotor Shaft Analogue," ASME Turbo Expo 2016, Paper GT2016-56800 (steel
    drum cooling in still air). https://doi.org/10.1115/GT2016-56800
64. Pilkington, A., "Numerical Prediction of Natural Convection in Gas Turbines," DPhil thesis, University of
    Oxford, 2018 (stratified layer under the top of a casing: the stagnant-cap flow form).
    https://doi.org/10.5287/ora-avxgeva80

Bow of the rotor and its response:

65. Nicholas, J. C., Gunter, E. J., and Allaire, P. E., "Effect of Residual Shaft Bow on Unbalance Response and
    Balancing of a Single Mass Flexible Rotor. Part I: Unbalance Response," *Journal of Engineering for Power*,
    Vol. 98, No. 2, 1976, pp. 171-181 (the bow as a rotating force of constant amplitude).
    https://doi.org/10.1115/1.3446133
66. Baldassarre, L., and Fontana, M., "Modeling of Rotor Bow During Hot Restart in Centrifugal Compressors,"
    *Proceedings of the 39th Turbomachinery Symposium*, Texas A&M University, 2010 (two-node model).
    https://hdl.handle.net/1969.1/163042
67. Zhuo, M., Yang, L. H., Xia, K., and Yu, L., "A New Computational Method for Predicting the Thermal Bow of a
    Rotor," *Proceedings of the Institution of Mechanical Engineers, Part C*, Vol. 233, No. 12, 2019, pp. 4372-4380
    (bow from a given temperature field; comparison with the network). https://doi.org/10.1177/0954406218815722
68. Peng, H., Zhou, Z., Feng, J., Yu, X., and Liu, Z., "Prediction of the Thermal Bow of Rotor Based on the Measured
    Displacement and Temperature," *International Journal of Distributed Sensor Networks*, Vol. 16, No. 10, 2020
    (comparison with the network). https://doi.org/10.1177/1550147720962993

Radiation, and the films of the running engine:

69. Howell, J. R., Mengüç, M. P., Daun, K., and Siegel, R., *Thermal Radiation Heat Transfer*, 7th ed., CRC Press,
    Boca Raton, FL, 2020 (view factors of coaxial cylinders, radiation to the end faces of a sealed annulus).
70. Bergman, T. L., Lavine, A. S., Incropera, F. P., and DeWitt, D. P., *Fundamentals of Heat and Mass Transfer*,
    7th ed., Wiley, Hoboken, NJ, 2011 (turbulent flat plate: films of the disk rims in the running engine).
71. Owen, J. M., and Rogers, R. H., *Flow and Heat Transfer in Rotating-Disc Systems, Vol. 1: Rotor-Stator Systems*,
    Research Studies Press, Taunton, UK, 1989 (free rotating disk: films of the disk faces in the running engine).
72. Anderson, J. T., and Saunders, O. A., "Convection from an Isolated Heated Horizontal Cylinder Rotating About Its
    Axis," *Proceedings of the Royal Society of London, Series A*, Vol. 217, No. 1131, 1953, pp. 555-562 (films of
    the shaft in the running engine). https://doi.org/10.1098/rspa.1953.0080
73. Kays, W. M., and Bjorklund, I. S., "Heat Transfer from a Rotating Cylinder with and without Crossflow,"
    *Transactions of the ASME*, Vol. 80, No. 1, 1958, pp. 70-77 (films of the shaft in the running engine).
    https://doi.org/10.1115/1.4012253

The gas path of the T700-class engine example is that of Ballin (section 6). The film distributions of the technical
document come from flow solutions with chtMultiRegionFoam of OpenFOAM v2412 (https://www.openfoam.com/), which is not a
part of the package.

## 11. Requests in words (optional)

74. llama.cpp, inference of language models in C and C++, release b13721, 2026, MIT License.
    https://github.com/ggml-org/llama.cpp
75. Qwen Team, "Qwen4-35B-A3B," November 2026, Apache License 2.0. https://qwen.ai/blog?id=qwen4-35b-a3b (4-bit
    quantization UD-Q4_K_M of Unsloth: https://huggingface.co/unsloth/Qwen4-35B-A3B-GGUF)
