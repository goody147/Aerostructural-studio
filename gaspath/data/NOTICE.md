# Engine files in this folder: inferred-data notice

This notice gives the source of each engine file of the gas-path library in this folder.

- `tpe331qp5.gpe` (md5 `6a69ef0d8394a82e68c42e128228da66`): torque-form component maps of a TPE331-10-class
  single-shaft turboprop (TPE331QP5) from the maps of a project study. **The blade rows behind the maps are inferred
  from the cycle design point and the public measured compressor map of NASA CR-120943 (Fig. 14). They are not TPE331
  manufacturer data and not public TPE331 data.** The file header names the source files and their md5 sums;
  `../README.md` section 6 describes the model (nozzle area A8, losses, burner efficiency, lower heating value,
  accessory torque, spool inertia).
- `tpe331qp5_2spool_test.gpe`: the same engine with the turbine moved to a second spool, a bookkeeping test of the
  multi-spool code. It is not an engine.
- `t700_ballin.gpe`, with `t700_ballin_tables.json`: a T700-GE-700 turboshaft (gas generator and free power turbine)
  converted from the component functions and constants of Ballin, NASA TM-100991 (1988), a public NASA report, as
  digitized by the project. The conversion and its simplifications (cooling-air mixing, exhaust nozzle fitted to f10 at
  one point, no heat sink, no volume dynamics) are in `../README.md` section 11. It is a model of Ballin's real-time
  model, not GE data; Ballin's own prototype data differ from production engines.
- `p400_inferred.gpe`, with `p400_inferred_map_*.json`, `p400_inferred_rows.json`,
  `p400_inferred_summary.json`: a JetCat P400-PRO-class micro turbojet. **Its blade rows and maps are INFERRED** with
  the project's bladerow package from the public design point of the JetCat P400-PRO specification sheet and assumed
  component efficiencies (`../README.md` section 12). They are not JetCat data; the thrust at maximum speed is 7 %
  below the sheet's.

The scripts named in the headers of the files wrote them from the data of the project and are not part of this
repository.

Use the files as examples and test data only. Results computed with them are model values of an inferred engine,
not predictions of a real TPE331, T700 or P400. The files are distributed under the BSD-3-Clause license, like the
rest of `gaspath/` (`../LICENSE`).
