# Structure and Ion Transport in DFT-Optimized Platinum Double-Walled Nanotubes

Input files, structures, processed data and analysis scripts for the paper

> D. Aragon Giraldo, C. C. Villa, P. S. Cappellari. *Structure and Ion Transport in DFT-Optimized Platinum Double-Walled Nanotubes* (submitted to *The Journal of Physical Chemistry C*).

![Visual abstract](figures/visual_abstract.png)

## Summary

A platinum double-walled nanotube (Pt-DWNT) was relaxed with DFT (Quantum ESPRESSO, PBE). The relaxed wall is faceted. The relaxed structure was then filled with water and studied by molecular dynamics (LAMMPS). We used fixed-charge TIP4P/2005 water, polarizable SWM4-NDP water and ReaxFF. The systems were neutral water, acidic electrolyte (H₃O⁺/Cl⁻) and basic electrolyte (Na⁺/OH⁻).

- **Structure:** water forms a dense contact layer (about 1.6 × bulk density) in registry with the Pt lattice. The core of the channel is unstructured and has bulk density.
- **Transport:** axial diffusion of water in the ~4.5 nm channel equals bulk diffusion within error. This holds for both water models, all three electrolyte compositions, and with or without a duplicated Pt ring at the periodic boundary.

### Key results (D in 10⁻¹⁰ m² s⁻¹)

| System | Species | Confined D_z | Bulk D | Ratio |
|---|---|---|---|---|
| TIP4P/2005, neutral | H₂O | 23.5 ± 0.3 | 23.6 | 1.00 |
| SWM4-NDP (Drude), neutral | H₂O | 11.6 | 11.4 ± 0.3 | 1.02 |
| TIP4P/2005 + 8 H₃O⁺ / 8 Cl⁻ | H₂O | 23.7 ± 0.1 | | |
| | H₃O⁺ | 12.2 ± 3.7 | | |
| | Cl⁻ | 14.3 ± 2.1 | | |
| TIP4P/2005 + 8 Na⁺ / 8 OH⁻ | H₂O | 23.4 ± 0.2 | | |
| | Na⁺ | 8.2 ± 3.4 | | |
| | OH⁻ | 8.2 ± 1.2 | | |

The electrolyte values are the mean ± SD over 4 independent trajectories of about 5 ns each. All values are reported in the paper and its Supporting Information.

## Repository layout

```
inputs/
  dft/                    Quantum ESPRESSO relaxation of the Pt-DWNT unit cell (input, restart, output, job script)
  lammps/
    tip4p2005_mixed/      TIP4P/2005 water in the rigid Pt-DWNT (main production runs)
    charged_wall/         Runs with a uniformly charged Pt wall (-/+0.002132 e per Pt atom; files Vm05 / Vp05)
    counterions/          Acidic (H3O+/Cl-) and basic (Na+/OH-) electrolytes: data files, force field, equil/prod/continuation
    swm4ndp_confined/     Polarizable SWM4-NDP (Drude) water in the tube
    swm4ndp_bulk/         Bulk SWM4-NDP reference box
  reaxff/                 ReaxFF/QEq runs (ffield.reax.PtOH, Fantauzzi et al. 2014)
structures/               Initial and DFT-relaxed unit cells (extended XYZ); 29-layer MD tube (3364 Pt)
data/
  tip4p2005/              D_z per trajectory (CSV/JSON) and MSD curves
  counterions/            Per-replica results (JSON) and MSD / pairing / radial-profile curves (NPZ)
  swm4ndp/                Confined MSD, radial density, r-z density map, bulk MSD
scripts/
  analysis/               MSD / D_z analysis, radial profiles, ion pairing, trajectory reduction
  figures/                Scripts for every figure in the paper, the SI and the visual abstract
  setup/                  Builders for the electrolyte systems
figures/
  main/                   Figures 1-5 of the paper
  si/                     Figures S1-S5 of the Supporting Information
  visual_abstract.png
```

Some file and variable names are in Spanish: `acido` = acidic, `basico` = basic, `contraiones` = counterions, `neutro` = neutral, `tablas` = tables, `trayectoria` = trajectory, `PtFijo` = fixed (rigid) Pt.

## Software

- [LAMMPS](https://www.lammps.org) 2 Aug 2023 (update 2). Packages needed: MOLECULE, KSPACE, RIGID, MANYBODY, DRUDE and REAXFF.
- [Quantum ESPRESSO](https://www.quantum-espresso.org) 7.2 (PWSCF, PBE).
- Python ≥ 3.9 with `numpy` and `matplotlib`.

```bash
pip install numpy matplotlib
```

## How to reproduce

**DFT relaxation**

```bash
cd inputs/dft
mpirun -np 36 pw.x -in relax_DWNT.in > relax_DWNT.out
```

The input expects the pseudopotential `Pt.pbe-spfn-kjpaw_psl.1.0.0.UPF` (pslibrary 1.0.0) in the same folder.

**MD runs.** Each folder in `inputs/lammps/` has a `run_*.sh` SLURM script, written for the Helvetios and Serafín clusters (CCAD-UNC). Adapt the module lines to your cluster.

- `tip4p2005_mixed/production.in` reads `equilibrated.restart`. Create it first from `equilibrated.lammps` with `read_data` followed by `write_restart`.
- In `counterions/`, run `equil.in`, then `prod.in`, then `cont.in` (continuation). `run_cadena.sh` chains them within the 2-day queue limit.

**Analysis and figures.** Run the scripts from the repository root, for example:

```bash
python scripts/figures/visual_abstract.py
python scripts/figures/si_figs.py
```

The figure scripts read the processed data in `data/` and do not need the trajectories.

## Notes

- D_z is computed from the multi-origin (FFT) MSD along the tube axis, after removing the centre-of-mass drift of the water column. The fit windows are 40–1000 ps (fixed-charge models) and 20–200 ps (ReaxFF).
- The ρ(r) curve in the visual abstract comes from the SWM4-NDP run.
- The raw trajectories (several GB) are **not** included. They are available from the authors on request.

## How to cite

Please cite the paper, and this repository through its Zenodo DOI. See [`CITATION.cff`](CITATION.cff); GitHub also shows a "Cite this repository" button.

## License

- Code (`scripts/`, `inputs/`): [MIT](LICENSE).
- Data, structures and figures (`data/`, `structures/`, `figures/`): [CC BY 4.0](LICENSE-DATA).
- `inputs/lammps/tip4p2005_mixed/Pt_Zhou04.eam.alloy` and `inputs/reaxff/ffield.reax.PtOH` are third-party force-field files, redistributed as in the LAMMPS distribution. Cite their original authors (Zhou et al. 2004; Fantauzzi et al. 2014).

## Contact

Daniel Aragon Giraldo, Universidad del Quindío, Colombia.
