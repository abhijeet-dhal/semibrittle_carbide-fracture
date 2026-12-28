# Indentation of semi-brittle ceramics · MOOSE

This is a port of the default MATLAB calculations. It supplies elastic reference fields for fracture research under confined loading. The local flaw index and the time-integrated surrogate are deterministic. Neither is a fracture probability. There is no phase-field evolution equation, stiffness degradation, crack path or calibrated probability distribution in these four source scripts or this port.

## Run

Use a recent MOOSE build containing Solid Mechanics and the framework functor objects, such as a combined application. Use a serial executable for the direct LU solve and single-file Exodus reader. Run in this folder. Existing outputs with the same names are overwritten.

```bash
python3 -m pip install -r requirements.txt
python3 check.py
python3 test_export.py
export MOOSE_APP=/absolute/path/to/combined-opt
bash run.sh --check-only
bash run.sh
```

Inputs are already generated. To change the constants, edit generate.py and run python3 generate.py. This rewrites all five .i files and grids.json. Mesh and input checks in check.py target the original defaults. To run just one solver case use, for example, `"$MOOSE_APP" -i 03_tip.i`. Run postprocess.py after all FE cases have completed.

## Source mapping

| Original MATLAB file | Input | Calculation |
|---|---|---|
| Hertzian_Cone_Fracture_Model.m | 01_cone.i | Analytical ring initiation. Sweep 0.05–30 N in increments of 0.05 N. Output time is load in N. |
| Hertzian_2D_Stress_Strain_Damage.m | 02_hertz.i | Static pressure on the surface of an axisymmetric elastic solid. Prescribed load 300 mN. |
| Spheroconical_2D_Stress_Strain_Damage_R5um_H2p5um.m | 03_tip.i | Frictionless penalty contact with a 5 µm cap and a 70.3° cone half-angle. Ten steps to 2.5 µm. |
| Spheroconical_PowerLaw_CSR_Comparison.m | 04_linear.i and 04_power.i | Two 30-step histories over 2 seconds. Depth varies with time or time squared. |

## What to check before using the results

1. **Verify the source modulus.** The 2D Hertzian script specifies 30,150 GPa. The generator preserves that value as HERTZ_E. The other scripts use 150 GPa. Confirm the specimen modulus before interpreting fields. The analytical sphere is 5 mm, whereas the field cases use 5 µm.
2. **Check convergence.** Refine the mesh, change the penalty factor and reduce the load step. Compare contact force and local peak fields. At a depth-to-radius ratio of 0.5, small-strain elastic results can differ substantially from experiments involving plasticity or large deformation.
3. **Check the rate comparison.** The default elastic response should yield similar final loads at equal depth. The history surrogate can differ. A quadratic displacement history only approximates constant indentation strain rate in shallow spherical contact.
4. **Validate against MATLAB.** Compare the CSV contact histories and field values at matching coordinates. Compare spatial trends before peak values because the FE discretisations differ. The original optional Kelvin–Voigt response and rate-strength correction are disabled in MATLAB and omitted here.

## Numerical conventions

FE inputs use µm, GPa, mN and seconds. A toughness of 1 MPa√m is 1 GPa√µm. Radius is x, depth is y, positive downward. The loaded face is side 0 at y = 0. The axis and outer radius are radial rollers. The deep boundary has zero axial displacement. Element types are bilinear quadrilaterals. Coordinate widths reproduce the source mesh grading.

The tip acts at current radius x + ur. Pressure equals the penalty times the positive part of imposed depth minus tip height minus uz. Radial traction is pressure times the profile slope. The penalty is 15 times Young’s modulus divided by the first axial element thickness. MOOSE uses side quadrature, while MATLAB uses nodal ring weights. MOOSE averages recovery quantities over elements, whereas MATLAB samples element centres. The 03 case uses two seconds as a convenient load parameter. Its response is quasistatic.

The index is Dcrit = (Y max(σ₁,0) √(π c₀) / KIC)². A value of 1 marks the assumed local onset criterion. For 04, the exporter accumulates 1 − exp[−Σ Δt max(√Dcrit − 1,0)² / 0.40 s] from each element’s history. This postprocessing variable does not feed back into the solve.

## Outputs and verification status

- Solver CSV files contain the analytical sweep or the FE load and peak index. Exodus files contain displacement, stress, strain and the initiation index. Open the .e files in ParaView.
- The Python exporter writes element-centre coordinates and fields to *.fields.csv. Indices rr, zz, tt and rz denote radial, depth, hoop and shear components. Strain shear is tensorial. The two *.damage.csv files contain maxima over time. The console compares elastic and surrogate endpoints.
- surface.csv, extension.csv and tip.csv reproduce the analytical illustrations as tables. Extension KI values use MPa√m. They are illustrative approximations.
- Independent checks gave 136.937 N for ring initiation, above the 30 N analytical sweep, and 300.043 mN from two-point integration of the prescribed 300 mN Hertz load. The contact expressions passed cap, flank, separation, slope and depth tests. The exporter passed a synthetic one-element Exodus test.
- **Runtime status:** the MOOSE executable and MATLAB were unavailable during preparation. Neither input acceptance nor nonlinear convergence nor solver agreement has been established. No generated data are presented as solver results.

## MOOSE references

[Axisymmetric equilibrium](https://mooseframework.inl.gov/source/kernels/StressDivergenceRZTensors.html) · [Parsed functors](https://mooseframework.inl.gov/source/functormaterials/ParsedFunctorMaterial.html) · [Functor tractions](https://mooseframework.inl.gov/source/bcs/FunctorNeumannBC.html) · [Integrated loads](https://mooseframework.inl.gov/source/postprocessors/SideIntegralFunctorPostprocessor.html)
