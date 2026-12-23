# TraPPE-UA alcohols + TIP4P/2005

This directory contains GROMACS topology and parameter definitions for
methanol, ethanol, *n*-butanol, *n*-octanol, and TIP4P/2005 water.

## What is included

- `forcefield.itp`: Lennard-Jones atom types and GROMACS Lorentz-Berthelot
  combination rule (`comb-rule = 2`).
- `alcohols.itp`: TraPPE-UA molecule topologies for the four linear alcohols.
  The alkyl groups are united-atom sites; the hydroxyl oxygen and hydrogen are
  explicit.
- `tip4p2005.itp`: rigid four-site water topology, including the massless M
  charge site and its virtual-site construction.

From a `.top` file at the repository root, include the force-field and molecule
definitions before the system sections:

```text
#include "forcefields/trappeua_tip4p2005/forcefield.itp"
#include "forcefields/trappeua_tip4p2005/alcohols.itp"
#include "forcefields/trappeua_tip4p2005/tip4p2005.itp"

[ system ]
Pure methanol

[ molecules ]
METHANOL  1000
```

For pure water, include `forcefield.itp` and `tip4p2005.itp`, then list `SOL`
in `[ molecules ]`. A mixture topology includes both molecule files and lists
each molecule type with its count. The coordinate file must use the atom order
and site names defined in the corresponding `.itp` file.

## Model choices and limits

Cross interactions use the Lorentz-Berthelot rules. This matches the published
TraPPE methanol/TIP4P-2005 and ethanol/TIP4P-2005 mixture studies cited below.
No Ashbaugh-Hatch/HH alkane-water cross-interaction modification is enabled.

The topologies provide force-field parameters, not prepared liquid
configurations or a complete validated simulation protocol. In particular,
the cited mixture studies test methanol-water and ethanol-water near ambient
conditions; they do not establish accuracy for all six course mixtures or at
450 K. For TraPPE-UA runs, constrain the fixed bond lengths (for example,
`constraints = all-bonds`) and validate pure-component densities,
thermodynamic state points, cutoffs, constraints, and mixture properties
before interpreting production results.

## Sources

- B. Chen, J. J. Potoff, and J. I. Siepmann, “Monte Carlo Calculations for
  Alcohols and Their Mixtures with Alkanes. Transferable Potentials for Phase
  Equilibria. 5. United-Atom Description of Primary, Secondary, and Tertiary
  Alcohols,” *J. Phys. Chem. B* 105 (2001), 3093–3104.
  https://doi.org/10.1021/jp003882x
- B. L. Eggimann, A. J. Sunnarborg, H. D. Stern, A. P. Bliss, and J. I.
  Siepmann, “An online parameter and property database for the TraPPE force
  field,” *Molecular Simulation* 40 (2014), 101–105.
  https://doi.org/10.1080/08927022.2013.842994
- J. L. F. Abascal and C. Vega, “A general purpose model for the condensed
  phases of water: TIP4P/2005,” *J. Chem. Phys.* 123 (2005), 234505.
  https://doi.org/10.1063/1.2121687
- M. Cruz Sanchez, H. Dominguez, and O. Pizio, “Molecular dynamics simulations
  of the properties of water-methanol mixtures. Effects of force fields,”
  *Condensed Matter Physics* 22 (2019), 13602.
  https://doi.org/10.5488/CMP.22.13602
- D. Benavides Bautista, M. Aguilar, and O. Pizio, “Molecular dynamics
  simulations of water-ethanol mixtures. I. Composition trends in
  thermodynamic properties,” *Condensed Matter Physics* 27 (2024), 23201.
  https://doi.org/10.5488/CMP.27.23201
