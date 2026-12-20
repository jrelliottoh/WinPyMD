# Scientific validation checklist

- Weight fraction refers to **first named component** of each binary pair.
- `w1` -> `x1` conversion uses molecular weights, no density approximation.
- Simulation molecule counts are rounded; save the **realized** composition.
- Pure-component baseline runs at the **same** temperature, pressure and force-field conditions are needed for excess enthalpy and volume.
- Liquid-liquid phase separation can occur; a small, apparently homogeneous cell may be metastable.
- Check actual phase stability before prescribing pressure at 450 K.
- Force-field mixing rules and special TIP4P/2005 massless/virtual-site representation require independent validation.
- Substantial independent simulation sampling and uncertainty estimates are needed for research-level conclusions.
- Literature series near 298.15 K / ambient pressure must not be presented as direct 450 K / elevated pressure predictions.
