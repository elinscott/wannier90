# Library-mode test of the dually localised WF getters

Disentangles and wannierises GaAs (the inputs of `library/fortran`) with `dlwf_gamma > 0` and
checks the values returned by `w90_get_spatial_spread`, `w90_get_energy_centres` and
`w90_get_energy_spreads`:

- the spatial spread equals the sum of the per-WF spreads from `w90_get_spreads`;
- `omega%total`, the minimised functional, equals
  `(1 - dlwf_gamma)*spatial + dlwf_gamma*sum(energy spreads)`;
- the energy spreads are non-negative and the energy centres lie inside the outer window.
