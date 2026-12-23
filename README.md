Here are some notes:

1. In many contact cases bodies aren't interesced, so stiffness matrix of the contact part is zero, in this regard JF modification for Newton-Krylov is not working properly, and therefore, removed in contacts.
2. Newton-Krylov methods converge fast, but require lots of sub-steps. Additionally, they aren't exact, which makes them especially unhelpful for contact problems.
4.   

# Changes

## Tendon scripts for each contact type

Six new scripts. They use the same model, loads and steps as `TendonThreeSubTendons_DisplacementControl_2.m`, which stays the version with penalty contact. The contact types themselves were added in commit `89f4cb3` (`Contact/Lagrange/`).

| Script | Contact type | Constraint | Sum of axial reactions | Time |
|---|---|---|---|---|
| `TendonThreeSubTendons_Lagrange.m` | `"Lagrange"` | one-sided | 102.053 N | 11 s |
| `TendonThreeSubTendons_PerturbedLagrange.m` | `"PerturbedLagrange"` | one-sided | 102.053 N | 11 s |
| `TendonThreeSubTendons_AugmentedLagrange.m` | `"AugmentedLagrange"` | one-sided | 102.056 N | 11 s |
| `TendonThreeSubTendons_Lagrange_Equality.m` | `"Lagrange"` | gap = 0 | 102.194 N | 9 s |
| `TendonThreeSubTendons_PerturbedLagrange_Equality.m` | `"PerturbedLagrange"` | gap = 0 | 102.190 N | 8 s |
| `TendonThreeSubTendons_AugmentedLagrange_Equality.m` | `"AugmentedLagrange"` | gap = 0 | 102.197 N | 11 s |

All six solve 10 of 10 steps. The times are for one run in an already warm MATLAB session (R2025b); the first run takes longer.

- One-sided: the surfaces can separate but not penetrate. Gap = 0: touching surfaces can slide but neither penetrate nor separate.
- Run the scripts from the repository folder. They don't need CasADi (`ContactFiniteDiference = "Matlab_automatic"`).
- The contact settings are in the block "Contact characteristics" of each script, and are explained in `Contact/Lagrange/LagrangeSettings.m`.
- With gap = 0, only independent combinations of the tied points are enforced (20 for 77 points), so small gap errors remain at single points. A smaller `ContactVariable.RankTolerance` reduces them, but too small a value locks the tendons.

Also changed: `TendonThreeSubTendons_DisplacementControl_2.m` clears `ContactVariable` before setting it, so that contact forces of a previous run in the same workspace are not reused.
