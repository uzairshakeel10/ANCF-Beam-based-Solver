Here are some notes:

1. In many contact cases bodies aren't interesced, so stiffness matrix of the contact part is zero, in this regard JF modification for Newton-Krylov is not working properly, and therefore, removed in contacts.
2. Newton-Krylov methods converge fast, but require lots of sub-steps. Additionally, they aren't exact, which makes them especially unhelpful for contact problems.
4.   

# Changes

## Coulomb friction between the tendons

New script `TendonThreeSubTendons_Lagrange_Equality_friction_type.m`: contact type `"Lagrange"` with gap = 0, twist 30 degrees, and friction between the sliding tendons.

- `FrictionType`: `"Coulomb"` or `"None"`. The friction coefficient `ContactVariable.FrictionCoefficient` (0.1) is an arbitrary value.
- `Velocity1.X`, `Velocity2.X`, `Velocity3.X`: pulling velocities of the tendons along X, displacement = velocity * `Time`. The default values give 3, 2 and 1 mm.
- The friction force at a contact point is `-mu * N * v/sqrt(|v|^2 + v0^2)`. `N` is the normal force, `v` the sliding velocity between the two tendons, and `v0` (`ContactVariable.FrictionVelocity`) smooths the jump at `v = 0`.

| Friction coefficient | Body1 | Body2 | Body3 | Sum of axial reactions |
|---|---|---|---|---|
| no friction | 321.12 N | 71.80 N | 19.34 N | 412.26 N |
| 0.05 | 322.90 N | 71.26 N | 18.44 N | 412.61 N |
| 0.1 | 325.73 N | 70.19 N | 17.25 N | 413.17 N |
| 0.2 | 345.89 N | 61.16 N | 10.11 N | 417.16 N |

- With 0.3 the script stops with an error in the first step: friction and normal forces increase each other without limit.
- Only points in compression have friction. With gap = 0, points can also be pulled together, these have none.
- The size of the velocity has no effect, only its direction (if `v0` is scaled in the same way).

Changed files:

- `Contact/Lagrange/FrictionForce.m` (new): friction force and its derivative.
- `Contact/Lagrange/LagrangeStep.m`: adds the friction force. Also, backtracking can now recover after a diverged iteration, before the invalid contact forces were kept.
- `Contact/Lagrange/UpdateMultipliers.m`: the normal forces of the friction are fixed during the Newton loop and updated after it, until they don't change any more.
- `Contact/Lagrange/LagrangeSettings.m`: friction options, default is `"None"`.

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

All six solve 10 of 10 steps with `angle=10`. `TendonThreeSubTendons_AugmentedLagrange_Equality.m` is now set to `angle=30`, where it stops with an error. The times are for one run in an already warm MATLAB session (R2025b); the first run takes longer.

- One-sided: the surfaces can separate but not penetrate. Gap = 0: touching surfaces can slide but neither penetrate nor separate.
- Run the scripts from the repository folder. They don't need CasADi (`ContactFiniteDiference = "Matlab_automatic"`).
- The contact settings are in the block "Contact characteristics" of each script, and are explained in `Contact/Lagrange/LagrangeSettings.m`.
- With gap = 0, only independent combinations of the tied points are enforced (20 for 77 points), so small gap errors remain at single points. A smaller `ContactVariable.RankTolerance` reduces them, but too small a value locks the tendons.

Also changed: `TendonThreeSubTendons_DisplacementControl_2.m` clears `ContactVariable` before setting it, so that contact forces of a previous run in the same workspace are not reused.
