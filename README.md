Here are some notes:

1. In many contact cases bodies aren't interesced, so stiffness matrix of the contact part is zero, in this regard JF modification for Newton-Krylov is not working properly, and therefore, removed in contacts.
2. Newton-Krylov methods converge fast, but require lots of sub-steps. Additionally, they aren't exact, which makes them especially unhelpful for contact problems.
4.   

# Changes

## Coulomb friction between the tendons

New script `TendonThreeSubTendons_Lagrange_Equality_friction_type.m`: contact type `"Lagrange"` with gap = 0, twist 30 degrees, and friction between the tendons. The problem is static.

- `FrictionType`: `"Coulomb"` or `"None"`. The friction coefficient `ContactVariable.FrictionCoefficient` (0.1) is an arbitrary value.
- `Velocity1.X`, `Velocity2.X`, `Velocity3.X`: velocities of the tendons along X, used only in the friction law. They are independent of the displacements `Displacement1.Maginutude.X` etc., which stretch the tendons.
- The friction force at a contact point is `-mu * N * v/sqrt(|v|^2 + v0^2)`. `N` is the normal force, `v` the velocity of the slave tendon minus the velocity of the master tendon (projected onto the contact surface), and `v0` (`ContactVariable.FrictionVelocity`) smooths the jump at `v = 0`.

Displacements 3, 2, 1 mm:

| Friction coefficient | Velocities | Body1 | Body2 | Body3 | Sum of axial reactions |
|---|---|---|---|---|---|
| no friction | any | 321.12 N | 71.80 N | 19.34 N | 412.26 N |
| 0.05 | 3, 2, 1 mm/s | 322.72 N | 71.11 N | 18.40 N | 412.24 N |
| 0.1 | 3, 2, 1 mm/s | 324.34 N | 70.41 N | 17.47 N | 412.22 N |
| 0.2 | 3, 2, 1 mm/s | 327.61 N | 68.98 N | 15.59 N | 412.18 N |
| 0.3 | 3, 2, 1 mm/s | 330.95 N | 67.49 N | 13.70 N | 412.14 N |
| 0.5 | 3, 2, 1 mm/s | 337.83 N | 64.37 N | 9.89 N | 412.09 N |
| 0.1 | 1, 2, 3 mm/s | 317.98 N | 73.15 N | 21.19 N | 412.32 N |
| 0.1 | 1, 1, 1 mm/s | 321.12 N | 71.80 N | 19.34 N | 412.26 N |

- Only the direction of the velocity difference matters, not its size (if it is much larger than `v0`). Equal velocities give no friction.
- Only points in compression have friction. With gap = 0, points can also be pulled together, these have none.

Changed files:

- `Contact/Lagrange/FrictionForce.m` (new): friction force.
- `Contact/Lagrange/LagrangeStep.m`: adds the friction force. Also, backtracking can now recover after a diverged iteration, before the invalid contact forces were kept.
- `Contact/Lagrange/UpdateMultipliers.m`: the friction is fixed during the Newton loop and updated after it, until it doesn't change any more.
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
