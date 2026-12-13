# Search log — 2026-12-13

- Constructed the 14-quantity derivative tables for each unit orbit using the
  supplied symbolic material routine. The C++ RK4 surrogate uses the same
  quarter-step start and 30 surface bisections. On the 000:1/2, 111:2 fluid,
  compactness and radius matched exactly at 4096 and 8192. Largest absolute
  difference across compactness, normalized traction, minimum displacement and
  radius was 5.0e-16.
- Initial low-degree continuation reached about 0.39000, 0.39208, 0.39331 and
  0.39356 raw at degrees 3 through 6. Some constraints were still violated.
  Preconditioned the coefficient directions by an SVD of derivative rows along
  the current trajectory. Coarse sampled fits near 0.394368 missed acoustic
  extrema. These candidates failed verification.
- Used seven multiaffine starts and SLSQP with the full orbit basis, increasing
  resolution through 128, 256, 512 and 2048 steps per unit. For dense screening
  retained minima in 16 radial bins for the four frequently active conditions.
  Tilting the objective toward different central pressures did not improve the
  accepted result. Several large steps lost the surface or acoustic feasibility.
- First local checker pass above the supplied record: graded 0.3943513110379845.
  Winning independent path: seed 5 (central pressure 0.45, 011 coefficient 0.1),
  then `polish.py` scale 0.12. Full-mesh amplitude selection gave a second pass
  at 0.3943517257374815. The bulk search kept the amplitude explicit for smooth
  optimization; the last `project.py` pass eliminated it at each trial.
- Projected scale 0.00001: the full SLSQP proposal missed the target acoustic
  interval. Retained 0.3821868896484375 of its shape step by two-mesh feasibility
  bisection. Recentered the discriminant amplitude and rechecked the serialized law.
  Final unmodified local checker: L3, checker score 41.1352, graded 0.3943517697645894.
  Replayed the winning search from seed and compared identical submission bytes.
  Higher compactness and the supremum remain open.
