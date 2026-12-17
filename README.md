# Ultrasonic particle control

Can an array independently move multiple levitated particles, rather than just hold a stationary cloud? This repository contains numerical models and saved simulation evidence, not physical hardware tests.

| Package | What is available |
| --- | --- |
| [Phase 2](outputs/ultrasonic_research/README.md) | Earlier simulator, snapshots, and reference data. |
| [Phase 3](outputs/ultrasonic_phase3/README.md) | Runnable model and validation code, saved fields, experiment records, and the published report. Historical source availability varies by run. |
| [Phase 4](outputs/ultrasonic_phase4/phase4_report.md) | Report from an external package; the Phase 4 runner and raw replay data are not included. |

## Read a result

The [Phase 3 report](outputs/ultrasonic_phase3/phase3_report.md) distinguishes a stationary 16-particle candidate from two-particle motion that met the recorded simulation contract. A stronger stationary trap, a finite trajectory and a measured physical board capacity are three different claims. No hardware capacity is established here.

## Reproduce a check

Use a fresh checkout or worktree for new experimental outputs. Start with the [Phase 3 instructions](outputs/ultrasonic_phase3/README.md) and [recorded runtime](outputs/ultrasonic_phase3/provenance/runtime.json). From the Phase 3 directory, `python tests.py` and `python tests_dynamics.py` run physics and integration controls. `case.json` describes a recorded run; loading `design.npz` checks a saved design without repeating the original optimizer. Do not overwrite the published records to make a new run agree with them.

## Limits and licensing

Watts are isolated-piston **modeled acoustic power**, not measured electrical consumption. Walls, streaming, thermoviscous effects and transducer-to-transducer variation are not qualified. A host timing result is not an end-to-end board benchmark. See [LICENSE](LICENSE) for the repository's licensing status.
