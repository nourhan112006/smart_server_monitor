# smart_server_monitor

# Smart Server Power Monitor | CSC4104 Numerical Methods
Assiut University — Faculty of Science — Mathematics Department

A reproducible demonstration from raw server-power readings to quality checks, gap recovery, trend, threshold, rate of change, accumulated energy and a conditional forecast. Numerical algorithms are implemented manually in Python; Matplotlib is used for plotting.

## Six-member role allocation
| Member | Assigned work | Main files |
|---|---|---|
| Member 1 | A + B: measurement quality, data preparation, interpolation/extrapolation | `generate_data.py`, `methods/a_error.py`, `methods/b_interpolation.py`, `tests/test_a.py`, `tests/test_b.py` |
| Member 2 | C: least-squares trend | `methods/c_regression.py`, `tests/test_c.py` |
| Member 3 | D: root finding / threshold decision | `methods/d_roots.py`, `tests/test_d.py` |
| Member 4 | E: numerical differentiation | `methods/e_differences.py`, `tests/test_e.py` |
| Member 5 | F: numerical integration / energy | `methods/f_integration.py`, `tests/test_f.py` |
| Member 6 | G: ODE simulation with Euler and RK4 | `methods/g_ode.py`, `tests/test_g.py` |

**Shared team responsibility (H):** all six members review the integrated pipeline and tests. One agreed coordinator may assemble `main.py`, `methods/common.py`, `tests/test_h.py`, documentation and final deliverables, but this shared role does not create a seventh member. Each member must make and explain a genuine contribution.

## Run (Python 3.10+)
```sh
python -m venv .venv
# Windows PowerShell: .venv\Scripts\Activate.ps1
# macOS/Linux: source .venv/bin/activate
python -m pip install -r requirements.txt
python generate_data.py
python main.py
python -m pytest -q
```
`main.py` regenerates raw data only if missing. Results are written to `outputs/`; `data.csv` is rebuilt on each run.

## Data and reproducibility
See `DATA_CARD.md`. Data are synthetic, generated locally with seed 4104; no external dataset or API is used. There are 51 uniformly spaced samples from 0 to 25 minutes at 0.5-minute intervals. Power is in W; integrated energy is converted from W·min to Wh.

## Deliverables and disclosure
The archive includes an 11-page report, 10-slide presentation, speaker notes, source, tests, logs and output plots/tables. AI assistance was used in planning, implementation, testing and drafting; all six students must review, understand, personalize and verify the work. The actual six-member roster is listed below and on the report cover and presentation roster slide. No genuine Git history is included: follow `GIT_GUIDE.md` and submit the actual team log.

The brief states 10–12 minutes total and also two minutes per member. For six members, two minutes each is 12 minutes, so the presentation plan allocates approximately two minutes per member including the shared introduction/conclusion.

## Actual team roster
| Member | Student name | Student ID | Role |
|---|---|---:|---|
| 1 | Nourhan Mohsen Hamed Sayed | 2023010154 | A + B |
| 2 | Anwar Ahmed Hamoudi Ali | 2023034539 | C |
| 3 | Nour Mahmoud Ahmed | 2023023744 | D |
| 4 | Shahd Ayman Mostafa Abou Ala | 2023036236 | E |
| 5 | Kholoud Abou ElOyoun Kamal Sayed | 2023008433 | F |
| 6 | Methal Safwat Abdel Maboud | 2023026929 | G |

H (integration, testing and quality assurance) is shared by all six members.
