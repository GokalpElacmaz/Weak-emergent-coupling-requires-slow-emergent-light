# Diagnostics only (illustration, not used in any claim)
Independent ED of the ring model on two 64-site tori (referee check, 2026-11-15).
- ed64.py, ed64_run.py: BCC-shaped torus (periods (1,1,1),(1,-1,-1),(-1,1,-1) a); output ed64_run.out.
- edB.py, edB_run.py: torus with periods (2,0,0),(0,1,1),(0,1,-1) a (has a period <= sqrt2 a); output edB.out.
- indep_local.py: independent rebuild of the 486-state local graph.
Run ed64.py first (writes ed64_*.npy, about 150 MB), then ed64_run.py.
