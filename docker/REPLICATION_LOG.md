---
venue: IROS
year: 2024
repo: trannguyenle95__bilbo_bag
url: https://github.com/trannguyenle95/bilbo_bag
commit: 43aee21
paper: Dynamic Manipulation of Deformable Objects using Imitation Learning with Adaptation to Hardware Constraints
languages: MATLAB, Python, C++
ros: ROS 1 (robot control only, not run)
upstream_docker: none
replication_files: Dockerfile, Dockerfile.dockerignore, docker/build_osqp.sh, docker/demo/ (run_demo.py, recorded_runs.py, check_dmp.py, extract_paper_curves.py, paper_curves.csv, shims/)
base_image: gnuoctave/octave:9.4.0
gpu_required: "no"
data: "bundled (240 recorded evaluation runs, 1 human demonstration, released DMP trajectories); paper curves read from the vector figures of the arXiv source"
demo: "(1) the authors' plot_runs_final.py on the recorded runs, against every curve of Fig. 5-8; (2) tau-DMP, TC-DMP and Opt-DMP recomputed in GNU Octave from the human demonstration for bags A-E, with an own check of the limits and a comparison with the released trajectories"
run_command: docker build -t bilbo-bag:demo . && docker run --rm bilbo-bag:demo
result: partial
result_detail: "Offline parts only, no robot run: all 81 curves of Fig. 5-8 (1071 points) recomputed from the 240 recorded runs within 0.0001 (std bands 0.0002); bag A: tau-DMP 19.500 s, TC-DMP 7.965 s, Opt-DMP 5.000 s, all within position, velocity and acceleration limits and within 7e-5 rad of the released trajectories; same ordering and limits kept for bags B-E; 2 full runs PASS"
fixes: "MATLAB toolbox functions replaced by small Octave functions (inverse kinematics, rigidBodyTree, smoothdata, fillmissing, writematrix, Copyable); class access rules, abstract blocks and method handles patched in a copy; rank-deficient least squares solved by pivoted QR as MATLAB does; OSQP 0.6.2 built for Octave from the repository's sources"
image_size: 4.69 GB
build_minutes: 2
work_minutes: 65
date: "2026-12-23"
---

## Summary

BILBO opens plastic bags with two Franka arms: a dynamic motion learned from one human demonstration with a constrained DMP, then small quasi-static motions. The robots, the motion capture and the bags were **not** replicated. What the repository allows offline was:

1. **Results from the recorded runs.** The authors' plotting script, unchanged, gives all 81 curves of Fig. 5-8 to within 0.0001.
2. **The constrained DMPs.** The three MATLAB main scripts, run in GNU Octave from the human demonstration, give the released joint trajectories to within 7e-5 rad for bag A, and confirm what the paper says about limits, duration and path.

## Repository

- `Data/runs`: 180 dynamic-only runs, 10 refinement-only runs, 50 runs of the full system: the 240 runs of the paper. Five more files (`...Hard21.csv`, one per bag, full system) are not read by the plotting script. They are very likely the example final states of Fig. 27 and 30 of the first author's thesis: run 21 of bag A ends with elongation 0.61, the value the thesis gives for its example (none of runs 1-10 does), and those of B-E reach all three targets, as the thesis says.
- `Data/demos`: the human demonstration (601 frames at 120 Hz). `Data/trajectories`: DMP outputs for bags A-E.
- `TC_DMP_constrainedVelAcc` is adapted from albindgit/TC_DMP_constrainedVelAcc (no licence shown on GitHub), `novel-DMP-constraints-main` from Slifer64/novel-DMP-constraints (MIT). The repository itself has no licence. Nothing of this code is copied into the replication files; the patches are text replacements on a copy.
- `franka_david`: libfranka and ROS control; needs the robots. Its `CMakeLists.txt` names four files that are not in the repository (`src/client.cpp`, `src/server.cpp`, `scripts/test_franka.py`, `scripts/calibrate_camera_franka_arm.py`). A version without them was uploaded in the last commit to the root of the repository, but Git has that `CMakeLists.txt` as a symbolic link, so the text became the target of the link and the file cannot be opened after a clone. Found by reading and a file check; the package was not built.
- One branch, no issues.

## Steps

1. Read the paper (arXiv 2403.12685v1). It has no result table; the results are the curves of Fig. 5-8. The arXiv source has them as vector graphics, so they can be read exactly.
2. Wrote the criterion before any run of the scripts, any curve extraction and any DMP run, and did not change it:
   - **C1**: every mean curve and every band edge of Fig. 5-8 within 0.01 at every action.
   - **C2** (bag A, the authors' settings): (a) the unconstrained DMP breaks a limit, the three constrained ones keep position, velocity and acceleration limits at every 1 kHz sample; (b) duration Opt-DMP = demonstration < TC-DMP < tau-DMP; (c) Opt-DMP has the higher peak velocities and accelerations (mean over joints, relative to the limits) and the larger path error; (d) duration within 5 % and joint RMSE within 0.02 rad of the released files.
   - **C3**: (a)-(c) for bags B-E. `tau_scale` comes from the length of the released file; `gamma_a` follows the paper's rule (raise until no limit is broken; here from 0.50 in steps of 0.05), because the repository only gives both values for bag A.
3. `extract_paper_curves.py` read 1071 points; `plot_runs_final.py` needed no change (NumPy 1.x, because it uses `np.NaN`).
4. OSQP: `osqp_mex.cpp` includes `matrix.h`, which Octave has inside `mex.h`; an empty file fixes the build. It is the authors' solver and version, not a replacement.
5. Octave stopped at: `csvread` with two arguments (`error parsing RANGE`), abstract methods (`external methods are only allowed in @-folders`). Handles of methods, access rules and `matlab.mixin.Copyable` were changed in the same pass. All changes are in `PATCHES` and `shims/`.
6. The inverse kinematics of the Robotics System Toolbox was replaced by an own BFGS solver with projection on the joint limits. The arm is redundant, so this could have given another elbow motion; it did not (tau-DMP within 1.6e-5 rad of the released file).
7. In the first trial for bag A Opt-DMP already met C2d (RMSE 2.4e-4 rad), but its unconstrained fit differed near both ends (up to 1.05 rad/s). `Y / H` has not full rank with 80 wide kernels: MATLAB gives the pivoted QR solution, Octave the one of least norm. With the QR solution the unconstrained fit agrees within 7.4e-6 rad (0.0014 rad/s), and Opt-DMP came to 1.4e-6 rad RMSE. How much of the Opt-DMP change is due to this and how much to the timing of OSQP (see below) was not separated.
8. Full demo run twice (about 15 minutes each); both PASS. Afterwards one comment in `inverseKinematics.m` was corrected and the image built again; that image was checked with `all A` (PASS).

## Result

**Recorded runs:** 81 of 81 curves within 0.01; largest difference 0.0001 (mean), 0.0002 (band).

The same table of the script also gives the success rates. The paper does not print them, but the first author's thesis (Tables 3-5, linked from the project page) does: 28 of 28 rates are equal. This comparison was added after the criterion.

| Area and volume reached | A Easy | B Easy | C Easy | A Hard | B Hard | C Hard | D Hard | E Hard |
| --- | --- | --- | --- | --- | --- | --- | --- | --- |
| tau-DMP | 0.0 | 0.0 | 0.9 | 0.0 | 0.0 | 0.0 | - | - |
| TC-DMP | 0.0 | 0.0 | 1.0 | 0.0 | 0.0 | 0.0 | - | - |
| Opt-DMP | 0.9 | 1.0 | 1.0 | 0.7 | 0.8 | 1.0 | - | - |
| BILBO | - | - | - | 0.8 | 0.8 | 0.9 | 0.8 | 0.8 |

**DMPs, bag A** (peak = largest value over time relative to the limit; "mean" is over the 7 joints):

| | Duration (released) | Peak velocity max / mean | Peak acceleration max / mean | Path error | Limits | RMSE to released |
| --- | --- | --- | --- | --- | --- | --- |
| no limits | 5.000 s | 3.27 / 2.50 | 14.67 / 9.00 | 0.0045 rad | broken | |
| tau-DMP | 19.500 s (19.500) | 0.84 / 0.64 | 0.96 / 0.59 | 0.0048 rad | kept | 4.2e-6 rad |
| TC-DMP | 7.965 s (7.965) | 0.97 / 0.72 | 1.00 / 0.82 | 0.0049 rad | kept | 1.5e-5 rad |
| Opt-DMP | 5.000 s (5.000) | 0.98 / 0.90 | 0.99 / 0.98 | 0.0744 rad | kept | 1.4e-6 rad |

The path error is the mean distance from the demonstrated joint positions to the nearest point of the path (own metric; the paper gives no number). The cost of the Opt-DMP solution equals that of the released one (8.1769).

**Bags B-E:** all of C3 passes.

| Bag | tau-DMP (tau_scale) | TC-DMP, ours / released (gamma_a) | Opt-DMP |
| --- | --- | --- | --- |
| B | 18.001 s (3.6) | 7.912 / 7.912 s (0.60) | 5.000 s |
| C | 17.501 s (3.5) | 7.960 / 7.922 s (0.65) | 5.000 s |
| D | 16.001 s (3.2) | 7.997 / 7.997 s (0.65) | 5.000 s |
| E | 16.501 s (3.3) | 8.076 / 8.038 s (0.70) | 5.000 s |

In run 1, tau-DMP and Opt-DMP are within 2e-5 rad of the released file for every bag. For TC-DMP so are B and D; C and E differ by up to 0.046 rad because of the 0.05 step of `gamma_a`. An extra run with `gamma_a` 0.61 (C) and 0.66 (E) keeps the limits and gives the released files within 4e-6 rad, so these are very likely the authors' values. A later test of the neighbours (`gamma_a` 0.01 lower and higher, bags B-E) supports this: 0.60, 0.61, 0.65 and 0.66 are the smallest values in steps of 0.01 that keep the limits, as the paper's rule asks (0.01 lower exceeds the acceleration limit by 0.2 to 0.5 %), and a step of 0.01 either way moves the trajectory by 0.011 to 0.012 rad from the released one, against less than 1e-5 rad.

The two runs print the same numbers except for one line: Opt-DMP for bag B differs from the released file by at most 6.9e-6 rad in run 1 and 5.2e-4 rad in run 2 (cost 8.0850 and 8.0845). OSQP by default changes its step size after a time measured with the clock (`ADAPTIVE_RHO_INTERVAL 0`, `osqp.c:462`), which would explain it; not tested.

```
[runs] curves within 0.01: 81 of 81 (1071 points); largest difference: mean 0.0001, band 0.0002
[runs] C1 PASS
[dmp] C2 bag A: a PASS, b PASS, c PASS, d PASS
[dmp] C3 bag B: a PASS, b PASS, c PASS
[dmp] C3 bag C: a PASS, b PASS, c PASS
[dmp] C3 bag D: a PASS, b PASS, c PASS
[dmp] C3 bag E: a PASS, b PASS, c PASS
[demo] RESULT: PASS
```

The outputs of the runs are kept by us and available on request.

## How to reproduce

```
git clone -b osrr-replication https://github.com/OpenSourceRoboticsRepos/trannguyenle95__bilbo_bag.git
cd trannguyenle95__bilbo_bag
docker build -t bilbo-bag:demo .
docker run --rm bilbo-bag:demo          # both parts, about 15 minutes
docker run --rm bilbo-bag:demo runs     # Fig. 5-8 only, seconds
docker run --rm bilbo-bag:demo dmp A    # the DMPs for bag A, about 2 minutes
```

To read the paper's curves again (needs poppler and the Python package defusedxml), see the header of `docker/demo/extract_paper_curves.py`.

## Limitations / notes

- **Not run:** the two Franka arms, OptiTrack, the bags, the ROS/libfranka control and the refinement on the robots. `ROS_BagMetrics.py` could not be checked, because the marker clouds are not in the repository, only the metrics computed from them. Part 1 therefore confirms the analysis of the recorded runs, not the experiment itself.
- **Runs left out of the curves.** `plot_runs_final.py` removes runs stopped because the bag flipped over: 1 of 10 for Opt-DMP A Easy, 3 of 10 for A Hard, 1 of 10 for BILBO A Hard. The paper does not say this (text, captions and figures read again); the thesis does (Section 7.6). They count as failures in the success rates.
- **"Most bags in less than 5 actions"** (conclusions): both targets are first reached within 4 actions in 24 of the 50 BILBO runs, within 5 actions in 33. Counted per bag, the median is 2.5 (A), 6 (B), 4.5 (C), 5 (D) and 4.5 (E): below 5 for three of the five bags, so the sentence holds in this reading.
- **Bag E:** the reference area is 500 cm² in the plotting script (and in Fig. 8) but 550 cm² in the four robot programs. Neither the paper nor the thesis gives the value. The recorded runs show that the robot used 550: in run 8, action 4 ended with 312 cm² and enough volume, above 60 % of 500 (300) and below 60 % of 550 (330), and the program repeated the dynamic motion. The success rate is 8 of 10 with either (5 of 10 with the elongation target); the final mean area ratio is 1.01 with 500 (Fig. 8) and 0.92 with 550.
- `own_OptDMP_main.m` uses `max` instead of `min` for the lower velocity and acceleration limits, so it cannot see a violation there. Our two-sided check finds none, also in the released files.
- **Jerk** (no limit in the paper, for information): TC-DMP for bag A reaches 1.72 times the Panda jerk limit, by differences between 1 kHz samples; the released file gives the same. Opt-DMP reaches 0.04.
- "Limits" are the authors' values, the stricter of Panda and Research 3. The three methods work with 98 % of them.
- Runs and builds used 2 CPU cores. The times are indicative because the host is shared.

## Reviewer note (2026-12-24)

- **Changed from success to partial.** Everything that can be checked offline agrees and the criterion passed, but the experiment of the paper (two arms opening bags, the refinement, the measurement of the bag) was not run. The recorded runs confirm the analysis, not the experiment.
- **Recomputed with a separate script:** the success rates of all recorded configurations (table above), the runs left out because the bag flipped over (1, 3 and 1), and the limits of the released trajectories: for all five bags the version without limits exceeds them (velocity 2.9 to 3.3 times, acceleration 9.9 to 14.7 times; `UC_TC_DMP` files) and the three constrained versions stay below 1 (largest velocity 0.98, largest acceleration 0.998, TC-DMP of bag D by differences).
- **Runs left out of the curves:** this does not always favour the method. For BILBO, bag A, the final mean area ratio is 0.66 without the flipped run and 0.74 with it (volume 0.89 and 0.81); for the dynamic motion alone, bag A hard, 0.80 and 0.58 (volume 0.97 and 0.90).
- Seen in the source: `own_OptDMP_main.m:116,119` use `max` for the lower limits; the reference area of bag E is 500 in `plot_runs_final.py:35` and 550 in the four robot programs.
