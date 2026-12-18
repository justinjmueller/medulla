# Medulla: ICARUS nue CC inclusive working copy

Medulla is a C++/TOML selection and systematics framework for LArTPC analyses
(SBND and ICARUS), with a Python batch layer for Fermilab grid jobs and a
`spineplot` library for plotting. This working copy is used for the ICARUS NuMI
nue CC inclusive cross-section measurement (analysis name
`icarus_nueCC_inclusive_2026`). Owner: micarrig. Upstream: justinjmueller/medulla.

See `README.md` and `tutorial/tutorial.md` for the full framework docs. This file
is the short operational version for agents: what runs where, what is safe, and
the order of the pipeline.

## Rules for agents (read first)

1. Never submit grid jobs without explicit approval in the current conversation.
   This covers `medulla.py --launch-jobs`, grid `--variation-phase1`,
   `--variation-phase2`, relaunches, and any raw `jobsub_submit`. Exception
   (owner, 2026-10-23): a single `--test-job` (selection, or phase 2 with
   `--variation-phase2`) runs without approval; still show its dry-run first. Approval is per stage: an
   OK to launch stage 2 is not an OK to start stage 3 or to relaunch failures.
   Before asking, run the same command with `--dry-run` and show the owner its
   output: project, number of jobs, `--tag` and the git SHA it resolves to,
   memory/disk, and the exact `jobsub_submit` command. The owner does
   not use `campaign.py`; do not use it unless asked.
2. Never delete outputs on your own initiative. `check_project_status` (called by
   `medulla.py` whenever a project exists) and `--check-zombies` delete stub
   (< 1 KB) and zombie/recovered ROOT files and reset their jobs to `pending`.
   `medulla.py --yes` / `-y` does this without prompting, after printing a table
   of every file (name, size, creation time). Use `--yes` only when the user has
   approved that specific run in the current conversation. Deletion is
   irreversible, so run with stdout captured (e.g. `tee`) so the table is kept.
   Corrupt-file detection beyond the size check needs `-Z`.
3. `medulla.py` without `--yes`, and `campaign.py` (which has no `--yes` yet),
   block on `input("... [Y/N]")`. Do not pipe `yes` into them. If a command stops
   at a prompt you were not asked to answer, stop and report.
4. Never handle credentials. `htgettoken` needs the user in a browser the first
   time. If a command fails on auth, report it and let the user re-authenticate.
5. Do not push, force-push, or change the remote without being asked. Grid jobs
   clone `--tag` from GitHub, so unpushed commits do not reach the grid, and a
   moving branch such as `develop` can change between jobs in one campaign. For
   anything beyond a smoke test, ask which tag or SHA to use.
6. Never read or print `.root` or `.df` files, and never `cat` a whole `*.toml`
   under `selection/toml/` (they are about 1400 lines). Use grep or targeted
   `sed -n` ranges.
7. Do not edit anything under `.history/` (VS Code Local History, not source).

8. Never run a script, binary, or command you do not know. "Know" means it is
   named in this file or you have read it in this session and understand what
   it submits, deletes, and writes. Otherwise read it, tell the owner what it
   does, and ask before running it. This applies most to anything near jobs
   (`*.sh`, `submit*`, `sandbox.sh`, `gensys.py`, notebooks, one-off scripts in
   the repo root or `analysis/`). Scripts that only look are fine to read, never
   to run blindly. Do not source env scripts without reading them (see Token).
9. While running or preparing jobs, never delete, move, overwrite, or edit any
   script, TOML, or source file without asking, even to "fix" a problem. Grid
   jobs ship `batch/*.sh` and the project's frozen configs, so a quiet edit
   changes what runs. If a change is needed, show the diff you propose and wait.
   For anything new (plot configs, helpers), create a new file with a new name
   and leave the original untouched. Edits the owner asked for in this
   conversation are fine.

10. Heavy local work runs when the owner asks for it, without a separate yes
   (owner's decision, 2026-10-23): plotting, merges (A, B, 7), interactive
   phase 1, stage 5 (with `--output`), stage 6, and every `--dry-run` or status
   check, and a single `--test-job`. Only submitting grid jobs (rule 1) and
   `--yes` deletions (rule 2) wait for an explicit yes. Still check memory first: plotting scripts load whole
   trees (30 GB+ inputs) and have nearly crashed the ~11 GB GPVM. Use
   `plot_all.py` (it has its own memory gate); the single plotting CLIs only run
   where the guard sees at least 64 GB available. Run heavy commands with
   `run_in_background` and a log, never `&`/`nohup`. Do not start a stage or a
   rerun the owner did not ask for (a request to change a config is not a
   request to rerun). Do not `pkill -f` by script name from Bash (the pattern
   matches the shell running the command); use `pgrep -fa "[n]ame"` to look and
   kill by PID, and only with the owner's yes.

Enforcement and shortcuts:
- `scripts/guard_bash.py` is a PreToolUse hook for Bash (wired in
  `.claude/settings.local.json`). It checks each part of a chained command on
  its own, and read-only commands (grep, ls, cat, `sed -n '<range>p'`, find
  without `-exec`/`-delete`, ...) never trip it by mentioning a name.
  - deny: `pkill`/`killall`, `setup_icarus_env.sh`, raw `jobsub_*`, deleting or
    moving under `/pnfs` or a project dir, any write to `scripts/guard_allow.txt`.
  - ask: `medulla.py` that submits (`--launch-jobs`, `--variation-phase2`,
    `-r/--relaunch-missing`, grid `--variation-phase1`) unless it is a single
    `--test-job`/`-T`; `medulla.py --yes` except interactive phase 1 and `--test-job`; plotting CLIs other than
    `plot_all.py` on a node with < 64 GB available; `hadd`/`mergeFiles.sh` onto an
    existing output file; `add_numi_flux_sys.py` without `--output`; rm/mv;
    `kill` (even by PID); `htgettoken`.
  - everything else runs without asking: all `--dry-run`/`--help`, the status
    check, `-c`, interactive phase 1, one `--test-job` (with `-y`), `merge_list.py`, merges into a new file,
    stage 5 with `--output`, `to_gundam`, `plot_all.py`.
  In auto mode (and `bypassPermissions`/`dontAsk`) every "ask" becomes "deny",
  because those modes would approve it without the owner seeing a prompt; the
  owner switches out of auto mode (shift+tab) to approve such a command, which
  in practice means only real grid submissions. `scripts/guard_allow.txt` is the
  owner's list of commands marked as not causing memory issues (one regex per
  line, full match; skips the ask rules, never the deny rules). Only the owner
  edits it; propose lines in the chat. The `autoMode` block in
  `settings.local.json` is NOT applied by Claude Code (`claude auto-mode config`
  shows only the defaults), so the guard is the only enforcement. If a command
  is denied or asked, do not rephrase it to get around the guard; tell the owner.
  Tests: `batch/test_guard_bash.py`.
- The skill `/medulla-stage <stage> <project>` (`.claude/skills/medulla-stage/`) is
  the order of operations for one stage: preflight, dry-run, ask, run, wait,
  verify, record in `<proj>/STATE.md`, notify. Use it for every stage.
- The skill `/medulla-dev` (`.claude/skills/medulla-dev/`) is the local dev loop:
  compile medulla, run a selection or `run_systematics`, and run the test suites,
  via `scripts/in_sl7.sh`. Use it for build/run/test; it is not for grid stages.

## Where things run (environments)

Everything runs on a Fermilab ICARUS GPVM (`/pnfs/icarus/...`, `/exp/icarus/...`).
There are three environments; use the right one per step.

1. Host shell, NOT in the container: grid submission. `jobsub_submit` and
   `jobsub_q` must be run outside the SL7 container and need nothing but a valid
   token. This covers `medulla.py` creating a project, `--launch-jobs`,
   `--test-job`, non-interactive `--variation-phase1`, and `--variation-phase2`.
2. SL7 container, for anything that needs ROOT or the compiled binaries
   (merges with `hadd`, interactive phase 1 = `run_systematics`, stage 5
   `add_numi_flux_sys.py`, stage 6 `to_gundam`, rebuilding):
   - enter with `sh /exp/sbnd/data/users/vito/podman/start_SL7dev_jsl.sh`
     (apptainer, `fnal-dev-sl7:jsl`; it binds `/exp`, `/pnfs`, `/cvmfs`, `/nashome`;
     on exit it deletes `/run/user/$UID/bt_u$UID`)
   - then `source /nashome/m/micarrig/scripts/startSpine.sh` (sources the ICARUS
     CVMFS setup on icarus hosts, then `setup sbnana v10_01_02_01 -q e26:prof` and
     `setup cmake v3_27_4`)
   - then `source /exp/icarus/app/users/micarrig/nuESpine/medulla/build/setup_medulla.sh`
     (sets `MEDULLA_*_DIR`, puts `build/selection` and `build/systematics` on
     `PATH`, adds `build/{selection,systematics,shared}` to `LD_LIBRARY_PATH`)
   - Do not use `~/scripts/setup_icarus_env.sh` for this: it also runs
     `htgettoken` and sets `set -euo pipefail`.
   - From a tool call use the wrapper `scripts/in_sl7.sh '<one command>'` (run it
     from the repo root). It does the three steps above non-interactively, in the
     directory you call it from, with the same image and binds. It does not run
     `htgettoken`, does not source `~/.bash_profile`, has no jobsub, and skips the
     start script's token cleanup on exit. Quote the whole command; chain with
     `&&` inside the quotes. Verified: SL7.9, Python 3.9.15 with `toml`, `uproot`,
     `pandas`, `tqdm`, `ROOT`, `numpy`, `awkward`; `hadd`, `root`, `run_systematics`
     and `to_gundam` on PATH; no missing libraries for `run_systematics`.
   - Never use it for `jobsub_submit`/`jobsub_q` (host only).
3. Plotting: the pixi environment from `spineplot/pyproject.toml` (python >=3.10,
   numpy, scipy, pandas, matplotlib, uproot, toml, scikit-learn, root,
   memory_profiler). The env is at `spineplot/.pixi/envs/default`; the `pixi`
   binary is not on PATH. `/usr/bin/python3` also has the needed packages, but
   prefer the pixi env. Plots are produced by the owner on a bigger-memory
   server: do NOT run the real plotting here (this node has about 11 GB of RAM);
   `--dry-run` only.

The Mac copy at `~/Desktop/medulla` is for editing TOMLs and code and running the
Python unit tests; it cannot run `jobsub_submit`, `ifdh`, or the C++ binaries.

## The analysis config

- Analysis dir: `selection/toml/icarus_nueCC_inclusive_2026/`
  - `meta.toml`: experiment `icarus`, one role `primary` -> `selection.toml`,
    `batch_size = 20`. It lists `enable` keys (`icarus_nominal`, `icarus_cvext`,
    `icarus_offbeam`) but the selection file uses an inline `[[sample]]` instead.
  - `selection.toml` and `selection_nue.toml` are near-duplicates (1426/1137
    lines; line counts drift as the owner edits live, re-`wc -l` before trusting
    either number). As of this writing the only difference besides the samples
    below is the `NuMI_nue` sample path: `selection.toml` lists 10 explicit
    `root://fndcadoor...` files (a subset), while `selection_nue.toml` uses the
    glob `/pnfs/icarus/persistent/users/dcarber/spine/NuMI_Nue_CV_flat_cafs/*.flat.root`.
    `meta.toml` points at `selection.toml`, so a campaign built from it runs the
    10-file subset. Production selection is `selection.toml` (owner confirmed); `selection_nue.toml` is only for the nue-enhanced variation samples.
  - `selection_g4.toml`: same `[parameters]`/`[general]`/`[[tree]]`/`[[category]]`
    as `selection.toml`, but with the `[[sample]]` list trimmed to just the
    `g4` sample (tag `g4`, path under
    `/pnfs/icarus/persistent/users/kyjung/G4Reweight/NuMI/...`). It exists
    because the g4 sample's `rec.mc.nu.wgt` layout only matches the nominal
    production's up to index ~114; indices 115-120 hold the six G4
    reinteraction weight groups there instead of the Flux groups nominal has at
    those slots, so it cannot share a project or a systematics TOML with
    `selection.toml`. Used only with `NuMI_g4_gundam.toml` (see below).
- Selection TOML layout: `[parameters]` (thresholds, referenced as `"@name"`),
  `[general]`, `[[sample]]`, `[[tree]]` (7: event/reco/true modes with `[[cut]]`
  and `[[branch]]`, including `nc_sideband`, a reco-mode NC pi0 control region, and
  `photon_sideband`, a reco-mode control region for the photon background), `[[category]]`
  (6 signal/background categories). Samples carry a `tag` (`nominal`,
  `nue_enhanced`, `data`, `detector_variation`, `g4`) that later steps use to
  pick output filenames. Reference: tutorial.md, "The medulla Selection
  Configuration File".
  - `nc_sideband`'s `no_electrons` cut uses parameter `@electron_threshold_sb`.
    It used to be misspelled `@electron_sb_threshold` in `selection.toml`
    (the parameter `electron_threshold_sb` is defined but `electron_sb_threshold`
    is not), which would have thrown a `ConfigurationError` the first time
    anything ran the `nc_sideband` tree. Fixed in `selection.toml`,
    `selection_nue.toml`, and `selection_g4.toml` as of 2026-10-19.
- Systematics TOMLs: `systematics/toml/NuMI_nueEnhanced_gundam.toml`,
  `NuMI_nue_gundam.toml`, and `NuMI_g4_gundam.toml` (GUNDAM-oriented, `[[tree]]`
  blocks with `action = 'add_weights'`, `[variations]` keys such as
  `induction_high`, `wire_gap`, `recombination`). They contain hard-coded input
  and output paths under `/exp/icarus/...`; check them before reuse.
  `NuMI_g4_gundam.toml` only has `[[tree]]` blocks for `events/g4/...` and only
  six `[[sys]]` entries (`reinteractions_{kminus,kplus,neutron,piminus,piplus,
  proton}_Geant4`, all `type = 'multisim'`, indices 115-120); every tree in it
  has `gundam_store_syst = false` because stage 6's TGraph conversion only
  reads `_multisigmaTree`/`_variationTree`/`_NuMIfluxsimTree`, none of which
  this all-multisim file produces. Do not add GENIE/flux `[[sys]]` entries to
  it, and do not add the G4 entries to `NuMI_nue_gundam.toml` -- same indices,
  different physics in the two productions' `rec.mc.nu.wgt`.
- `batch/sys_template.toml` is the default per-job systematics config used when
  a project is created (`add_systematics = true` on a tree turns it on).

## The workflow (grid stages via `batch/medulla.py`)

A full analysis needs THREE projects. The main and nue-enhanced ones exist
because the detector-systematic splines come from two different samples; the
g4 one is a dedicated single-sample project because its `rec.mc.nu.wgt` index
layout collides with the nominal production's (see "The analysis config"
above) and so cannot share a project, a per-job systematics template, or a
`to_gundam` run with the other two:

| Project | Selection TOML | Systematics TOML | Provides |
|---------|----------------|------------------|----------|
| main `<proj>` | `selection.toml` | `NuMI_nue_gundam.toml` | nominal splines; the final merged output |
| nue-enhanced `<proj_nue>` | `selection_nue.toml` | `NuMI_nueEnhanced_gundam.toml` | nue splines |
| g4 `<proj_g4>` | `selection_g4.toml` | `NuMI_g4_gundam.toml` | G4 reinteraction systematics for the `g4` sample only; combined into the main project's gundam output by hand at the end (stage 7) |

In phase 2 (main project only), every true electron-neutrino event uses the
nue-enhanced splines and everything else uses the nominal splines. Phase 2
therefore needs both `<proj>/variation_splines.root` and the nue splines, so
`<proj_nue>` must have finished phase 1 before the main project's phase 2.
The g4 project is independent of all of this: it carries no detector-variation
samples, so it never touches phase 1/2, and nothing in the main or
nue-enhanced projects depends on it finishing first (or at all -- it can run
whenever, and stage 7 can wait for it).
Selection TOML paths are under `selection/toml/icarus_nueCC_inclusive_2026/`,
systematics TOMLs under `systematics/toml/`.

Run from the repo root on the GPVM. Each Bash call is a fresh shell, so
environment setup does not carry over; see "Where things run" for which stages
run on the host (grid submission, outside the container) and which in the SL7
container (merges A and B, interactive phase 1, stages 5, 6 and 7). Project dirs are on
PNFS scratch. Merged files and logs live in the project directory (logs
in `<proj>/logs/`). Capture output:
`... 2>&1 < /dev/null | tee -a <proj>/logs/<stage>.log` (`< /dev/null` makes an
unexpected prompt fail with EOFError instead of hanging).

`medulla.py --dry-run` (works for every stage flag) prints what it would create,
mark `completed`, delete, copy into the project dir, and submit, including the
full `jobsub_submit` command, and does none of it; `project.db` and the project
dir are untouched. It beats `--yes` if both are given. With `-Z` it still opens
the output ROOT files to find corrupt ones. Create (`-c`) stops after printing.

Standard inputs (use these unless the owner says otherwise):
- Git ref (`--tag`): `feature/carriganm95_working`. It is a moving branch, so
  resolve it to a SHA with `git ls-remote origin feature/carriganm95_working`,
  tell the owner the SHA, and confirm it is pushed and equals local HEAD.
- Batch size `-b 30` (files per job), `--memory 10000`, `--disk 10` (GB) for the
  job-submitting stages. Do not pass `--lifetime`: the owner is fine with the
  default. Note that default is `medulla.py`'s own `1h`, which it always sends as
  `--expected-lifetime`; it is not jobsub's default. If jobs die at the lifetime
  limit, tell the owner rather than guessing a larger value.
- Project dirs: `/pnfs/icarus/scratch/users/micarrig/nueCCInclusiveSpine<X>` (main),
  `.../nueCCInclusiveSpine_nue_<X>` (nue-enhanced), and `.../nueCCInclusiveSpine_g4_<X>`
  (g4), `<X>` = version number. The next version is 33, so `nueCCInclusiveSpine33`,
  `nueCCInclusiveSpine_nue_33`, and `nueCCInclusiveSpine_g4_33` (v32 also had the
  `_recomb_32`, `_nue_recomb_32`, `_shower_32` and `_nue_shower_32` projects for
  `selection*_recomb_residual.toml` / `selection*_shower_scale.toml`).
  Version 32 is the previous one; never reuse or modify it. Always create a new
  project dir (`-c` refuses an existing `project.db`).
- The right systematics TOML must be passed at EVERY stage that takes one, or the
  wrong systematics are produced. The flag differs by stage: `-s/--systematic`
  at project creation (stage 1; the per-job systematics template, frozen into the
  project) and `-V/--variation-systematics` for phases 1 and 2 (main/nue-enhanced
  only; the g4 project never passes `-V`, it has no phase 1/2). `--systematic` is
  ignored after creation, so stage 2 does not take it. If a project was created
  without `-s` it used `batch/sys_template.toml`; stop and tell the owner.
- Never mix the three sets of TOMLs (main/nue/g4) within one project, and never
  point the g4 project's `-s`/`to_gundam` config at a non-`g4`-tagged sample or
  vice versa -- see the index-collision note in "The analysis config".

Token: for now, ASK the owner before running `htgettoken`, at the start and
after every stage ("should I run htgettoken?"); never run it unprompted. The
command, for when the owner says yes:
`export BEARER_TOKEN_FILE=/tmp/bt_u$(id -u) && htgettoken -a htvaultprod.fnal.gov -i icarus`
(it may need a browser, rule 4). Sourcing `setup_icarus_env.sh` also runs it, so
that counts too. Set `BEARER_TOKEN_FILE` in every command that submits or runs
`jobsub_q`, since the shell does not persist.

```
main:  1 create -> 2 selection -> [A merge] -> 3 phase 1 -----------\
nue:   1 create -> 2 selection -> [A merge] -> 3 phase 1 -> nue splines -> 4 phase 2 (main)
                                                                            -> [B merge] -> 5 flux -> 6 gundam -\
g4:    1 create -> 2 selection -----------------------------[B merge] -> 5 flux (selected) -> 6 gundam (g4 TOML) -+-> 7 merge -> merged_gundam_final.root
```

Stages 1 to 3 run once per project (they can run side by side if the owner
approves both). Stages 4 to 6 run on the main project. The nue-enhanced project
needs nothing after phase 1 (no phase 2, merge B, or stages 5 and 6). The g4
project needs only 1, 2, its own merge B (now that `merge_list.py` knows the
`g4` tag), its own stage 5 on the `events/g4/selected` tree only (owner's
rule: always run it, for `ppfx_cv_weight` and the flux trees, even though
`NuMI_g4_gundam.toml`'s trees are all `gundam_store_syst = false`), and its
own stage 6 with `NuMI_g4_gundam.toml` -- no phase 1/2 (it has no
detector-variation samples). Stage 7 (new, below) combines the main project's
and the g4 project's gundam outputs; it can run whenever both are ready and
does not block or get blocked by phase 2/stage 4-5 on the main project.

`<S>` = `selection/toml/icarus_nueCC_inclusive_2026`, `<T>` = `systematics/toml`
(`<T>/NuMI_nue_gundam.toml` for main, `<T>/NuMI_nueEnhanced_gundam.toml` for nue,
`<T>/NuMI_g4_gundam.toml` for g4).
`<G>` = `--tag <SHA or branch> --memory 10000 --disk 10`.

| # | Stage | Command | Done when |
|---|-------|---------|-----------|
| 1 | Create project | `python3 batch/medulla.py -p <proj> -e icarus -c -t <S>/selection.toml -s <T>/NuMI_nue_gundam.toml -b 30` (nue: `selection_nue.toml`, `NuMI_nueEnhanced_gundam.toml`; g4: `selection_g4.toml`, `NuMI_g4_gundam.toml`) | `<proj>/project.db` exists; nothing submitted |
| 2 | Selection jobs | `python3 batch/medulla.py -p <proj> -e icarus -Z -y --launch-jobs [N] <G>` | `jobsub_q --user micarrig` shows nothing for it, and every project.db job is `completed` (see Failures) |
| A | Merge for phase 1 (main/nue only) | `python3 batch/merge_list.py <proj> --tags detector_variation --no-varsys --output <proj>/merge_list_stage0.txt`, then `~/scripts/mergeFiles.sh -d -l <proj>/merge_list_stage0.txt <proj>/merged_stage0.root` | `<proj>/merged_stage0.root` exists; "N of N files are readable" |
| 3 | Phase 1 splines (interactive, no grid; main/nue only) | `python3 batch/medulla.py -p <proj> -e icarus -y --variation-phase1 --variation-interactive -V <T>/NuMI_nue_gundam.toml -I <proj>/merged_stage0.root` (nue project: its own TOML) | `<proj>/variation_splines.root` exists |
| 4 | Phase 2 apply (main only) | `python3 batch/medulla.py -p <proj> -e icarus -Z -y --variation-phase2 -V <T>/NuMI_nue_gundam.toml [--dataset-tag nominal] <G>` (`--test-job` first for 1 job) | one `output/output_varsys_jobid<NNNN>.root` per `output_systematics_jobid<NNNN>.root` of the selected tag |
| B | Final merge | `python3 batch/merge_list.py <proj> --output <proj>/merge_list_final.txt` (all tags plus `output_varsys*.root`), then `~/scripts/mergeFiles.sh -d -l <proj>/merge_list_final.txt <proj>/merged_final.root` | `<proj>/merged_final.root` exists; "N of N files are readable" (for g4, `<proj>` = `<proj_g4>`, and there is no `output_varsys*.root` to include) |
| 5 | Flux systematics + PPFX (main AND g4) | main: `python3 systematics/add_numi_flux_sys.py <proj>/merged_final.root --output <proj>/merged_final_flux.root events/NuMIFull all_signal selected true_signal nc_sideband photon_sideband` (drop `photon_sideband` for productions made before 2026-11-03, which lack it); g4: `python3 systematics/add_numi_flux_sys.py <proj_g4>/merged_final.root --output <proj_g4>/merged_final_flux.root events/g4 selected` | both logs show each tree processed and exit 0; `events/NuMIFull/{all_signal,selected,true_signal,nc_sideband,photon_sideband}_NuMIfluxsimTree` and `events/g4/selected_NuMIfluxsimTree` exist with the same entry counts as their trees, and `ppfx_cv_weight` is in each tree |
| 6 | GUNDAM format | `mkdir -p <proj>/gundam_tmp && cd <proj>/gundam_tmp && <repo>/build/systematics/to_gundam <repo>/<T>/NuMI_nue_gundam.toml <proj>/merged_final_flux.root`, then `mv output.root <proj>/merged_gundam.root` (g4: `<T>/NuMI_g4_gundam.toml` and `<proj_g4>/merged_final_flux.root`) | `<proj>/merged_gundam.root` exists; log has a `Processing events/...` line per `[[tree]]` |
| 7 | Final gundam merge (main + g4) | `hadd <proj>/merged_gundam_final.root <proj>/merged_gundam.root <proj_g4>/merged_gundam.root` | `<proj>/merged_gundam_final.root` exists; `events/NuMIFull/...` and `events/g4/...` are both present with no duplicate `(Run, Subrun, Evt)` within either (check with `checkGundamDuplicates.py`, per directory -- the two inputs populate disjoint `events/` subdirectories so plain `hadd` is safe, there is nothing to deduplicate across them) |

Where each stage runs: stages 1, 2 and 4 (and `jobsub_q`) on the host. Merge A,
phase 1 (interactive), merge B, stage 5, stage 6, and stage 7 inside the
container: wrap the whole command, e.g. `scripts/in_sl7.sh 'python3 batch/medulla.py -p <proj> -e icarus -y --variation-phase1 --variation-interactive -V ... -I ...'`
or `scripts/in_sl7.sh 'python3 batch/merge_list.py ... && ~/scripts/mergeFiles.sh -d -l ... ...'`.
The g4 project only ever uses stages 1, 2, B, 5 (g4 `selected` only) and 6,
so it only ever needs the host (1, 2) and the container (B, 5, 6); it never
touches phase 1/2.

Phase 1 runs on the node itself (`--variation-interactive`), not on the grid:
it takes no `--tag`/`--memory`/`--disk`, runs `build/systematics/run_systematics`
(needs the SL7 container + medulla setup), and copies its TOML to the hard-coded
`/exp/icarus/app/users/micarrig/nuESpine/variation_systematics_phase1.toml`.
It is quick, so run it in the background and notify when it exits.

Plots (`analysis/makeSelectionPlots.py`, `makeSystematicPlots.py`,
`plot_gundam_graphs.py`) are separate from this sequence.

Notes:
- The script is `batch/merge_list.py` (underscore). `--tags T [T ...]` keeps only
  jobs with those sample tags and `--no-varsys` drops the varsys files. Merge A
  uses `--tags detector_variation`, which covers the variation samples and the
  `cv` sample (all tagged `detector_variation`). Without flags it picks
  `output_jobid*.root` for tags `data`/`detector_variation`/`rock` and
  `output_systematics_jobid*.root` for `nominal`/`nue_enhanced`/`g4` (g4 is MC
  with `add_weights` trees, same as nominal, so it needs the systematics-merged
  file too), plus any `output_varsys*.root`. Missing files are only a `[WARN]`
  line; read them.
- `~/scripts/mergeFiles.sh` (= `/nashome/m/micarrig/scripts/mergeFiles.sh`):
  `-l/--file-list` merges exactly the listed files, `-d` opens each with ROOT to
  drop corrupt ones. It never fails on bad files, it skips them and prints
  `[WARN] Skipping N ...` and `[INFO] X of Y files are readable`. If X < Y, tell
  the owner before treating the merge as good. It writes `hadd` temp dirs next to
  the output, so the output directory must already exist.
- Each selection job runs `medulla` then `run_systematics` (`batch/submit.sh`),
  producing `output_jobid<NNNN>.root` and `output_systematics_jobid<NNNN>.root`.
  Since 2026-11-16, jobs whose sample tag is `data`, `detector_variation` or `rock`
  (`NO_SYSTEMATICS_TAGS` in `batch/utilities.py`, the tags `merge_list.py` takes from
  `output_jobid*.root`) skip `run_systematics` and make only `output_jobid<NNNN>.root`;
  the status check ignores their systematics files (older projects still have them).
- `-Z` adds the PyROOT zombie/recovered check on top of the 1 KB size check.
  Stage 2 job completion in `project.db` is only updated when `medulla.py` runs
  and sees the output files, it is not updated by the grid.

- Phase 2 reads the nue splines from `[variations] splines_file_nue` in the
  `-V` TOML and copies that file into the jobs. `NuMI_nue_gundam.toml` points it
  at `/pnfs/icarus/scratch/users/micarrig/nueCCInclusiveSpine_nue_33/variation_splines.root`
  (set for v33 on 2026-12-18; `splines_file` at `nueCCInclusiveSpine33`). It must be
  `<proj_nue>/variation_splines.root` of the current version before stage 4; show the owner
  the line and the proposed change and wait before editing a shared TOML. The
  main splines come from `<proj>/variation_splines.root`, not from `splines_file`
  (that key is overwritten). `[input]`/`[output]` paths in these TOMLs are
  hard-coded to `/exp/icarus/...` and are also rewritten per job by phases 1 and 2.
- Stage 5 (`add_numi_flux_sys.py`): needs `uproot`, `pandas`, `tqdm` and PyROOT
  (setup script), and reads `/nashome/m/micarrig/icarus/nuESpine/flux.root`
  (hard-coded, horn current `fhc`). Always pass `--output <new>.root`: the
  script then copies the input there and writes only to the copy, so a crash
  cannot damage `merged_final.root` (without `--output` it edits the input in
  `UPDATE` mode; that is how v31's first run corrupted its merged file). It
  refuses an `--output` that already exists. Always pass the tree names: with
  none it processes every TTree in the directory, which includes the
  `*_multisigmaTree`/`*_variationTree`/`*_NuMIfluxsimTree` trees and will fail
  or write junk. Do NOT pass the `*_nonmatched` trees: it crashes on them
  (`hysyst_beam_horn_2kA_v: length 0 != N`), and v30 never had flux trees for
  them. The trees are main `all_signal selected true_signal nc_sideband photon_sideband`
  and g4 `selected` (`nc_sideband` added as a default by the owner on 2026-10-22,
  `photon_sideband` on 2026-11-03; both have the same truth branches as `selected`; drop
  `photon_sideband` for productions made before it existed). Do not pass `all` (54M entries).
  It loops over events in Python (about 1 minute per few thousand events): run
  it in the background with a log. It reads `Run`, `Subrun`, `Evt`, `true_pdg`,
  `true_parent_pdg`, `true_neutrino_energy` from each tree, and takes the flux
  weights from `flux.root`, not from `rec.mc.nu.wgt`, so it works on the g4
  sample despite that sample's different weight layout.
- Stage 6 (`to_gundam`): the argument order is `<config.toml> [input.root]`; if
  the input is omitted it uses `output.path` from the TOML (a debug file), so
  always pass it. It writes `output.root` in the CURRENT directory with
  `RECREATE`, hence the empty `gundam_tmp` directory. For a `[[tree]]` block
  with `gundam_store_syst = true` it needs that tree's `*_multisigmaTree`,
  `*_variationTree` and `*_NuMIfluxsimTree` (the last one is what stage 5
  adds), so stage 6 before stage 5 gives a broken file for those trees -- this
  is why `NuMI_nue_gundam.toml`'s trees need stage 5 first. `NuMI_g4_gundam.toml`
  sets `gundam_store_syst = false` on every tree (it only has `multisim`-type
  `[[sys]]` entries, which this conversion pass does not touch), so g4 stage 6
  does not read the flux tree; it still runs on `<proj_g4>/merged_final_flux.root`
  (after g4 stage 5) so the `ppfx_cv_weight` branch is there.
  `is_data` trees get `category = data_category` (per-tree TOML key, default 10; since
  2026-11-17 `NuMI_nue_gundam.toml` sets dataBeamOff = 10, rock = 11, on-beam data keeps 10).
  The binary is `build/systematics/to_gundam`; rebuild with `make` in `build/`
  after any C++ change (ask first).
- Stage 7 (final gundam merge): plain `hadd` of `<proj>/merged_gundam.root` and
  `<proj_g4>/merged_gundam.root`. Safe as a flat `hadd` (no need for
  `merge_list.py`/`mergeFiles.sh`'s per-file corruption skipping, since there
  are only two whole, already-verified inputs) because each `to_gundam` run
  only ever writes the destinations in its own `[[tree]]` list --
  `NuMI_nue_gundam.toml` writes `events/{NuMIFull,data,dataBeamOff,rock}/`,
  `NuMI_g4_gundam.toml` writes only `events/g4/` -- so the two files have no
  overlapping tree paths to deduplicate. Run `checkGundamDuplicates.py` on the
  result anyway (per the owner's `events/g4/selected` and `events/NuMIFull/selected`
  trees) as a sanity check before calling this stage done.

## nc_sideband detector systematics (v31 patch, 2026-10-22)

The normal phase 2 only covers the `[[tree]]` blocks of `NuMI_nue_gundam.toml`
with splines in `reco_leading_electron_energy`. The sideband has no electrons,
so those weights are 1. The sideband therefore gets its own detector splines in
`reco_visible_energy` (GeV, bins `[0.0, 0.33, 0.48, 0.67, 0.96, 5.0]`), built from
the variation samples' `nc_sideband` tree. Everything runs locally (SL7
container, `run_systematics`, no grid), in `/exp/icarus/data/users/micarrig/v31_sideband/`.
On 2026-11-03 the three `NuMI_*sideband_phase*.toml` files were switched to `photon_sideband`
(see the next section); the v31 `nc_sideband` versions used below are kept as
`systematics/toml/NuMI_*sideband_phase*_ncpi0_v31.toml`:
1. main splines: `run_systematics <repo>/systematics/toml/NuMI_nue_sideband_phase1.toml`
   (input `merged_v31.root`) -> `variation_splines_sideband.root`
2. nue splines: `run_systematics <repo>/systematics/toml/NuMI_nueEnhanced_sideband_phase1.toml`
   (input `merged_nue_v31.root`) -> `variation_splines_sideband_nue.root`
3. apply: `run_systematics <repo>/systematics/toml/NuMI_nue_sideband_phase2.toml` on the
   merged `events/NuMIFull/nc_sideband` -> `sideband_varsys.root` (only `nc_sideband_variationTree`)
4. `python3 scripts/graft_tree.py --base merged_final_v31d_flux.root --extra sideband_varsys.root
   --tree events/NuMIFull/nc_sideband_variationTree --ref events/NuMIFull/nc_sideband
   --output merged_final_v31e_flux.root` (`--dry-run` first). It copies the base, never writes to it,
   and checks entry count and Run/Subrun/Evt order (`to_gundam` pairs syst trees by entry index).
5. stage 6 on `merged_final_v31e_flux.root`. `NuMI_nue_gundam.toml` now has `nc_sideband`
   `[[tree]]` blocks for NuMIFull (with syst) and data/dataBeamOff/rock (copy).
Traps:
- `detsys.cc` single-variable bug: with one entry in `[variations].variable`, `make_hist_key`
  gives every variation the same histogram key, so all splines are flat. Always list
  at least two variables. Weights use only the FIRST one (`reco_visible_energy`). The
  second (`reco_pi0_invariant_mass`) is just for diagnostics.
- Step 3 must read the pre-stage-5 file (`merged_final_v31d.root`). `copy_with_detsys_weights`
  assumes Run/Subrun/Evt are the last 3 branches, and stage 5 appends `ppfx_cv_weight`.
- A future full phase 2 with `NuMI_nue_gundam.toml` would now also write an
  `nc_sideband_variationTree` with electron-energy (flat) weights. Do not use that one; redo
  steps 1-4, or add a per-tree detsys variable in C++.

## photon_sideband (added 2026-11-03); `all_nc` removed

- `photon_sideband` (reco mode, in all three selection TOMLs) is a control region for the
  photon-producing background (NC + numu CC), replacing the idea of an NC-only sideband.
  Cuts: fiducial, flash, containment, `no_muons`, `leading_ele_energy_veto` with `@electron_threshold`
  (300 MeV; added 2026-12-18, the exact negation of selected's `leading_ele_energy_cut`: no
  electron, primary or not, whose TOTAL energy is > 300 MeV, so it is orthogonal to `selected` by
  construction. The earlier `no_electrons` cut compared primary-electron KINETIC energy, leaving a
  ~0.5 MeV overlap window), `leading_photon_energy_cut`
  (`@photon_sb_threshold` = 300 MeV) and `photon_primary_softmax_cut` (`@primary_softmax`,
  `@greater_than`; new C++ cut in `selection/include/cuts.h`, the leading-photon version of
  `primary_softmax_cut`). Branch list copied from `nc_sideband`.
- Why: the NC pi0 sideband is ~70% RES at low W, while the selected background is ~56% DIS;
  the v31p2 DIS x0.5/x1.5 fake studies gave +8.0%/-5.9% EleE bias. In MC the photon sideband
  matches the selected background's DIS fraction and W in each reco_visible_energy bin
  (~4,600 events, 3.6% signal). Study: gundam `configsNue/notes/sideband_note/`.
- Bin it in `reco_visible_energy` in the fit. Like `nc_sideband` it has no electrons, so the
  normal phase 2 gives it flat detector weights. Its detector splines are made with the same
  local procedure as "nc_sideband detector systematics" above (steps 1-5), using
  `systematics/toml/NuMI_nue_sideband_phase1.toml`, `NuMI_nueEnhanced_sideband_phase1.toml` and
  `NuMI_nue_sideband_phase2.toml`, which now target `photon_sideband`: `reco_visible_energy`
  bins `[0.0, 0.68, 0.96, 1.3, 5.0]` GeV (2026-12-18, for the 300 MeV cuts, ~8,800 events in the
  v31 scan; the old 400 MeV / KE cuts gave `[0.0, 0.81, 1.1, 1.4, 5.0]`. From `determine_bins` in
  `analysis/binning.ipynb`, purity/stability >= 0.5, same settings as for `nc_sideband`; also in
  `analysis/photon_sideband_plots.toml`, the `photonSideband*.py` study scripts,
  `scripts/compare_sideband_signal_region.py`, `scripts/photon_sideband_eveto_scan.py`; the GUNDAM
  files are `binnings/binning_PhotonSidebandVisE{Nominal,}.txt`, the plain one with each bin halved),
  diagnostic second variable
  `reco_leading_photon_energy` (bins from 300 MeV; needed only for the single-variable bug), outputs
  `variation_splines_photon_sideband{,_nue}.root` and `photon_sideband_varsys.root`. Their input
  and splines paths follow the v32 layout under `/exp/icarus/data/users/micarrig/`, set for v33
  (2026-12-18): `merged_stage0_v33.root`, `merged_nue_stage0_v33.root`, `merged_final_v33.root`
  (pre-stage-5) and `v33_sideband/variation_splines_photon_sideband{,_nue}.root`; outputs are
  relative (run from `v33_sideband/`). Step 4 grafts `events/NuMIFull/photon_sideband_variationTree` with
  `--ref events/NuMIFull/photon_sideband`. `NuMI_nue_gundam.toml` has its `[[tree]]` blocks
  (NuMIFull add_weights; data/dataBeamOff/rock copy).
- It overlaps `nc_sideband` (most events have >= 2 photons). They cannot both go into the
  GUNDAM fit as independent samples unless one is made orthogonal (e.g. a pi0 mass veto).
- `all_nc` (the NC pi0 sideband's truth tree for an efficiency) was removed from the
  selection TOMLs on 2026-11-03: a background control region has no efficiency to measure.
  `analysis/efficiency_nc_sideband.toml` and its `plot_jobs_v32.toml` job are kept but
  disabled. Every interaction tree still carries the `no_electrons`, `two_photons` and
  `pi0_invariant_mass_cut` `type = "both"` branches.

## Failures and relaunching

Stages 2 and 4 both detect failed jobs the same way: on every `medulla.py` run
the stub/zombie/missing outputs are listed, and (with `-y`) the bad files are
deleted and the jobs are resubmitted. Do not run `-y` to just look.
- Stage 2 (`--launch-jobs`): stubs/zombies are reset to `pending` and relaunched
  together with any other pending jobs. Jobs that are tracked but have no output
  at all (not `pending`) are only picked up with `-r/--relaunch-missing`, and
  that can duplicate jobs still running; check the queue first.
- Stage 4 (`--variation-phase2`): it skips jobs that already have a good
  `output_varsys_*` file, deletes stub/zombie ones (with `-Z -y`), and
  resubmits only the rest. Re-running the same command is the relaunch.
- To inspect without changing anything, run without `-y` and with
  `< /dev/null`: `python3 batch/medulla.py -p <proj> -e icarus -Z < /dev/null`.
  This still updates `project.db` statuses to `completed` for good outputs. If
  it hits a delete prompt it dies on EOF, which is the signal that failed files
  exist; report the job IDs printed above the prompt and do not rerun with `-y`
  until the owner approves.
- Is the queue empty? `jobsub_q --user micarrig` (needs a valid token, see
  above). A stage is only "finished" when the queue shows no jobs
  for it AND the status check has run.

## Stage protocol: notify, then ask (required)

The owner decides a stage at a time whether to get phone notifications.
When asking to start a grid submission (any job-submitting stage), also ask in
the same question: "Push notifications to your phone when it finishes, so you
can answer from there?" Local stages and plots that the owner asked for start
without a question; send a push for them if the owner asked for one in that
request (otherwise report in the chat). If yes, check that Remote Control is
connected (the owner runs `/remote-control`) and send a `PushNotification` at
step 3 below; if no, report in the chat only. The answer covers that run only;
ask again next time. Either way, nothing moves on to a stage the owner did not
ask for.
After submitting or starting a stage:
1. Start a background watch (Bash `run_in_background` with an `until` loop on
   the queue, or `Monitor`) so you are woken when the jobs leave the queue. For
   the local stages (merges A and B, stages 5 and 6) there is no queue: run the
   command itself with `run_in_background`, logging to `<proj>/logs/`, so you are
   woken when it exits. Do
   not poll in the foreground and do not sleep-loop in a turn.
2. When woken, run the read-only status check above, and ask the owner whether
   to refresh the token before the next submit. For merges, check the
   "X of Y readable" line and that the output file exists.
3. If the owner opted in, send `PushNotification` (under 200 characters, lead
   with the result and the question); otherwise put the same text in the chat.
   For example: `Stage 2 done: 1180/1200 ok, 20 failed. Relaunch the 20, or go on to merge?`
   or `Merge A done, 1200/1200 readable. Start phase 1?`
4. Stop and wait for the owner's reply, unless they asked for a sequence of
   stages in one go (then continue with the next local stage in it). Never
   submit grid jobs, relaunch, or run `-y` before they answer.

Notification caveats: `PushNotification` reaches the phone only if Remote
Control is connected for this session, and it is skipped when the owner is
actively at the terminal. It cannot receive a reply; the owner answers in the
session. If the tool reports "not sent", say so in the chat and wait.
Notify on both success and failure. A silent failure is worse than a noisy one.

## Things that will bite you

- Project job configs are frozen into `project.db` when the project is created.
  Editing a selection TOML afterwards does not change existing projects; create a
  new project or campaign.
- Grid workers build medulla from GitHub at `--tag` for every job (`git clone`,
  `cmake`, `make -j4`). The C++ they run is whatever is pushed at that ref.
- `project.db` and `campaign.db` live on `/pnfs`, which breaks SQLite locking.
  The code copies them to a local temp file, edits, and copies back. Do not open
  them in place with `sqlite3` or write to them from two shells at once.
- A `--dry-run` of phase 2 on a big project is slow (about 3 minutes for v30: it
  copies and parses the 354 MB `project.db`), and every `medulla.py` run on an
  existing project first runs the status check (and copies `project.db` to the cwd,
  so run from a scratch directory with space).
- Launching does not check for jobs already running, so relaunching can create
  duplicates. Look at the queue first, and be careful with `-r`.
- `merge_list.py` only knows the tags `data`, `detector_variation`, `rock`,
  `nominal`, `nue_enhanced`, `g4`; other tags are skipped with a warning.
- `.gitignore` ignores `*.json`, `*.root`, `*.png`, and `*.log`. New JSON state or
  plan files will not be tracked unless the ignore rule is changed.

## Plotting (spineplot)

- `spineplot/` is a Python library (pixi env in `spineplot/pyproject.toml`,
  Python >= 3.10). The scripts in `analysis/` configure it through TOML files
  (`analysis/systematics.toml`, `nue_plots.toml`, `efficiency_*.toml`,
  `systematic_recipes.toml`).
- The plotting scripts are not CLIs. Input ROOT paths and the `spineplot` path
  are hard-coded near the top of `__main__`, and some TOMLs include absolute
  `/Users/micarrig/Desktop/medulla/...` paths. Edit those, do not guess.
- Systematic bands can be split by `true_category` (signal vs background) via an
  artist's `groups` key; see `analysis/systematics.toml`.

### Efficiency plots (`analysis/plotEfficiency.py`)

- Not a CLI. `main()` hard-codes the TOML, the input ROOT file
  (`/exp/icarus/data/users/micarrig/merged_v30.root`, 32 GB), the output dir and
  the list of figures; switch TOML by editing/commenting lines. Figure names in
  the script must match `[[figure]] name` in the TOML. `efficiency_vs_trueNu` and
  `efficiency_vs_recoFlashTime` are commented out in the script.
- Environment: the pixi env (see "Where things run"); `/usr/bin/python3` also has
  uproot, ROOT, awkward, matplotlib, memory_profiler, scipy, pandas. No SL7
  container or token is needed. The script puts `spineplot/` on `sys.path`.
- `/nashome/m/micarrig/icarus` is a symlink to `/exp/icarus/app/users/micarrig`,
  so the TOMLs' `/nashome/...` include paths are this same tree.
- TOMLs: `efficiency_analysis.toml` (tree `all`, Signal vs Background),
  `efficiency_recoInt.toml` (tree `true_signal`, 6 neutrino-type categories,
  `final_only` curves), `efficiency_withError.toml` (tree `all_signal` plus its
  `_multisigmaTree`, `_NuMIfluxsimTree`, `_variationTree`, and `ppfx_cv_weight`,
  so it needs the file AFTER stage 5; figures pick the error with `draw_error`).
- Efficiency is binomial counts, unweighted (weights are not used), computed per
  sample and per category; each TOML adds a second `NuMIFullNonSel` sample
  (true-signal events with no reco match) to the same ordinate.
- Each figure is saved as a `.png` and a `.pkl`.
- New: `analysis/plotEfficiencyCLI.py --toml T --input F --output-dir D [--dry-run]`
  runs the 8 main figures; plus `efficiency_analysis_allTree.toml` (no
  `NuMIFullNonSel`) and `efficiency_analysis_trueSignalTree.toml`. Output goes to
  `plots_v30/efficiency_<tree>/`. Do not run it for real here: the owner runs the
  plots on a bigger-memory server. `--dry-run` is fine.

## Tests

- After changing anything in `batch/`: `python3 -m pytest batch/ -v` (no build or
  credentials needed).
  `batch/test_dry_run.py` checks that `--dry-run` changes no file (project.db,
  project dir, cwd), never calls `jobsub_submit`, and beats `--yes`; each test has a
  control that does mutate. Rerun it after touching any prompt, delete, or submit path.
- Regression sandbox (2026-11-17, `scripts/regression/README.md`): runs the chain locally on
  pinned files under `/exp/icarus/data/users/micarrig/regression/` and diffs two code versions.
  `scripts/in_sl7.sh 'python3 scripts/regression/run_chain.py run --ref <sha>|WORKTREE --tier quick|full'`
  (quick ~2.5 min: selection + run_systematics; full ~6 min: + phase 1 check, phase 2 with the
  production splines, merge B, stages 5-7), then `python3 scripts/regression/compare.py <runA> <runB>`
  (exit 0 = identical). Run it before and after C++/config/stage-script changes. To check that a code
  change alone changes nothing, run the new build on the reference's configs: `git archive <sha>
  selection/toml systematics/toml | tar -x -C <dir>` and `run ... --configs-from <dir>`. The phase 1
  check takes its samples from the checked [[sys]]'s ordinate and points (cv up to v32, null from v33;
  both are pinned). Compare against
  the approved reference `<root>/reference/<tier>/current`. Only after the owner approves the
  differences, run `run_chain.py accept <run> --note "..."` (`--dry-run` first): it updates the
  reference and appends to the git-tracked `scripts/regression/CHANGELOG.md`. Never `accept` on
  your own. It never submits,
  never writes to /pnfs; a `--ref` is built in its own worktree (`src_<sha>`, `build_<sha>`). Phase
  1/2 are reproducible only with `[variations] seed` (refs from 2026-11-17 on). Pinned edge case:
  `nan_case` (the NaN-truth file of nue v32 job 49). Tests: `python3 -m pytest scripts/regression/
  batch/test_phase_cfgs.py` (compare.py, and the phase 1/2 config builders it shares with medulla.py).
- C++ framework validation (needs a build): `MEDULLA_BUILD_DIR=<build>/selection
  python3 -m pytest selection/test/ -v`, or `make pytest` from the build dir.
- Skipped without `MEDULLA_BUILD_DIR`, by design.

## Git

- Working branch: `feature/carriganm95_working`. Remote `origin` is the shared
  upstream `justinjmueller/medulla`; ask before pushing.
- Untracked or modified local files that are not part of any change you were
  asked to make (`.history/`, `plots/`, `test_1file.df`, `output_nueCCNp_mc_5e18.root`,
  notebooks) should be left alone.

## Open items for the owner

- FIXED 2026-11-17 (local build; grid needs it pushed): `run_systematics` silently dropped selected
  entries (nue v31/v32 jobs 49 and 74, one each). Cause: `systematics/` was built with `-Ofast`, whose
  `-ffinite-math-only` compiles NaN checks away, so for `true_neutrino_id = NaN` both `nu_id >= 0`
  and `!(nu_id >= 0)` were false (`trees.cc`) and the entry went to neither tree. NaN = reco
  interaction with NO truth match (`kNoMatchValue`, `selection/src/framework.cc` reco mode); -1 =
  matched to a cosmic true interaction (handled fine, e.g. jobs 25/32). Fix: `-fno-finite-math-only`
  in `systematics/CMakeLists.txt` (keeps the rest of -Ofast; job 49 weights/trees bit-identical to the
  grid output) and an explicit `std::isnan(nu_id) || nu_id < 0` check. Same flag also had disabled the
  NaN guards in `detsys.cc` (get_weight/add_value) and `to_gundam.cc` (`nan_category_replacement`,
  non-finite weight -> 1): in v31/v32 gundam files beam-off `true_category` is NaN instead of 5;
  NaN weights in the gundam syst trees not yet checked. Second bug fixed: `selected_nonmatched`
  entries with nu_id < 0 got Run/Subrun/Evt from the weight reader's LAST event instead of their own
  (job 25: Evt 50 instead of 8), in every project so far; do not join old `_nonmatched` trees by RSE.
  Verified: job 49 -> 205 + 1 = 206, job 25 nonmatched at Evt 8 (`v32_work/sysdrop/`).
- v32p2 (configs DONE 2026-11-13, NOT processed): carry the STANDARD recombination variation next to
  `recombination_residual` (owner, 2026-11-10), so the fit can use either. Owner: the next production
  is a full rerun from scratch with both, so the configs were changed in place (they no longer work on
  v32 files; the v32 versions are at commit 8c9887a). Done:
  - `recombination` re-enabled (`disable = false`) in `selection.toml` and `selection_nue.toml`. It needs
    no `shower_energy_scale`, so it rides in the main/nue projects (no new projects); merge A's
    `--tags detector_variation` picks it up. `recombination_residual` still needs the separate
    `selection*_recomb_residual.toml` projects, as in v32.
  - `recombination` in `[variations].keys` and a `[[sys]]` block (ordinate cv / NuMI_nue) in
    `NuMI_nue_gundam.toml`, `NuMI_nueEnhanced_gundam.toml` and the three `NuMI_*sideband_phase*.toml`.
    POT comes from the existing `recombination` rows of the POT CSV (no alias needed).
  - Plotting (done 2026-11-16): `analysis/systematic_recipes.toml` has a `recombination_residual` recipe;
    the standard `recombination` recipe (pattern `recombination(?!_residual)`) is commented out, kept for
    switching back. The `detector` total (recipe and `systematic_sets.toml` set) uses
    `recombination_residual`. The `detector` recipe pattern also now matches `cathode_bend` (it had
    `cathode_bending`, which never matched the branch, so earlier detector totals left it out).
- FIXED 2026-11-16 (not yet used in a production): detector-variation jobs no longer run `run_systematics`.
  Cause: the dcarber `NuMI_Nu_det_sys_flat_cafs` CAFs (Recomb, Null, High_Coh, YZ_unif checked) carry no
  `rec.mc.nu.wgt` (`nwgt = 0` for every neutrino), so `add_weights` threw `WeightReader: Index out of range
  in 'get_nuniv()'` and aborted. In the recomb projects that left ~980-byte stubs; in v32 main the
  det-var systematics files are multi-MB but ROOT-"recovered" (e.g. jobs 4322/4323/4330, High_Coh), so
  only `-Z` saw them. Nothing used them (det-var merges/phase 1 read `output_jobid*.root`). Fix, extended
  to `data` and `rock` (also never read: merge B takes their `output_jobid*.root`, phase 2 only `nominal`):
  `create_systematics_cfg` writes no `[[tree]]` for these tags, `batch/submit.sh` exits before
  `run_systematics` for them, and `check_project_status` ignores their leftover systematics files (so old
  projects' stubs no longer make a `-y` run delete the good selection outputs). Tests:
  `batch/test_detvar_systematics.py`. Existing projects keep their old `systematics.toml`; that's harmless now.
- FIXED 2026-11-16 (local build only; grid phase 2 needs it pushed to the `--tag`): phase 2
  `run_systematics` segfaulted at random (~8% of v32 grid jobs). Cause: the splines-loading
  `DetsysCalculator` ctor (`systematics/src/detsys.cc`) created its `hdummy` TH1Ds while the splines
  file was gDirectory, then `splines_file->Close()` deleted them, so `get_weight`/`add_value` read freed
  memory. Fix: unique names + `SetDirectory(nullptr)`. Also a NaN guard in both range checks (NaN would
  index past the splines vector; now weight 1). Test (`v32_work/p2fix/`, `p2fix2/`): NaN guard alone,
  job 635 still crashed 2/6; with the hdummy fix 0/12 for 635 and 0/3 each for 622 and 1001. New runs
  are identical to each other; vs the old completed runs only `shower_scale` differs, from the
  2026-11-10 19:10 shower-scale splines replacement, not this fix. v32 outputs were unaffected
  (`set -e` kept crashed jobs from uploading).
- TODO (v32, 2026-11-10): the main photon-sideband detector splines
  (`/exp/icarus/data/users/micarrig/v32_sideband/variation_splines_photon_sideband.root`) sit
  ABOVE 1 by ~5-10% for nearly every variation in 3 of the 4 `reco_visible_energy` bins. The CV
  sample's photon_sideband rate is low compared with the variations (cv 1998/326.9e18 = 6.11 per
  1e18 POT vs induction_high 1388/217.7e18 = 6.37, +4%), while `selected` agrees (16.29 vs 16.16).
  ~2 sigma per variation from stats, but coherent across variations: check whether the CV production
  (`spine/NuMI/Nu_det_sys/CV`) differs from the `dcarber/.../NuMI_Nu_det_sys_flat_cafs` variations
  for photon-like events. The nue sideband splines scatter around 1 with no direction.
  UPDATE 2026-11-10 (`analysis/photonSidebandDetsysCheck.py`, plots in `plots_v32/photon_sideband_detsys/`):
  NuMIFull (nominal, 7.095834e20 POT as in the plotting TOMLs) gives 6.44 per 1e18 POT, the pooled
  14 variations 6.50 (+0.9%), the det-var CV 6.11 (-5.1%, 1.9 sigma vs NuMIFull). In the TOTAL the CV
  looks like the odd one out, but NOT conclusive: per reco_visible_energy bin, CV/NuMIFull =
  0.92/0.91/0.96/1.02 (+-5% each) while pooled-variations/NuMIFull = 0.99/0.98/0.92/1.15, i.e. NuMIFull
  (a different production) differs in shape from both det-var productions; in `selected` CV/NuMIFull
  = 0.985 and variations/NuMIFull = 0.967. Also depends on the NuMIFull POT (7.0958e20 hard-coded in the
  plotting TOMLs vs 1.538e21 in the merged POT histogram). If real, the sideband splines (variation/CV)
  carry a ~+5% offset; options: normalize to NuMIFull/pooled variations, or shape-only splines.
  UPDATE (by production, standard/main variations only; plot
  `plots_v32/photon_sideband_detsys/summary_vs_NuMIFull.png`): ratio to NuMIFull per visE bin is
  0.98/0.99/0.92/1.15 for the 9 dcarber flat_cafs variations, 0.99/0.97/0.94/1.15 for the 4 spine
  Nu_det_sys ones (intrinsic_*, wire_gap, cathode_bend), and 0.92/0.91/0.96/1.02 for the CV (same spine
  production as those 4). So NOT a production effect: all 13 variations agree with each other; they are
  ~15% above NuMIFull above 1.4 GeV (~4 sigma); the CV alone is ~8% low below 1.1 GeV and matches NuMIFull
  (not the variations) above 1.4 GeV. Splines (var/CV) get ~+7% (low bins) and ~+13% (top bin) for nearly
  every variation. Ask the CV sample's producer whether it differs (flux/generator/reco version).
- RESOLVED for v33 (owner, 2026-12-18): the MAIN-set detector splines use the `null` sample as the
  ordinate instead of `cv` (null = scrubbed + nominal detector settings, shares events with the
  variations). Changed in `NuMI_nue_gundam.toml`, `NuMI_nue_sideband_phase1.toml` and
  `NuMI_nue_sideband_phase2.toml`: every variation `[[sys]]` has `ordinate = 'null'` and `null` as its
  nsigma=0 point, and the `null` `[[sys]]` (null/null = 1) is removed, so there are 15 variation dials.
  `cv` stays in `[variations].keys` (its histogram is filled, unused). The main shower scale is
  rebuilt from the Null files (`selection_shower_scale.toml` sample path -> `dcarber/.../Null`,
  `pot_csv_alias` shower_scale_up/down -> `null`), so its ratio stays same-events/same-events.
  Shower scale 1 sigma is +-1.66% (`shower_energy_scale` 1.0166/0.9834 in both shower-scale TOMLs; owner,
  2026-12-18): 2x the 0.83% pi0-mass data/CV uncertainty from `analysis/pi0Calibration.ipynb`
  (v32 ran with +-0.83%). The dial's +-2/3 sigma points scale that ratio linearly (3.3%, 5.0%). Not the
  same as the 4.4% CV-vs-Recomb shift, which `selection*_recomb_residual.toml` undoes with 1.046. The
  NUE set is unchanged (ordinate `NuMI_nue`, which shares events with its variations; its `null` dial
  stays). The regression sandbox pins 10 null files and checks `spline_keys = [induction_high, null]`.
  Background (kept for reference):
- (was TODO, v32, 2026-11-10) the MAIN det-var CV
  (`spine/NuMI/Nu_det_sys/CV`) shares 0% of its generated interactions with the main variations, which
  share 62-86% with each other (matched on Evt + true_neutrino_energy; the nue set's NuMI_nue DOES share
  with its variations). So every main spline (selected AND sidebands) carries the CV's independent
  statistical fluctuation as a common offset in all variations (`null` included): photon_sideband
  +6/+9/-4/+13% per visE bin, nc_sideband ~+3%, selected -13..+8% per eleE bin. In the fit that inflates
  the detector uncertainty: quadrature over 12 variations ~29% (sideband) / ~22% (selected) vs ~9% / ~11%
  with a pseudo-CV = POT-normalized mean of the 4 high/low pairs (induction, coherent, intrinsic, lifetime),
  which removes the offset to <1.5%. Checked alternatives: NuMIFull as CV (different production; fixes
  low sideband bins, not the top bin; selected offset -3.3%), null x overall CV/null scale (25%/17%),
  average(pairs, scaled null) (15%/13%). Photon energy scale is NOT the cause (reco/true agrees to 0.2%).
  A fix needs a multi-key (POT-weighted average) ordinate option in `systematics/src/detsys.cc`, then
  phase 1 + phase 2 + merge B + stage 5 + sideband splines again. Scripts:
  `analysis/photonSidebandVariationsVsCV.py`, `analysis/photonEnergyScaleCheck.py`,
  `analysis/photonSidebandMatchedCheck.py`; plots in `plots_v32/photon_sideband_detsys/`.
  v32 was finished with the det-var CV as is.
  Supporting evidence (2026-11-10): a colleague's CC Np0pi muon selection with the same main det-var
  samples (CV 41,770 events at 3.312e20 POT, variations 17,361-27,843 events; plot in
  gundam-icarus/configsNue/dump/image (4).png) shows no visible common offset: their CV stat is +-0.5%
  total (~+-1% per visE bin), below their +-2% variation scatter, as expected if the offset is the
  independent CV's fluctuation (~1/sqrt(N_CV)). Open question for them: 3.312e20 is the CV's RAW file
  POT; the corrected POT (used by phase 1) is 3.269e20 (-1.3%), while their variation POTs look like
  the corrected ones (cathode_bend 1.91e20). If so, their var/CV ratios are all 1.3% too high, which
  could hide a 1-2% common offset; ask them to recheck with 3.269e20 and to add `null`.
  UPDATE 2026-11-11: in main selected, ALL 13 variations vs the CV: background (cat>1, 800 CV events)
  +7.6%, signal (cat 0) -3.4%, photon_sideband +6.6%. Counting BOTH sides' statistics (the variations share
  their events, so they fluctuate as one sample of ~one variation's size): 1.4, 1.4 and 1.9 sigma, combined
  p ~ 0.06, i.e. consistent with the CV and the variations being independent event samples (owner: the CV
  was produced later with different events but should have the same processing). The background splines
  carry the same kind of common offset as the sideband (7-19% per bin). TRUE interactions per POT (all tree, unique Evt+E) agree to
  ~1% (nue CC 0.985, numu CC 0.995, NC 1.006), so the generated event mix/flux is the same and the
  difference appears only after reconstruction/selection (CV selects more true nue, fewer photon-like
  events). The CV files are `larcv_mc_2026{03,04}..._caf.root.flat_merged_geant4.root` (only sample
  through a "merged_geant4" step); the dcarber variations are `larcv_mc_202506....flat.root` (reco ~9
  months earlier); spine Cath_bend `larcv_mc_202603..._caf.root.flat.root`; spine Int_high
  `caf-<uuid>_with_spine.flat.root`. ASK the producers: reco/SPINE + flattening versions of the CV vs
  each variation directory, what flat_merged_geant4 does, and whether a CV exists from the same version
  as the variations. If the reco differs, the CV is not a valid reference for the main splines and the
  pseudo-CV (mean of the high/low pairs) is the fix.
- FIXED 2026-11-17: `medulla.py` printed "Submitted N Phase 2 jobs" when `jobsub_submit` bailed out
  (2026-11-09, condor_vault_storer exit 256). Cause: `jobsub_submit` exited 0 after "BAILING OUT", and
  only the exit code was checked. Now `utilities._run_jobsub_submit` (used by selection, phase 1 and
  phase 2 submits) requires the "Use job id ..." line and no "BAILING OUT", prints the jobsub output
  (plus a `klist`/`kinit` hint for condor_vault_storer), and sets `SUBMIT_FAILED`; `medulla.py` then
  exits 1. Dry runs and declined prompts still exit 0. Tests: `batch/test_jobsub_result.py`.
- DONE 2026-11-18 (local; grid needs it pushed): PPFX CV weight in the selection, for every sample.
  `scripts/make_ppfx_header.py` generates `selection/include/ppfx_weights.h` from `flux.root`'s
  `ppfx_flux_weights/hweights_fhc_*` (rerun it if flux.root changes; `--check` says if stale). MCTruth
  variable `ppfx_cv_weight` -> branch `true_ppfx_cv_weight` in every interaction tree of all 7
  selection TOMLs: 1 for other flavors / out of range, NaN where there is no true neutrino (data,
  cosmics, unmatched; treat as 1, as stage 5 does). Phase 1 (`detsys.cc`) can weight the variation
  histograms: `[variations] weight = 'true_ppfx_cv_weight'` (new productions) or
  `ppfx_from_truth = true` (computes the same weight from `true_pdg`/`true_neutrino_energy`, so it works on
  v32 det-var outputs too, for the v32d rebuild); identical splines either way. ON (owner, 2026-11-18):
  `ppfx_from_truth = true` in `NuMI_nue_gundam.toml`, `NuMI_nueEnhanced_gundam.toml` and
  `NuMI_{nue,nueEnhanced}_sideband_phase1.toml`, so the nominal and nue splines (and the regression
  sandbox's phase 1 check, which differs from refs before this) are PPFX-weighted. The phase 2 TOMLs
  and the `_ncpi0_v31` archives do not fill histograms / are frozen. Stage 5 still writes `ppfx_cv_weight` (gundam/plots read
  it) and now prints whether it agrees with `true_ppfx_cv_weight`. Validated: regression full tier vs
  6b91c98 differs only by the new branch (239 diffs, all "true_ppfx_cv_weight only in B"); stage 5's
  weight equals the selection's on all 33,264 `all` entries (NuMIFull, NuMI_nue, induction_high) and
  284 NuMI_nue signal entries, max |diff| 0. Bins are [low, high); stage 5's searchsorted differs only
  for an energy exactly on a bin edge, and it crashes above the top edge (selection gives 1).
  Tests: `scripts/test_make_ppfx_header.py`.
- DONE 2026-12-18 (local; grid needs it pushed): new branches in every interaction tree of all 7
  selection TOMLs: `electron_q2`, `electron_w` (from the leading electron: E_nu = visible energy,
  Q^2 = 2E_nu(E_e - p_e cos theta_beam) - m_e^2, W^2 = M_N^2 + 2M_N(E_nu - E_e) - Q^2, M_N = 0.93892;
  GeV/GeV^2; NaN without an electron, i.e. in the sidebands) and `hadronic_w` (invariant mass of the
  visible final-state particles other than e/mu, momentum magnitude from `pvars::energy`; defined in
  the sidebands too), all `type = "both"` (`reco_*` and `true_*`; compare with `true_momentum_transfer`
  and `true_hadronic_invariant_mass`). `vertex_x/y/z` added to the 4 `selection_nue.toml` trees that
  lacked them. C++ in `selection/include/variables.h`.
- FIXED 2026-12-18: `REGISTER_CUT_SCOPE` (`selection/include/framework.h`) had lost its
  `RegistrationScope::MCTruth` branch in a develop merge (upstream added it in cbdd6d4), so NO
  `type = "mctruth"` cut was ever registered ("Function mctruth_iscc is not registered") and all 14
  `selection/test/` tests silently SKIPPED. Restored; 14/14 pass. The analysis TOMLs use no mctruth cuts
  (only mctruth branches), so production outputs are unaffected.
- Still open from the 2026-10-09 setup session: `PushNotification` reaching the phone (needs Remote
  Control) has never been tested; a leftover `project_merge_tmp.db` may sit in an old scratch dir (do not
  delete it unasked); ideas not done: a preflight script (branch pushed = local HEAD, node memory) and
  documenting the GUNDAM fit commands.
