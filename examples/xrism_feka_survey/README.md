# XRISM Resolve Fe-line survey template

Copy this directory into a project under `~/work/research/xray/logbook/`.
Create visible `user_config.yaml` with `archive_root: /Users/enoto/work/research/xray/heasarc`
and `paths: {archive: archive, process: process, analysis: analysis}`.
Archive inputs are read from `archive_root/xrism/<ObsID>`; never place generated
results in the input archive. Enable only reviewed targets in `targets.yaml`.
Each target needs a project-local `resolve_config` for stages 01–07/05b.

To preview a complete survey:

    hoppy xrism fe-survey --project-root "$project" --targets "$project/targets.yaml"

Use `--execute` after inspecting the plan and confirming HEASoft/CALDB and PyXspec.
An observation failure prevents later stages for that ObsID and does not stop other
observations. `analysis/survey/batch_*/execution.yaml` lists logs and exit codes.
`fit_summary.yaml` and CSV contain the latest completed observed fits; install
`hoppy[survey]` to also produce `.xlsx`. Values lack uncertainties until a proper
error calculation is implemented. `background_policy: display_only` fits gross PI.
For a previously processed ObsID, run only `--stages observed_feka observed_fekb`.
Do not use an old project's Resolve config for another ObsID without review.
