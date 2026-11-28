# HISTORICAL instructions — 28 November 2026 initial GitHub upload

**This upload has already been completed. Do not follow these commands for reviewer verification.** The public default branch contains the 149-file original evidence supplement. For reviewers, use `python3 verify_additions.py`, `python3 verification/reproduce_event_statistics.py`, and `REPRODUCIBILITY_ADDITIONS.md` instead.

The commands below record the original authors' private review-branch upload procedure, not the current publication state.

After downloading `InnerC_Repository_Additions_COMPLETE_EVIDENCE_2026-11-28.zip`, place it in a local directory and execute:

```bash
git clone https://github.com/Ranitmath/Inner-c-differential-MILP-code.git
cd Inner-c-differential-MILP-code
git switch reproducibility-review-2026-11-28
unzip ../InnerC_Repository_Additions_COMPLETE_EVIDENCE_2026-11-28.zip -d .
python3 verify_additions.py
git status --short
git add REPRODUCIBILITY_ADDITIONS.md UPLOAD_TO_GITHUB.md SOURCE_PROVENANCE.csv \
        REDACTION_CHANGED_FILES.txt GITIGNORE_SUGGESTIONS.txt verify_additions.py \
        gl4 gift_optimality gift_keyed_events four_round_solver_logs skinny_schedule skinny5_single_key
git commit -m "Add verified extended differential trail reproduction evidence"
git push origin reproducibility-review-2026-11-28
```

**Historical note:** this release/merge/visibility step was completed on 28 November 2026, as recorded in `RELEASE_READINESS_2026-11-28.md`. The missing exact historical SKINNY-64 seeds remain explicitly disclosed. The public canonical URL is `https://github.com/Ranitmath/Inner-c-differential-MILP-code`.

No authentication tokens are needed in the package, but Git on your computer must already be authenticated for the linked GitHub account.
