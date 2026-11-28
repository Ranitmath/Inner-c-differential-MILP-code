# Upload the verified supplement to the existing repository

The existing repository is **private**. These commands stage the verified files on the already created branch `reproducibility-review-2026-11-28`; they do **not** change its visibility.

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

For the final public release, after coauthor release review, verification of the original SKINNY sampling seed provenance, and any required experimental-generator checks, merge the reviewed branch into `main`. Confirm that the repository is readable without an authenticated owner session (in a private or incognito browser window), subject to coauthors' and journal's requirements. Only then use the repository's canonical URL in the manuscript's `DMSrepo` bibliography entry and data-availability statement.

No authentication tokens are needed in the package, but Git on your computer must already be authenticated for the linked GitHub account.
