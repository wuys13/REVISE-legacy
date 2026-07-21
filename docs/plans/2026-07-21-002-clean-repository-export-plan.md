# Clean REVISE repository export plan

Status: accepted by the owner on 2026-07-21.

This plan supersedes U18 and U19 of
`2026-07-21-001-refactor-revise-release-contract-plan.md`. Earlier product,
solver, test, packaging, and documentation units remain valid.

## Repository identities

- The current repository becomes `REVISE-legacy` and retains its complete Git
  history, executed notebooks, research assets, implementation records, and
  observed legacy release evidence.
- A new unrelated-history repository becomes the canonical `REVISE` product
  repository.
- The clean repository is exported from one exact source commit. It does not
  import commits or objects from `REVISE-legacy`.
- The migration must not modify notebook bytes in the legacy repository.
- Export steps do not modify notebook bytes or tracked notebook symlink targets.
- No research-data download or real-data end-to-end run belongs to this export.

## Clean repository boundary

Retain:

- `revise/` runtime package and configuration.
- Canonical CLI and the supported application/benchmark compatibility entry
  points.
- Tests for retained product interfaces, including distribution and solver
  smokes.
- Packaging, constraints, CI, release schemas/tools, and public documentation.
- The lightweight `png/revise-svc.svg` product asset.
- `MIGRATION.md`, `legacy-assets.json`, and the clean-repository checker.

Exclude and index:

- Every notebook and every documentation symlink to a notebook.
- `reproduce/`, research analysis assets, large or unused historical figures,
  and standalone ablation scripts outside the supported product interface.
- Internal plans, implementation ledgers, observed legacy release evidence,
  and one-time migration tooling/tests.
- Generated builds, caches, logs, outputs, local validation material, and all
  other ignored working-directory state.

Every excluded tracked path is recorded in `legacy-assets.json` with its role,
kind, size, SHA-256, reason for exclusion, and a retrieval command bound to the
exact legacy source commit.

## U18. Freeze the legacy-asset boundary

Goal: classify every tracked path and establish the exact legacy retrieval
contract without changing historical files.

Implementation:

- Remove the abandoned external-gallery manifest, tool, tests, and staging
  convention from the active tree.
- Add a commit-bound exact include-path allowlist, fail-closed classifier, and
  machine-readable index generator. The allowlist remains legacy-only.
- Add a successor note to the legacy repository.
- Replace public notebook pages with a lightweight explanation of the legacy
  index; do not carry notebook symlinks into the clean repository.

Verification:

- Every tracked source path is explicitly retained or excluded, including new
  files created inside otherwise supported directories.
- Unknown paths, included symlinks, and missing retrieval metadata fail.
- A source-side verifier compares every retained path, mode, and byte plus the
  complete generated legacy index against the frozen commit.
- Notebook bytes and tracked symlink targets in `REVISE-legacy` remain
  unchanged.

## U19. Create the unrelated clean repository

Goal: create a small canonical product tree with no legacy objects or research
workspace state.

Implementation:

- Export retained files from U18's exact source commit.
- Generate `MIGRATION.md` and `legacy-assets.json` inside the export.
- Initialize a new Git repository and create one clean root commit.
- Run repository, test, documentation, distribution, and object-closure gates.

Verification:

- The clean tree contains no notebooks, tracked symlinks, internal plans,
  research directories, generated artifacts, or unapproved files over 5 MiB.
- The clean Git object database contains one parentless root commit, no
  unreachable objects, and no uncommitted tracked changes.
- The old source commit is not present in the new object database.
- Public docs build without notebook extensions or notebook sources.
- Tests and exact distribution checks for the retained product interface pass.
- A fresh local clone has the same root tree and bounded transfer size.

## External cutover boundary

Local export and verification do not change GitHub. Renaming the legacy remote,
creating or replacing the canonical remote, pushing the verified root, and
changing documentation/package publication state require a separate live-state
check and explicit authorization.
