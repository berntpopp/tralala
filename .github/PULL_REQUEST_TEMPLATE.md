<!-- Title: `type(scope): what changes (#N)`, plus ` (OUTPUT-CHANGING)` when output can change. -->

## Summary
<!-- One or two sentences: what changes for a user and why. Link an issue with "Closes #N" when one exists. -->

## Verification
<!-- What was run and what it showed. For an output change: which cases moved, and the validation result on simulated and real truth data. For a change that should not alter output: show it is byte-identical. -->
<!-- Never paste patient data. Aggregate figures only. -->

## Upgrade impact
<!-- "None", or the changed default, flag or output field and what a user must do. -->

- [ ] `./scripts/check.sh full` passes with zero warnings.
- [ ] Tests cover the change, written before the fix, or no code changed.
- [ ] Output: the change is marked `(OUTPUT-CHANGING)` and validated, or the output is byte-identical.
- [ ] New model values are serde config fields with documented defaults, not `const` literals.
- [ ] `CHANGELOG.md` has a line under Unreleased, or the change is not user-visible.
- [ ] The affected docs are updated (`docs/user-guide/`, `docs/reference/`, `docs/development/`, and `README.md` if user-facing), or no doc is affected.
