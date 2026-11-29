# Design records

Each record was written when the work was planned. Where a record and the code differ, the code and the
[user guide](../README.md) are current.

| Record | Contents |
| --- | --- |
| [Architecture](architecture.md) | The original architecture spec: crates, sequence encoding, repeat grammar, short- and long-read models, output contract, review risks. Starts with a list of known differences from the code. |
| [ADR 0001: workspace dependencies](adr/0001-workspace-dependencies.md) | Which pure-Rust crates the workspace may use, and why |
| [VNTR mutation design](specs/2026-11-14-vntr-mut-design.md) | The intra-repeat mutation engine (`<VNTRMUT>`), its VCF/JSON/TSV fields, stdin BAM streaming and contig aliases |
| [VNTR mutation plan](specs/2026-11-14-vntr-mut-plan.md) | Implementation plan for the above |
| [v0.2.0 design](specs/2026-11-15-v0.2.0-design.md) | Scope, gates and decisions for v0.2.0: pack sync, multi-motif catalogue lines, short- and long-read accuracy, CRAM, clinical status in the VCF, the scale guard |
