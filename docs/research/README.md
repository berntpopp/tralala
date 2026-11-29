# Research

## History

[`history/`](history/) keeps the internal working record of the improvement loop that took tralala from v0.1.0
towards v0.2.0. It is kept for traceability, not as user documentation: it names internal sessions, cluster
jobs and benchmark runs, and some of its numbers are out of date.

| Path | Contents |
| --- | --- |
| [`history/loop/LEDGER.md`](history/loop/LEDGER.md) | Append-only ledger: each change tried, what was predicted and seen, and whether it was kept |
| [`history/loop/`](history/loop/) | One folder per iteration with its plan, analysis and score tables |
| [`history/prompts/`](history/prompts/) | The session prompts that drove the loop |

For how the caller works today, read the [user guide](../README.md) and the [design records](../design/README.md).
