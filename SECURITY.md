# Security policy

## Reporting security issues

[Report vulnerabilities privately on GitHub](https://github.com/berntpopp/tralala/security/advisories/new).
Only the maintainers can read your report. Do **not** open a public issue.

Include:

- the tralala version (`tralala --version`) or commit
- the command you ran
- a synthetic or public input that triggers the problem

Never attach patient data or other identifiable sequencing data.

We will acknowledge your report, investigate it, and keep you informed. Please
give us reasonable time to fix the issue before you disclose it.

## Sending a fix

Submit patches through the advisory's temporary private fork. Do not open a
public pull request or push a public branch until the advisory is published.

## Supported versions

Only the latest minor release receives security fixes. If you use an older
release, upgrade.

## Scope

Input files may come from untrusted sources. Crashes, hangs, unbounded memory
use, and wrong output caused by a crafted BAM, CRAM, FASTQ, FASTA, catalog, or
locus pack file are in scope.

## Intended use

tralala is research software. It is not a medical device and is not certified
for clinical diagnostic use. Its calls must not be used for patient care without
independent validation in an accredited setting.
