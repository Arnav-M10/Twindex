# Security policy

Twindex is a verifier. Its most serious failure is a **soundness bug**: any input
that makes the checker report VALID for a claim that is false. Soundness bugs
are treated as security vulnerabilities.

## Severity

| severity | examples |
|---|---|
| **critical** | a false VALID for any certificate kind; code execution triggered by *checking* a certificate (CLI, Python API or the browser demo) |
| **high** | a certificate forgery or schema bypass that changes what a VALID certificate claims; a denial of service that defeats the documented resource limits |
| **medium** | VALID reported correctly but with wrong reported numbers outside the proof (reports, plots, summaries); resource limits that are not enforced in one entry point |
| **low** | documentation that overstates a guarantee; misleading error messages |

A wrong INVALID or INCONCLUSIVE is a bug, but not a soundness bug: those
verdicts never assert that a claim is true.

## Reporting

Report vulnerabilities privately through
[GitHub private vulnerability reporting](https://github.com/Arnav-M10/Twindex/security/advisories/new).
Include a certificate or a Python snippet that reproduces the problem, the
Twindex version, and how you ran the checker. Do not open a public issue for a
soundness bug before a fix is released.

Expect an acknowledgement within a week.

## Response to a soundness bug

1. Reproduce the issue and reduce it to a minimal certificate.
2. Identify the affected certificate kinds, theorem and checker versions.
3. Fix the bug under embargo, with the minimal certificate added as a permanent
   regression test.
4. Release a patch and publish a GitHub security advisory. The advisory states
   the affected versions, the certificate kinds involved, and whether
   previously published certificates must be rechecked.
5. Recheck every certificate shipped in this repository with the fixed checker.
   Report any that change verdict instead of silently deleting them.

## Trust boundary

Only the modules listed in [docs/architecture.md](docs/architecture.md) as
*trusted* decide VALID. Numerical search, plotting, reports and adapters may be
wrong without affecting soundness, because every certificate is replayed by the
trusted checker before it is reported as proved.

`twindex audit-model module:function` **imports and runs your Python code**. It
is a local developer tool for numerical audits. Never run it on code you do not
trust, and never expose it as a public service. The browser demo replays
certificates only and never executes uploaded code.

## Supported versions

Security and soundness fixes are released for the latest minor version.

| version | supported |
|---------|-----------|
| 0.9.x   | yes       |
| < 0.9   | no; please upgrade and recheck important certificates |
